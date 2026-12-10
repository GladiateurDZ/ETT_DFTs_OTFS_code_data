function R = Paper4_DFTs_OTFS_v5(mode, varargin)
%PAPER4_DFTS_OTFS_V5  = v4 + cfg.alloc ('interleaved' = bins 1:step:N as in v4, 'block' = contiguous bins
%   1:N/step), used for the total-degradation (TD) and block-allocation study of 05-12-2026. v4 is unchanged.
%   With the same seed and alloc = 'interleaved' every frame is identical to v4.
%   v4 description: v3 + (i) Q-group spreading cases (Q=4 of v2), (ii) FDSS strength b per case,
%   (iii) per-frame error counts saved (frame-level confidence intervals), (iv) single reference run for all
%   tables (no-PA results do not depend on the PA model).  N. Benadjina, prepared with Claude, 2026-12-04.
%   New file; v2 and v3 are unchanged. The signal model, channel, LMMSE, LLRs, LDPC code and interleaver are
%   identical to v3 (and v2). case_Q(c) = number of interleaved DFT groups over the occupied bins:
%   case_Q = K -> OTFS (no spreading), case_Q = 1 -> DFT-s-OTFS, 1 < case_Q < K -> Q-group spreading.
%   v3 notes (still valid):
%     * cfg.step: the user occupies Doppler bins 1:step:N (step = 1 full, step = 4 interleaved, K = N/step bins).
%       Data are scaled by sqrt(N/K) so the transmit power per sample is 1; Es/N0 is per DATA symbol,
%       i.e. the noise variance is (N/K)*10^(-snr/10).
%     * cases: OTFS (no Doppler DFT), DFT-s (K-point DFT over the occupied bins), DFT-s + FDSS pre-filter
%       [b/2, 1, b/2]/sqrt(1 + b^2/2) at symbol rate (causal, delay 1; stays inside the ZP; equal Tx power).
%       The LMMSE uses the effective block G_n*C, so the receiver knows the pre-filter ISI.
%     * LMMSE detector only; LDPC length = data bits of the allocation; RC pulse (alpha = cfg.alpha).
%   Modes: 'quick', 'snr' (BER vs Es/N0 at IBO_fix, NaN = no PA), 'ibo' (BER vs IBO at SNR_ibo),
%          'aclr' (ACLR after the PA on a fine IBO grid, adjacent bands of width (1+alpha)/T).
if nargin < 1, mode = 'quick'; end
cfg = default_cfg();
for i = 1:2:numel(varargin), cfg.(varargin{i}) = varargin{i+1}; end
if strcmp(mode, 'quick'), cfg.frames = 8; cfg.chunk = 8; cfg.SNR_grid = [14 20]; cfg.N_aclr = 10; cfg.tag = 'quick'; end
cfg = derive(cfg);
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end
fprintf('=== Paper-4 v5 (%s) %s ===\n', mode, cfg.base);
R = struct('cfg', cfg);
if any(strcmp(mode, {'quick', 'snr'})), R.snr = run_sweep(cfg, 'snr'); end
if strcmp(mode, 'ibo'), R.ibo = run_sweep(cfg, 'ibo'); end
if any(strcmp(mode, {'quick', 'aclr'})), R.aclr = run_aclr(cfg); end
end

%% ======================================================================
function cfg = default_cfg()
cfg.N = 16; cfg.M = 64; cfg.length_ZP = 8; cfg.M_mod = 16;
cfg.delta_f = 30e3; cfg.fc = 4e9; cfg.speed_kmh = 500; cfg.chan = 'EVA';
cfg.L = 4; cfg.span = 8; cfg.alpha = 0.22; cfg.RXBW = 1.0; cfg.rapp_p = 2;
cfg.step = 1;                                   % 1 = full occupancy, 4 = one quarter of the Doppler bins
cfg.alloc = 'interleaved';                      % 'interleaved' (1:step:N) or 'block' (1:N/step)
cfg.case_names = {'OTFS', 'Q=4', 'DFT-s', 'FDSS b=0.15', 'FDSS b=0.3', 'FDSS b=0.45'};
cfg.case_Q = [16 4 1 1 1 1]; cfg.case_b = [0 0 0 0.15 0.3 0.45];   % case_Q must divide K
cfg.SNR_grid = 8:1:24; cfg.IBO_fix = NaN;         % 'snr' mode
cfg.IBO_grid = 0:0.5:8; cfg.SNR_ibo = 20;         % 'ibo' mode
cfg.IBO_aclr = 0:0.5:9; cfg.N_aclr = 200;
cfg.frames = 4000; cfg.chunk = 40; cfg.seed = 5; cfg.ldpc_iter = 30;
cfg.out_dir = 'Paper4_results'; cfg.tag = '';
end

function cfg = derive(cfg)
cfg.M_data = cfg.M - cfg.length_ZP; cfg.MN = cfg.M * cfg.N;
if strcmp(cfg.alloc, 'block'), cfg.idx = 1:(cfg.N/cfg.step); else, cfg.idx = 1:cfg.step:cfg.N; end
cfg.K = numel(cfg.idx);
cfg.Nb = cfg.M_data * cfg.K * log2(cfg.M_mod); cfg.Ninfo = cfg.Nb/2;
cfg.Fn = dftmtx(cfg.N) / sqrt(cfg.N);
cfg.kmax = (cfg.speed_kmh/3.6) * cfg.fc / 299792458 / (cfg.delta_f / cfg.N);
cfg.Hldpc = make_ldpc(cfg.Nb, cfg.Ninfo);
cfg.encCfg = ldpcEncoderConfig(cfg.Hldpc); cfg.decCfg = ldpcDecoderConfig(cfg.Hldpc);
s = RandStream('mt19937ar', 'Seed', 2026); cfg.ilv = randperm(s, cfg.Nb)';
cfg.const = qammod((0:cfg.M_mod-1)', cfg.M_mod, 'gray', 'UnitAveragePower', true);
cfg.lab = de2bi(0:cfg.M_mod-1, log2(cfg.M_mod), 'left-msb');
cfg.p = make_rc(cfg.alpha, cfg.L, cfg.span);
nC = numel(cfg.case_names); cfg.T = cell(1, nC); cfg.C = cell(1, nC);
for c = 1:nC
    T = cfg.Fn(:, cfg.idx);                                    % delay-time row -> occupied Doppler bins
    Q = min(cfg.case_Q(c), cfg.K); Kg = cfg.K / Q; assert(Kg == round(Kg), 'case_Q must divide K');
    for q = 1:Q, g = q:Q:cfg.K; T(:, g) = T(:, g) * dftmtx(Kg)' / sqrt(Kg); end   % -> data symbols
    cfg.T{c} = T * sqrt(cfg.K / cfg.N);                        % undo the Tx power scaling
    b = cfg.case_b(c); g = [b/2 1 b/2] / sqrt(1 + b^2/2);
    cfg.C{c} = g(1)*eye(cfg.M) + g(2)*diag(ones(cfg.M-1,1), -1) + g(3)*diag(ones(cfg.M-2,1), -2);
end
if isempty(cfg.tag), t = ''; else, t = ['_' cfg.tag]; end
cfg.base = sprintf('P4v5_%s_step%d_%s_a%g_p%g_%s%s', cfg.chan, cfg.step, cfg.alloc, cfg.alpha, cfg.rapp_p, datestr(now, 'yyyymmdd_HHMMSS'), t);
end

function p = make_rc(a, L, span)
t = (-span*L:span*L)' / L; den = 1 - (2*a*t).^2;
p = ones(size(t)); k = t ~= 0; p(k) = sin(pi*t(k)) ./ (pi*t(k)); p = p .* cos(pi*a*t) ./ den;
s = abs(den) < 1e-12; p(s) = pi/4 * sin(pi/(2*a)) / (pi/(2*a));
end

%% ---------------------------------------------------------------- transmitter
function s = tx_samples(cfg, X, c)
% X: M x N grid with data on the occupied bins (already scaled); returns delay-time samples after the pre-filter
Y = X; Q = min(cfg.case_Q(c), cfg.K); Kg = cfg.K / Q;
for q = 1:Q, g = cfg.idx(q:Q:end); Y(:, g) = fft(X(:, g), [], 2) / sqrt(Kg); end
z = Y * cfg.Fn';                                               % M x N delay-time samples (slot = column)
s = reshape(cfg.C{c} * z, [], 1);                              % pre-filter inside each slot (ZP absorbs it)
end

function [r, papr, y] = txrx(s, cfg, ibo_db)
L = cfg.L; p = cfg.p; n = numel(s); up = zeros(n*L, 1); up(1:L:end) = s;
h = zeros(n*L, 1); c = (numel(p)-1)/2; h(1:c+1) = p(c+1:end); h(end-c+1:end) = p(1:c);
h = h / sqrt(sum(p.^2)/L);
y = ifft(fft(up) .* fft(h));
papr = 10*log10(max(abs(y).^2) / mean(abs(y).^2));
if ~isempty(ibo_db), y = rapp(y, ibo_db, cfg.rapp_p); end
Yf = fft(y); f = [0:n*L/2-1, -n*L/2:-1]' / n; Yf(abs(f) > cfg.RXBW) = 0;
r = ifft(Yf); r = r(1:L:end) / h(1);
end

function y = rapp(x, ibo_db, p)
A = sqrt(10^(ibo_db/10) * mean(abs(x).^2)); y = x ./ (1 + (abs(x)/A).^(2*p)).^(1/(2*p));
end

%% ---------------------------------------------------------------- channel (as v2 / Paper 1)
function ch = gen_channel(cfg)
d = [0 30 150 310 370 710 1090 1730 2510]; p = [0 -1.5 -1.4 -3.6 -0.6 -9.1 -7.0 -12.0 -16.9];
Ts = 1 / (cfg.M * cfg.delta_f); ch.l = round(d*1e-9 / Ts);
assert(max(ch.l) + 2 <= cfg.length_ZP, 'ZP shorter than channel + pre-filter');
pw = 10.^(p/10); pw = pw / sum(pw); P = numel(d);
ch.h = sqrt(pw) .* sqrt(1/2) .* (randn(1, P) + 1i*randn(1, P)); ch.k = cfg.kmax * cos(2*pi*rand(1, P));
end

function G = gen_blocks(cfg, ch)
NM = cfg.MN; M = cfg.M; q = 0:NM-1; gs = zeros(max(ch.l) + 1, NM);
for i = 1:numel(ch.h), gs(ch.l(i)+1, :) = gs(ch.l(i)+1, :) + ch.h(i) * exp(1i*2*pi*ch.k(i)*(q - ch.l(i))/NM); end
G = zeros(M, M, cfg.N);
for n = 1:cfg.N
    for l = unique(ch.l), m = (l+1):M; G(sub2ind([M M], m, m-l) + (n-1)*M*M) = gs(l+1, m + (n-1)*M); end
end
end

%% ---------------------------------------------------------------- detection / decoding
function [Z, V] = lmmse(cfg, G, C, r, no)
M = cfg.M; Z = zeros(M, cfg.N); V = zeros(M, cfg.N);
for n = 1:cfg.N
    Hn = G(:, :, n) * C; W = (Hn'*Hn + no*eye(M)) \ Hn';
    mu = real(diag(W*Hn)); mu = min(max(mu, 1e-6), 1 - 1e-9);
    Z(:, n) = (W * r((n-1)*M+1 : n*M)) ./ mu; V(:, n) = (1 - mu) ./ mu;
end
end

function llr = maxlog(cfg, z, v)
d2 = abs(z(:) - cfg.const.').^2; nb = size(cfg.lab, 2); llr = zeros(numel(z), nb);
for b = 1:nb
    d0 = min(d2(:, cfg.lab(:, b) == 0), [], 2); d1 = min(d2(:, cfg.lab(:, b) == 1), [], 2);
    llr(:, b) = (d1 - d0) ./ v(:);
end
llr = reshape(llr.', [], 1); llr = max(min(llr, 50), -50);
end

function H = make_ldpc(n, k)
m = n - k; s = RandStream('mt19937ar', 'Seed', 7); rows = zeros(3*k, 1); cols = zeros(3*k, 1);
for j = 1:k, rows(3*j-2:3*j) = randperm(s, m, 3); cols(3*j-2:3*j) = j; end
H = logical([sparse(rows, cols, 1, m, k) spdiags(ones(m, 2), [0 -1], m, m)]);
end

%% ---------------------------------------------------------------- one frame, all cases
function E = one_frame(cfg, xvals, sweep, seed)
rng(seed, 'twister');
info = randi([0 1], cfg.Ninfo, 1); cb = double(ldpcEncode(info, cfg.encCfg)); bits = cb(cfg.ilv);
d = qammod(bits, cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
X = zeros(cfg.M, cfg.N); X(1:cfg.M_data, cfg.idx) = reshape(d, cfg.M_data, cfg.K) * sqrt(cfg.N / cfg.K);
ch = gen_channel(cfg); G = gen_blocks(cfg, ch);
w = (randn(cfg.MN, 1) + 1i*randn(cfg.MN, 1)) / sqrt(2);
nC = numel(cfg.case_names); nX = numel(xvals); E = zeros(nC, nX, 2);
for c = 1:nC
    s = tx_samples(cfg, X, c); T = cfg.T{c};
    for x = 1:nX
        if strcmp(sweep, 'ibo'), ibo = xvals(x); snr = cfg.SNR_ibo; else, ibo = cfg.IBO_fix; snr = xvals(x); end
        if isnan(ibo), ibo = []; end
        sr = txrx(s, cfg, ibo);
        no = (cfg.N / cfg.K) * 10^(-snr/10); r = zeros(cfg.MN, 1);
        for n = 1:cfg.N, k = (n-1)*cfg.M+1 : n*cfg.M; r(k) = G(:, :, n) * sr(k); end
        r = r + sqrt(no) * w;
        [Zt, V] = lmmse(cfg, G, cfg.C{c}, r, no); Xh = Zt * T; Vx = V * abs(T).^2;
        z = Xh(1:cfg.M_data, :); v = Vx(1:cfg.M_data, :);
        hb = qamdemod(z(:), cfg.M_mod, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true);
        E(c, x, 1) = sum(hb(:) ~= bits);
        dl = zeros(cfg.Nb, 1); dl(cfg.ilv) = maxlog(cfg, z, v);
        E(c, x, 2) = sum(double(ldpcDecode(dl, cfg.decCfg, cfg.ldpc_iter)) ~= info);
    end
end
end

%% ---------------------------------------------------------------- sweeps
function out = run_sweep(cfg, sweep)
if strcmp(sweep, 'ibo'), xv = [NaN cfg.IBO_grid]; else, xv = cfg.SNR_grid; end
nC = numel(cfg.case_names); nX = numel(xv); E = zeros(nC, nX, 2); F = 0; t0 = tic;
Ef = zeros(nC, nX, 2, cfg.frames, 'uint16');                  % per-frame error counts
while F < cfg.frames
    ch = min(cfg.chunk, cfg.frames - F); e = zeros(nC, nX, 2, ch);
    parfor f = 1:ch, e(:, :, :, f) = one_frame(cfg, xv, sweep, cfg.seed*1e8 + strcmp(sweep,'ibo')*5e7 + F + f); end
    E = E + sum(e, 4); Ef(:, :, :, F+1:F+ch) = uint16(e); F = F + ch;
    fprintf('%s sweep: %d/%d frames, %.0f s\n', sweep, F, cfg.frames, toc(t0));
end
ber = E(:, :, 1) / (F * cfg.Nb); cber = E(:, :, 2) / (F * cfg.Ninfo);
fer = sum(Ef(:, :, 2, :) > 0, 4) / F;
out = struct('x', xv, 'sweep', sweep, 'names', {cfg.case_names}, 'err', E, 'err_frames', Ef, 'fer', fer, 'frames', F, 'ber', ber, ...
    'coded_ber', cber, 'Nb', cfg.Nb, 'Ninfo', cfg.Ninfo, 'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, [cfg.base '_' upper(sweep)]);
cfgs = rmfield(cfg, {'encCfg', 'decCfg', 'Hldpc', 'T', 'C'}); %#ok<NASGU>
save([fn '.mat'], 'out', 'cfgs', '-v7');
fid = fopen([fn '_summary.txt'], 'w');
for h = [1 fid]
    if strcmp(sweep, 'ibo'), fprintf(h, '\nBER vs IBO, Es/N0 = %g dB (per data symbol)', cfg.SNR_ibo);
    else, fprintf(h, '\nBER vs Es/N0 (per data symbol), IBO = %g dB (NaN = no PA)', cfg.IBO_fix); end
    fprintf(h, ', EVA %g km/h, step %d (K=%d bins), Rapp p=%g, RC %g, LDPC r=1/2 n=%d, LMMSE, %d frames\n', ...
        cfg.speed_kmh, cfg.step, cfg.K, cfg.rapp_p, cfg.alpha, cfg.Nb, F);
    for kk = 1:2
        if kk == 1, fprintf(h, 'UNCODED\n'); B = ber; else, fprintf(h, 'CODED\n'); B = cber; end
        fprintf(h, '%-12s', 'case'); fprintf(h, '%10g', xv); fprintf(h, '\n');
        for c = 1:nC, fprintf(h, '%-12s', cfg.case_names{c}); fprintf(h, '%10.2e', B(c, :)); fprintf(h, '\n'); end
    end
    fprintf(h, 'min info-bit errors per point (coded, all cases): %s\n', mat2str(min(E(:, :, 2), [], 1)));
    fprintf(h, 'CODED FRAME ERROR RATE\n'); fprintf(h, '%-12s', 'case'); fprintf(h, '%10g', xv); fprintf(h, '\n');
    for c = 1:nC, fprintf(h, '%-12s', cfg.case_names{c}); fprintf(h, '%10.2e', fer(c, :)); fprintf(h, '\n'); end
end
fclose(fid);
end

function out = run_aclr(cfg)
nC = numel(cfg.case_names); ib = [NaN cfg.IBO_aclr]; nI = numel(ib); nf = cfg.MN*cfg.L;
P = zeros(nf, nC, nI); papr = zeros(cfg.N_aclr, nC); t0 = tic;
parfor f = 1:cfg.N_aclr
    rng(cfg.seed*1e7 + 6e6 + f, 'twister');
    d = qammod(randi([0 1], cfg.Nb, 1), cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    X = zeros(cfg.M, cfg.N); X(1:cfg.M_data, cfg.idx) = reshape(d, cfg.M_data, cfg.K) * sqrt(cfg.N / cfg.K);
    Pf = zeros(nf, nC, nI); pr = zeros(1, nC);
    for c = 1:nC
        s = tx_samples(cfg, X, c); [~, pr(c), y] = txrx(s, cfg, []);
        for i = 1:nI
            if isnan(ib(i)), yy = y; else, yy = rapp(y, ib(i), cfg.rapp_p); end
            Pf(:, c, i) = abs(fft(yy)).^2;
        end
    end
    P = P + Pf; papr(f, :) = pr;
end
f = [0:nf/2-1, -nf/2:-1]' / cfg.MN; B = (1 + cfg.alpha)/2;
inb = abs(f) < B; adj = abs(f) >= B & abs(f) < 3*B;
aclr = squeeze(10*log10(0.5*sum(P(adj, :, :), 1) ./ sum(P(inb, :, :), 1)));
pq = [quantile(papr, 0.99); quantile(papr, 0.999)];
out = struct('aclr', aclr, 'ibo', ib, 'names', {cfg.case_names}, 'papr_1e2_1e3', pq, 'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, [cfg.base '_ACLR']); save([fn '.mat'], 'out');
fid = fopen([fn '_summary.txt'], 'w');
for h = [1 fid]
    fprintf(h, '\nACLR (dB) after Rapp p=%g, step %d, %d frames (NaN = no PA); PAPR @1e-2/@1e-3 (dB, L=%d)\n', cfg.rapp_p, cfg.step, cfg.N_aclr, cfg.L);
    fprintf(h, '%-12s', 'case'); fprintf(h, '%8g', ib); fprintf(h, '   PAPR\n');
    for c = 1:nC, fprintf(h, '%-12s', cfg.case_names{c}); fprintf(h, '%8.2f', aclr(c, :)); fprintf(h, '   %5.2f/%5.2f\n', pq(1, c), pq(2, c)); end
end
fclose(fid);
end
