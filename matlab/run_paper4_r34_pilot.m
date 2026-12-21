% run_paper4_r34_pilot.m -- PILOT for the rate-3/4 check of Paper 4 (approved by the author, 20 Dec 2026).
% Purpose: locate the waterfall of every rate-3/4 sweep with few frames (300), so that the main 4000-frame run
% (run_paper4_r34_main.m, written after this pilot) uses grids that bracket coded BER 1e-3.
% Simulator: Paper4_DFTs_OTFS_v6.m = Paper4_DFTs_OTFS_v4.m + cfg.code_rate (v4 itself is not modified).
% All settings as in run_paper4_rx061.m (RXBW 0.61, EVA 500 km/h, seeds) except code_rate = 0.75 and frames = 300.
% Results: Paper4_results_r34_pilot\   Log: r34_pilot_log.txt.   Estimated run time: 10-20 min.
diary('r34_pilot_log.txt'); t0 = tic;

%% Step 0: v6 with code_rate 0.5 must reproduce v4 exactly (8-frame smoke test, same arguments)
q = {'RXBW', 0.61, 'out_dir', 'Paper4_results_r34_pilot'};
A = Paper4_DFTs_OTFS_v4('quick', q{:});
B = Paper4_DFTs_OTFS_v6('quick', q{:}, 'code_rate', 0.5);
fprintf('\n*** CHECK v6(r=0.5) == v4: max |err difference| = %g (must be 0) ***\n', max(abs(A.snr.err(:) - B.snr.err(:))));
C = Paper4_DFTs_OTFS_v6('quick', q{:}, 'code_rate', 0.75);
fprintf('*** r=3/4 smoke test: Ninfo = %d, Nb = %d ***\n', C.cfg.Ninfo, C.cfg.Nb);

%% Step 1: pilot sweeps, rate 3/4, 300 frames, 1 dB grids
r = {'RXBW', 0.61, 'out_dir', 'Paper4_results_r34_pilot', 'code_rate', 0.75, 'frames', 300};
c3 = {'case_names', {'OTFS', 'Q=4', 'DFT-s'}, 'case_Q', [16 4 1], 'case_b', [0 0 0]};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'IBO_fix', NaN, 'SNR_grid', 16:1:30, c4{:}, r{:}, 'tag', 'P_s1_noPA');
Paper4_DFTs_OTFS_v6('snr', 'step', 4, 'IBO_fix', NaN, 'SNR_grid', 14:1:30, c4{:}, r{:}, 'tag', 'P_s4_noPA');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 18:1:36, c4{:}, r{:}, 'tag', 'P_s1_p2_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 4, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 16:1:34, c4{:}, r{:}, 'tag', 'P_s4_p2_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 3, 'SNR_grid', 18:1:34, c3{:}, r{:}, 'tag', 'P_s1_p10_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 1, 'SNR_grid', 18:1:38, c3{:}, r{:}, 'tag', 'P_s1_p10_ibo1');
Paper4_DFTs_OTFS_v6('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', 23, 'IBO_grid', 0:1:12, c4{:}, r{:}, 'tag', 'P_s1_p2_snr23');
Paper4_DFTs_OTFS_v6('ibo', 'step', 4, 'rapp_p', 2, 'SNR_ibo', 22, 'IBO_grid', 0:1:12, c4{:}, r{:}, 'tag', 'P_s4_p2_snr22');
fprintf('\n=== run_paper4_r34_pilot finished in %.0f s ===\n', toc(t0)); diary off;
