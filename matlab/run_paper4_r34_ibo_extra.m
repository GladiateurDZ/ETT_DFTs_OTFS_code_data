% run_paper4_r34_ibo_extra.m -- extra rate-3/4 IBO sweeps for Paper 4 v15 (approved by the author, 20 Dec 2026, 13:17).
% Reason: in run_paper4_r34_main.m the full-occupancy IBO sweep used Es/N0 = 21 dB, which equals the OTFS requirement
% without PA at rate 3/4 (20.98 dB), so OTFS never reached coded BER 1e-3. The author asked for two or three Es/N0 values.
% Full occupancy: Es/N0 = 22, 23, 24 dB. Interleaved 4/16: 23, 24 dB (22 dB already run).
% Same simulator and settings as run_paper4_r34_main.m (Paper4_DFTs_OTFS_v6.m, RXBW 0.61, code_rate 0.75, 4000 frames).
% Results: Paper4_results_r34\   Log: r34_ibo_extra_log.txt.   Estimated run time: about 1.5 h.
diary('r34_ibo_extra_log.txt'); t0 = tic;
r = {'RXBW', 0.61, 'out_dir', 'Paper4_results_r34', 'code_rate', 0.75};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
for s = [22 23 24]
    Paper4_DFTs_OTFS_v6('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', s, 'IBO_grid', 0:0.5:10, c4{:}, r{:}, 'tag', sprintf('r34_s1_p2_snr%d', s));
end
for s = [23 24]
    Paper4_DFTs_OTFS_v6('ibo', 'step', 4, 'rapp_p', 2, 'SNR_ibo', s, 'IBO_grid', 0:0.5:10, c4{:}, r{:}, 'tag', sprintf('r34_s4_p2_snr%d', s));
end
fprintf('\n=== run_paper4_r34_ibo_extra finished in %.0f s ===\n', toc(t0)); diary off;
