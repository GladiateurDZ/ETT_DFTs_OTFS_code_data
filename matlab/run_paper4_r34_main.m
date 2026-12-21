% run_paper4_r34_main.m -- MAIN rate-3/4 runs for Paper 4 v15 (approved by the author, 20 Dec 2026).
% Grids chosen from the 300-frame pilot (r34_pilot_log.txt) so that every sweep brackets coded BER 1e-3.
% Simulator Paper4_DFTs_OTFS_v6.m (v4 + code_rate). Settings as run_paper4_rx061.m (RXBW 0.61, EVA 500 km/h,
% 4000 frames, seeds) except code_rate = 0.75. The IBO sweeps use Es/N0 = 21 dB (full) and 22 dB (interleaved),
% about 0.5-1 dB above the OTFS requirement without PA, as Es/N0 = 18 dB is for rate 1/2.
% Results: Paper4_results_r34\   Log: r34_main_log.txt.   Estimated run time: about 1.5 h.
diary('r34_main_log.txt'); t0 = tic;
r = {'RXBW', 0.61, 'out_dir', 'Paper4_results_r34', 'code_rate', 0.75};
c3 = {'case_names', {'OTFS', 'Q=4', 'DFT-s'}, 'case_Q', [16 4 1], 'case_b', [0 0 0]};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'IBO_fix', NaN, 'SNR_grid', 17:0.5:23.5, c4{:}, r{:}, 'tag', 'r34_s1_noPA');
Paper4_DFTs_OTFS_v6('snr', 'step', 4, 'IBO_fix', NaN, 'SNR_grid', 17:0.5:24.5, c4{:}, r{:}, 'tag', 'r34_s4_noPA');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 19:0.5:27.5, c4{:}, r{:}, 'tag', 'r34_s1_p2_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 4, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 19:0.5:27.5, c4{:}, r{:}, 'tag', 'r34_s4_p2_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 3, 'SNR_grid', 18:0.5:25.5, c3{:}, r{:}, 'tag', 'r34_s1_p10_ibo3');
Paper4_DFTs_OTFS_v6('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 1, 'SNR_grid', 19:0.5:27, c3{:}, r{:}, 'tag', 'r34_s1_p10_ibo1');
Paper4_DFTs_OTFS_v6('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', 21, 'IBO_grid', 0:0.5:10, c4{:}, r{:}, 'tag', 'r34_s1_p2_snr21');
Paper4_DFTs_OTFS_v6('ibo', 'step', 4, 'rapp_p', 2, 'SNR_ibo', 22, 'IBO_grid', 0:0.5:10, c4{:}, r{:}, 'tag', 'r34_s4_p2_snr22');
fprintf('\n=== run_paper4_r34_main finished in %.0f s ===\n', toc(t0)); diary off;
