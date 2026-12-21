% run_paper4_checks.m -- verification runs for Paper 4 v15 (approved by the author, 20 Dec 2026).
% Simulator: Paper4_DFTs_OTFS_v7.m (= v4 + code_rate + chan_order + per-frame ACLR powers + selftest; its defaults
% reproduce v4). Settings as run_paper4_rx061.m: RXBW 0.61, EVA 500 km/h, same seeds and frame counts.
% Results: Paper4_results_checks\   Log: checks_log.txt.   Estimated run time: about 1-1.5 h.
diary('checks_log.txt'); t0 = tic;
rx = {'RXBW', 0.61, 'out_dir', 'Paper4_results_checks'};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
c5 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.15', 'FDSS b=0.3', 'FDSS b=0.45'}, ...
      'case_Q', [16 1 1 1 1], 'case_b', [0 0 0.15 0.3 0.45]};

%% 1. component self-test (rate 1/2 and rate 3/4 codes, full occupancy)
Paper4_DFTs_OTFS_v7('selftest', 'step', 1, c4{:}, rx{:}, 'tag', 'selftest_r05');
Paper4_DFTs_OTFS_v7('selftest', 'step', 1, c4{:}, rx{:}, 'code_rate', 0.75, 'tag', 'selftest_r075');

%% 2. ACLR with per-frame band powers (same seeds/frames as the published ACLR runs -> aggregate must be identical)
Paper4_DFTs_OTFS_v7('aclr', 'step', 1, 'rapp_p', 2, 'N_aclr', 1000, c5{:}, rx{:}, 'tag', 's1_p2_aclrpf');
Paper4_DFTs_OTFS_v7('aclr', 'step', 4, 'rapp_p', 2, 'N_aclr', 1000, c5{:}, rx{:}, 'tag', 's4_p2_aclrpf');

%% 3. channel applied on the oversampled PA output (physical order), full occupancy, Rapp p=2, IBO 3 dB, rate 1/2
Paper4_DFTs_OTFS_v7('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 15:0.5:23, c4{:}, rx{:}, ...
                    'chan_order', 'physical', 'tag', 's1_p2_ibo3_phys');

%% 4. finer interpolation grid (0.25 dB) around the bracketing points, rate 1/2, same seeds as the published sweeps
Paper4_DFTs_OTFS_v7('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 17.75:0.25:21.25, c4{:}, rx{:}, 'tag', 's1_p2_ibo3_fine');
Paper4_DFTs_OTFS_v7('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', 18, 'IBO_grid', 2.5:0.25:7, c4{:}, rx{:}, 'tag', 's1_p2_snr18_fine');
fprintf('\n=== run_paper4_checks finished in %.0f s ===\n', toc(t0)); diary off;
