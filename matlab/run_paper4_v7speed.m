% run_paper4_v7speed.m -- second-speed check for the ETT paper (reviewer request), prepared with Claude, 2026-12-10.
% Uses Paper4_DFTs_OTFS_v5.m UNCHANGED, with the override 'speed_kmh', 120 (paper: 500 km/h). Everything else as in
% the paper: EVA, fc 4 GHz, df 30 kHz, M=64, N=16, ZP 8, 16-QAM, RC 0.22, L=4, Rapp p=2, LDPC r=1/2, LMMSE,
% seed 5, 4000 frames per point. Cases: OTFS, DFT-s, DFT-s + FDSS b=0.3. Allocations: full and interleaved 4/16.
% Estimated run time on this PC: about 1 hour. Results: Paper4_results\P4v5_*_v120_*  Log: Paper4_v7speed_log.txt
diary('Paper4_v7speed_log.txt'); t0 = tic;
v  = {'speed_kmh', 120, 'rapp_p', 2, 'alloc', 'interleaved'};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
Paper4_DFTs_OTFS_v5('quick', v{:}, c4{:});                                      % 8-frame smoke test

% ---- full occupancy
Paper4_DFTs_OTFS_v5('snr', 'step', 1, v{:}, c4{:}, 'IBO_fix', NaN, 'SNR_grid', 11:0.5:24, 'tag', 'v120_s1_noPA');
Paper4_DFTs_OTFS_v5('snr', 'step', 1, v{:}, c4{:}, 'IBO_fix', 3,   'SNR_grid', 12:0.5:26, 'tag', 'v120_s1_p2_ibo3');
Paper4_DFTs_OTFS_v5('ibo', 'step', 1, v{:}, c4{:}, 'SNR_ibo', 18,  'IBO_grid', 0:0.5:10,  'tag', 'v120_s1_p2_snr18');
% ---- interleaved occupancy, 4 of 16 Doppler columns
Paper4_DFTs_OTFS_v5('snr', 'step', 4, v{:}, c4{:}, 'IBO_fix', NaN, 'SNR_grid', 10:0.5:23, 'tag', 'v120_s4_noPA');
Paper4_DFTs_OTFS_v5('snr', 'step', 4, v{:}, c4{:}, 'IBO_fix', 3,   'SNR_grid', 12:0.5:25, 'tag', 'v120_s4_p2_ibo3');
Paper4_DFTs_OTFS_v5('ibo', 'step', 4, v{:}, c4{:}, 'SNR_ibo', 18,  'IBO_grid', 0:0.5:10,  'tag', 'v120_s4_p2_snr18');

fprintf('\n=== run_paper4_v7speed finished in %.0f s ===\n', toc(t0)); diary off;
