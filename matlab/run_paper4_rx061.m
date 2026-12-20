% run_paper4_rx061.m -- re-run of every coded result of Paper 4 with the receive low-pass filter at the signal bandwidth,
% RXBW = (1 + alpha)/2 = 0.61 (published runs: RXBW = 1.0). Prepared with Claude, 2026-12-14, after the reproducibility audit.
% Simulators Paper4_DFTs_OTFS_v4.m and _v5.m are the published files, UNCHANGED (RXBW is a standard cfg override).
% Same seeds, frame counts, SNR/IBO grids and cases as run_paper4_v4.m, run_paper4_v5.m and run_paper4_v7speed.m.
% Not repeated: the ACLR runs (computed on the transmit signal before the receive filter, so independent of RXBW)
% and s1_p2_ibo3 (already done in the audit run of 14 Dec 2026, identical settings).
% Estimated run time on this PC: about 6.5 hours. Results: Paper4_results_rx061\  Log: rx061_log.txt
diary('rx061_log.txt'); t0 = tic;
rx = {'RXBW', 0.61, 'out_dir', 'Paper4_results_rx061'};
Paper4_DFTs_OTFS_v4('quick', rx{:});                                          % 8-frame smoke test

%% Part A: run_paper4_v4 (500 km/h, 4000 frames)
c3 = {'case_names', {'OTFS', 'Q=4', 'DFT-s'}, 'case_Q', [16 4 1], 'case_b', [0 0 0]};
c5 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.15', 'FDSS b=0.3', 'FDSS b=0.45'}, ...
      'case_Q', [16 1 1 1 1], 'case_b', [0 0 0.15 0.3 0.45]};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'IBO_fix', NaN, 'SNR_grid', 13:0.5:21, rx{:}, 'tag', 's1_noPA');
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 3, 'SNR_grid', 14:0.5:22, c3{:}, rx{:}, 'tag', 's1_p10_ibo3');
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 1, 'SNR_grid', 15:0.5:25, c3{:}, rx{:}, 'tag', 's1_p10_ibo1');
Paper4_DFTs_OTFS_v4('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', 18, 'IBO_grid', 0:0.5:10, c5{:}, rx{:}, 'tag', 's1_p2_snr18');
Paper4_DFTs_OTFS_v4('snr', 'step', 4, 'IBO_fix', NaN, 'SNR_grid', 12:0.5:20, c5{:}, rx{:}, 'tag', 's4_noPA');
Paper4_DFTs_OTFS_v4('snr', 'step', 4, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 14:0.5:22, c4{:}, rx{:}, 'tag', 's4_p2_ibo3');
Paper4_DFTs_OTFS_v4('ibo', 'step', 4, 'rapp_p', 2, 'SNR_ibo', 18, 'IBO_grid', 0:0.5:10, c5{:}, rx{:}, 'tag', 's4_p2_snr18');
fprintf('\n=== Part A finished at %.0f s ===\n', toc(t0));

%% Part B: run_paper4_v5 (total degradation, block allocation; 2000 frames)
c4b = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3], 'frames', 2000, 'rapp_p', 2};
ibos  = [2 3 4 5 6 7 8];
grids = {16:0.5:30, 15:0.5:25, 15:0.5:25, 14:0.5:22, 14:0.5:22, 14:0.5:22, 14:0.5:22};
Paper4_DFTs_OTFS_v5('snr', 'step', 4, 'alloc', 'block', 'IBO_fix', NaN, 'SNR_grid', 12:0.5:20, c4b{:}, rx{:}, 'tag', 'blk_noPA');
sets = {{'step', 1, 'alloc', 'interleaved', 'tag0', 'full'}, ...
        {'step', 4, 'alloc', 'interleaved', 'tag0', 'int'}, ...
        {'step', 4, 'alloc', 'block',       'tag0', 'blk'}};
for k = 1:numel(sets)
    st = sets{k};
    for i = 1:numel(ibos)
        Paper4_DFTs_OTFS_v5('snr', st{1:4}, 'IBO_fix', ibos(i), 'SNR_grid', grids{i}, c4b{:}, rx{:}, ...
                            'tag', sprintf('td_%s_ibo%g', st{6}, ibos(i)));
    end
end
% the published TD runs at IBO 0 and 1 dB use the same settings with the grid 15:0.5:28 (checked in their .mat files)
for k = 1:numel(sets)
    st = sets{k};
    for ib = [0 1]
        Paper4_DFTs_OTFS_v5('snr', st{1:4}, 'IBO_fix', ib, 'SNR_grid', 15:0.5:28, c4b{:}, rx{:}, ...
                            'tag', sprintf('td_%s_ibo%g', st{6}, ib));
    end
end
fprintf('\n=== Part B finished at %.0f s ===\n', toc(t0));

%% Part C: run_paper4_v7speed (120 km/h, 4000 frames)
v = {'speed_kmh', 120, 'rapp_p', 2, 'alloc', 'interleaved'};
Paper4_DFTs_OTFS_v5('snr', 'step', 1, v{:}, c4{:}, 'IBO_fix', NaN, 'SNR_grid', 11:0.5:24, rx{:}, 'tag', 'v120_s1_noPA');
Paper4_DFTs_OTFS_v5('snr', 'step', 1, v{:}, c4{:}, 'IBO_fix', 3,   'SNR_grid', 12:0.5:26, rx{:}, 'tag', 'v120_s1_p2_ibo3');
Paper4_DFTs_OTFS_v5('ibo', 'step', 1, v{:}, c4{:}, 'SNR_ibo', 18,  'IBO_grid', 0:0.5:10,  rx{:}, 'tag', 'v120_s1_p2_snr18');
Paper4_DFTs_OTFS_v5('snr', 'step', 4, v{:}, c4{:}, 'IBO_fix', NaN, 'SNR_grid', 10:0.5:23, rx{:}, 'tag', 'v120_s4_noPA');
Paper4_DFTs_OTFS_v5('snr', 'step', 4, v{:}, c4{:}, 'IBO_fix', 3,   'SNR_grid', 12:0.5:25, rx{:}, 'tag', 'v120_s4_p2_ibo3');
Paper4_DFTs_OTFS_v5('ibo', 'step', 4, v{:}, c4{:}, 'SNR_ibo', 18,  'IBO_grid', 0:0.5:10,  rx{:}, 'tag', 'v120_s4_p2_snr18');
fprintf('\n=== run_paper4_rx061 finished in %.0f s ===\n', toc(t0)); diary off;
