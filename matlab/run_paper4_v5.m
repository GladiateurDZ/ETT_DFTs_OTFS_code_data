% run_paper4_v5.m -- total degradation (TD) and block allocation for Paper 4. Prepared with Claude, 2026-12-05.
% Uses Paper4_DFTs_OTFS_v5.m (v4 unchanged). Seed 5, 2000 frames per point, Rapp p = 2.
% TD(IBO) = required Es/N0 for coded BER 1e-3 at that IBO + IBO; the no-PA reference comes from the s*_noPA runs.
% Estimated run time on this PC: about 2.5 hours. Results: Paper4_results\P4v5_*.  Log: Paper4_v5_log.txt
diary('Paper4_v5_log.txt'); t0 = tic;
Paper4_DFTs_OTFS_v5('quick', 'alloc', 'block', 'step', 4);         % smoke test of the new allocation

c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3], 'frames', 2000, 'rapp_p', 2};
ibos  = [2 3 4 5 6 7 8];
grids = {16:0.5:30, 15:0.5:25, 15:0.5:25, 14:0.5:22, 14:0.5:22, 14:0.5:22, 14:0.5:22};

% block allocation, 4 of 16 contiguous Doppler bins: no PA and ACLR / PAPR
Paper4_DFTs_OTFS_v5('snr',  'step', 4, 'alloc', 'block', 'IBO_fix', NaN, 'SNR_grid', 12:0.5:20, c4{:}, 'tag', 'blk_noPA');
Paper4_DFTs_OTFS_v5('aclr', 'step', 4, 'alloc', 'block', 'N_aclr', 1000, c4{:}, 'tag', 'blk');

% TD sweeps: full, interleaved 4/16, block 4/16
sets = {{'step', 1, 'alloc', 'interleaved', 'tag0', 'full'}, ...
        {'step', 4, 'alloc', 'interleaved', 'tag0', 'int'}, ...
        {'step', 4, 'alloc', 'block',       'tag0', 'blk'}};
for k = 1:numel(sets)
    st = sets{k};
    for i = 1:numel(ibos)
        Paper4_DFTs_OTFS_v5('snr', st{1:4}, 'IBO_fix', ibos(i), 'SNR_grid', grids{i}, c4{:}, ...
                            'tag', sprintf('td_%s_ibo%g', st{6}, ibos(i)));
    end
end
fprintf('\n=== run_paper4_v5 finished in %.0f s ===\n', toc(t0)); diary off;
