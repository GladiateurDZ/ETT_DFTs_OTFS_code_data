% run_paper4_v4.m  -- single reference run for all coded results of Paper 4 (Tables 3 and 4, FDSS b sweep).
% Prepared with Claude, 2026-12-04. Uses Paper4_DFTs_OTFS_v4.m (v2 and v3 unchanged). Seed 5, 4000 frames per sweep.
% Estimated run time on this PC: about 2.5 to 3 hours. Results: Paper4_results\P4v4_*.mat / *_summary.txt
diary('Paper4_v4_log.txt'); t0 = tic;
Paper4_DFTs_OTFS_v4('quick');                                    % 8-frame smoke test (all 6 cases)

c3 = {'case_names', {'OTFS', 'Q=4', 'DFT-s'}, 'case_Q', [16 4 1], 'case_b', [0 0 0]};
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
c5 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.15', 'FDSS b=0.3', 'FDSS b=0.45'}, ...
      'case_Q', [16 1 1 1 1], 'case_b', [0 0 0.15 0.3 0.45]};

% ---- full occupancy (step 1)
% no PA: one run for both tables (independent of the PA model); all six cases incl. Q=4 and the b sweep
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'IBO_fix', NaN, 'SNR_grid', 13:0.5:21, 'tag', 's1_noPA');
% hard PA (Rapp p=10), Table 3
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 3, 'SNR_grid', 14:0.5:22, c3{:}, 'tag', 's1_p10_ibo3');
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 10, 'IBO_fix', 1, 'SNR_grid', 15:0.5:25, c3{:}, 'tag', 's1_p10_ibo1');
% soft PA (Rapp p=2), Table 4
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 15:0.5:23, c4{:}, 'tag', 's1_p2_ibo3');
Paper4_DFTs_OTFS_v4('ibo', 'step', 1, 'rapp_p', 2, 'SNR_ibo', 18, 'IBO_grid', 0:0.5:10, c5{:}, 'tag', 's1_p2_snr18');
Paper4_DFTs_OTFS_v4('aclr', 'step', 1, 'rapp_p', 2, 'N_aclr', 1000, c5{:}, 'tag', 's1_p2');

% ---- interleaved occupancy, 4 of 16 Doppler columns (step 4)
Paper4_DFTs_OTFS_v4('snr', 'step', 4, 'IBO_fix', NaN, 'SNR_grid', 12:0.5:20, c5{:}, 'tag', 's4_noPA');
Paper4_DFTs_OTFS_v4('snr', 'step', 4, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 14:0.5:22, c4{:}, 'tag', 's4_p2_ibo3');
Paper4_DFTs_OTFS_v4('ibo', 'step', 4, 'rapp_p', 2, 'SNR_ibo', 18, 'IBO_grid', 0:0.5:10, c5{:}, 'tag', 's4_p2_snr18');
Paper4_DFTs_OTFS_v4('aclr', 'step', 4, 'rapp_p', 2, 'N_aclr', 1000, c5{:}, 'tag', 's4_p2');

fprintf('\n=== run_paper4_v4 finished in %.0f s ===\n', toc(t0)); diary off;
