% run_paper4_rx061_s1_p2_ibo3.m -- the one sweep of the paper that run_paper4_rx061.m does not repeat:
% full occupancy, Rapp p = 2, IBO 3 dB, receive filter RXBW = 0.61 (same call as in run_paper4_v4.m, plus RXBW).
% The stored result (results/matlab/P4v4_EVA_step1_a0.22_p2_20261214_150956_s1_p2_ibo3_SNR.mat) was produced with
% these settings on 14 Dec 2026 under the tag 'audit_rx061_p2_ibo3' and renamed for the analysis scripts.
c4 = {'case_names', {'OTFS', 'DFT-s', 'FDSS b=0.3'}, 'case_Q', [16 1 1], 'case_b', [0 0 0.3]};
Paper4_DFTs_OTFS_v4('snr', 'step', 1, 'rapp_p', 2, 'IBO_fix', 3, 'SNR_grid', 15:0.5:23, c4{:}, ...
                    'RXBW', 0.61, 'out_dir', 'Paper4_results_rx061', 'tag', 's1_p2_ibo3');
