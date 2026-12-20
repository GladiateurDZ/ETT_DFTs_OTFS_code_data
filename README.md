# Coded DFT-spread OTFS behind a nonlinear PA — code and results (version 1.2)

Simulation code, raw results and analysis scripts for the paper

> N. Benadjina and M. Lashab, "Coded Performance of DFT-Spread OTFS behind a Nonlinear Power Amplifier:
> Back-Off Gain, Doppler Allocation and the Limits of Pulse Shaping," submitted to the
> *International Journal of Communication Systems* (Wiley), 2026.

Laboratory of Electronics and New Technologies (LENT), Larbi Ben M'hidi University, Oum El Bouaghi, Algeria.

## What changed in version 1.2

- **Receive filter.** Every link result with a power amplifier (PA) was recomputed with the receive low-pass filter
  matched to the signal band, |f| < (1+α)/(2T) = 0.61/T for α = 0.22 (`RXBW = 0.61`). Versions 1.0 and 1.1
  used |f| < 1/T (`RXBW = 1.0`). That filter is wider than the signal band, so out-of-band PA distortion
  folds into the band when the signal is sampled at the symbol rate. With the matched filter the PA gains of
  DFT-s-OTFS are 0.1–1.4 dB smaller. Results without a PA change by at most 0.01 dB. PAPR and ACLR values do
  not change, because they do not involve the receive filter.
- The simulators `Paper4_DFTs_OTFS_v4.m` and `Paper4_DFTs_OTFS_v5.m` are unchanged: `RXBW` is an option, set by
  the new batch script `matlab/run_paper4_rx061.m`.
- The new results are in `results/matlab_rx061/` and `results/analysis_rx061/`, and `figures/` now holds the
  figures of the paper made from them. The wide-filter results of versions 1.0/1.1 stay, unchanged and for
  comparison only, in `results/matlab/` and `results/analysis/`; their figures are in `figures_rxbw1.0/`.
- New Python copies with the matched filter: `python/p4sim_rx061.py`, `python/pa_test_rx061.py`,
  `python/pa_aware_rx061.py`. The originals are unchanged.
- Added files that were missing: `python/dfts.py` (needed by `p4sim.py`), `python/design_a0.22.json` and
  `python/design_a0.5.json` (needed by `validate.py` and `pa_test.py`).
- Corrected the reproduction instructions (MATLAB output folder) and the title and journal.

## Contents

| Folder | Content |
|---|---|
| `matlab/` | Link-level simulators (MATLAB) and the batch scripts that produced every coded result. |
| `python/` | PAPR engine, pulse library, pulse design, level-crossing analysis, filter studies and the analysis scripts that turn the MATLAB results into the tables and figures. Run all scripts from inside this folder. |
| `results/matlab_rx061/` | Raw MATLAB results of the paper (`.mat`, with per-frame error counts), their text summaries and the run logs (receive filter 0.61/T). |
| `results/analysis_rx061/` | Outputs of `analyse_v4.py`, `analyse_v5.py` and `analyse_v120.py` on `results/matlab_rx061/`. |
| `results/python/` | Outputs of the Python scripts (`.txt` / `.json`), including the `*_rx061*` outputs. |
| `figures/` | Figures 1–4 of the paper. |
| `results/matlab/`, `results/analysis/`, `figures_rxbw1.0/` | The same studies with the wider receive filter \|f\| < 1/T (versions 1.0/1.1), for comparison only. |

The ACLR files (`*_ACLR.mat`) are computed at the PA output, before any receive filter, so the same files serve
both sets (they are copied into `results/matlab_rx061/`). The run `P4v4_..._20261214_150956_s1_p2_ibo3_SNR.mat` was made with the same simulator and settings
in a separate session (log `results/matlab_rx061/Paper4_rx061_s1_p2_ibo3_log.txt`, tag `audit_rx061_p2_ibo3`), so
`run_paper4_rx061.m` does not repeat it; `matlab/run_paper4_rx061_s1_p2_ibo3.m` regenerates it.

Note on the 120 km/h runs: their IBO sweeps at Es/N0 = 18 dB (`*_v120_s*_p2_snr18_IBO.mat`) are included for
completeness but give no required IBO, because at 120 km/h even the link without PA needs more than 18 dB for
coded BER 1e-3.

## System setting (all link results)

ZP-OTFS, M = 64 delay bins, N = 16 Doppler bins, 8 zero-pad rows, 16-QAM, Δf = 30 kHz, fc = 4 GHz, EVA channel
(9 paths) with fractional Jakes Doppler at 500 km/h (120 km/h for the second-speed check), RC pulse α = 0.22,
four-times oversampling, Rapp PA (p = 2 or 10) on the oversampled signal, receive filter |f| < (1+α)/(2T),
per-slot LMMSE detection, rate-1/2 LDPC code spanning the frame (k = 1792, n = 3584 for full occupancy; k = 448,
n = 896 for 4 of 16 Doppler columns), 30 decoding iterations.

## Where each result comes from

| Paper item | Script | Output |
|---|---|---|
| Level-crossing prediction vs Monte Carlo | `python/rice.py`, `python/rice_decomp.py` | `results/python/rice_validation_F100000.json`, `rice_decomp.json` |
| Eleven pulses (PF, ripple, PAPR, ACLR) and the Q family | `python/unified.py` (engine `engine.py`, pulses `pulses.py`) | `results/python/unified_papr.txt/.json` |
| N sweep | `python/nsweep_zp.py` | `results/python/nsweep_zp.txt` |
| Oversampling check L = 4, 8, 16 | `python/papr_oversampling_check.py` | `results/python/papr_oversampling_check.json` |
| Numerically optimised Nyquist family (appendix coefficients) | `python/design.py`, `python/validate.py` | `python/design_a0.22.json`, `results/python/design_a022.txt`, `validate.txt` |
| Independent PAPR check of the −60 dB design | `python/pareto_new60_check.py` | `results/python/pareto_new60_papr.json` |
| PA-aware pulse | `python/pa_aware_rx061.py 0.22 2 2` | `results/python/pa_aware_rx061_a022_ibo2_p2.txt` |
| Required IBO of the pulses behind the PA (uncoded) | `python/pa_test_rx061.py` (uses `p4sim_rx061.py`, `dfts.py`) | `results/python/pa_test_rx061.txt` |
| Circulant Dirichlet comparison | `python/cdps_check.py` | `results/python/cdps_check.txt` |
| Partial-response / FDSS filters and mask-limited back-off | `python/pr_test.py`, `python/mask_test_fair.py` | `results/python/pr_test.txt`, `mask_test_fair.txt` |
| Uncoded check of the interleaved allocation (no PA) | `python/zhu_check.py` (uses `p4sim.py`; prints its result) | — |
| PAPR of the FDSS strengths and of the block allocation | `python/fdss_b_papr.py`, `python/blk_papr.py` (`engine_blk.py`) | `results/python/fdss_b_papr.json`, `blk_papr.json` |
| Cross-check of the Python PAPR engine against MATLAB | `python/check_matlab.py` | printed |
| Coded results at 500 km/h (Q family, soft PA, FDSS strength, appendix error tables), Figures 1–3 | `matlab/run_paper4_rx061.m` Part A (simulator `Paper4_DFTs_OTFS_v4.m`), then `python/analyse_v4.py` | `results/matlab_rx061/P4v4_*`, `results/analysis_rx061/v4_analysis.*` |
| Total degradation (full, interleaved, block), Figure 4 | `matlab/run_paper4_rx061.m` Part B (simulator `Paper4_DFTs_OTFS_v5.m`), then `python/analyse_v5.py` | `results/matlab_rx061/P4v5_*_td_*`, `*_blk_*`, `results/analysis_rx061/v5_analysis.*` |
| Second speed, 120 km/h | `matlab/run_paper4_rx061.m` Part C (simulator `Paper4_DFTs_OTFS_v5.m` with `speed_kmh` = 120), then `python/analyse_v120.py` | `results/matlab_rx061/P4v5_*_v120_*`, `results/analysis_rx061/v120_analysis.*` |

## How to reproduce

1. Requirements
   - MATLAB R2023a with the Communications Toolbox (`qammod`, `ldpcEncode`, `ldpcDecode`) and, for the `parfor`
     loops, the Parallel Computing Toolbox.
   - Python 3 with NumPy, SciPy and Matplotlib.
2. Coded results: in MATLAB, `cd matlab` and run `run_paper4_rx061`. It writes to `matlab/Paper4_results_rx061/`.
   Run time on a 4-core PC: 22 860 s (about 6.4 h). Then run `run_paper4_rx061_s1_p2_ibo3` for the one sweep
   (full occupancy, p = 2, IBO 3 dB) that the main script does not repeat.
   The wide-filter set in `results/matlab/` comes from `run_paper4_v4`, `run_paper4_v5` and `run_paper4_v7speed`
   (receive filter `RXBW = 1.0`, as in version 1.1).
   All random-number seeds are fixed in the code (frame seed base 5, parity-check matrix seed 7, bit-interleaver
   seed 2026), so the results are regenerated exactly.
3. Analysis: from `python/`, run
   `python analyse_v4.py <results_folder> ../out`, then `python analyse_v5.py <results_folder> ../out` and
   `python analyse_v120.py <results_folder> ../out` (both read `v4_analysis.json` written by the first).
   Use `../results/matlab_rx061` to reproduce `results/analysis_rx061/` from the stored files (or
   `../results/matlab` for the wide-filter set), or `../matlab/Paper4_results_rx061` (plus the `*_ACLR.mat` files
   from `../results/matlab_rx061`) after a new MATLAB run.
   On some Python installations the environment variable `PYTHONSAFEPATH` must be unset, because the scripts
   import modules from their own folder.
4. PAPR and pulse studies: run the scripts in the table above from `python/`.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). Please cite the paper (see `CITATION.cff`).
