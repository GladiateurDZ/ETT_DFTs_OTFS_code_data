# Pulse shaping and Doppler-domain DFT spreading for OTFS under a nonlinear PA — code and results

Simulation code, raw results and analysis scripts for the paper

> N. Benadjina and M. Lashab, "Pulse Shaping and Doppler-Domain Discrete Fourier Transform Spreading for
> Orthogonal Time Frequency Space Modulation: Peak-to-Average Power Ratio and Coded Performance under a Nonlinear
> Power Amplifier," submitted to *Transactions on Emerging Telecommunications Technologies*, 2026.

Laboratory of Electronics and New Technologies (LENT), Larbi Ben M'hidi University, Oum El Bouaghi, Algeria.

## Contents

| Folder | Content |
|---|---|
| `matlab/` | Link-level simulator (MATLAB) and the batch scripts that produced every coded result. |
| `python/` | PAPR engine, pulse library, pulse design, level-crossing analysis, filter studies and the analysis scripts that turn the MATLAB results into the tables and figures. All scripts are meant to be run from inside this folder. |
| `results/matlab/` | Raw MATLAB results (`.mat`, with per-frame error counts) and their text summaries. |
| `results/python/` | Outputs of the Python scripts (`.txt` / `.json`). |
| `results/analysis/` | Outputs of `analyse_v4.py` and `analyse_v5.py` (required Es/N0 or IBO, bootstrap CIs, TD). |
| `figures/` | Figures 1–4 of the paper. |

Note on the 120 km/h run: its IBO sweeps at Es/N0 = 18 dB (`*_v120_s*_p2_snr18_IBO.mat`) are included for completeness but give no required IBO, because at 120 km/h even the link without PA needs more than 18 dB for coded BER 1e-3.

## System setting (all link results)

ZP-OTFS, M = 64 delay bins, N = 16 Doppler bins, 8 zero-pad rows, 16-QAM, Δf = 30 kHz, fc = 4 GHz, EVA channel
(9 paths) with fractional Jakes Doppler at 500 km/h (120 km/h for the second-speed check), RC pulse α = 0.22,
four-times oversampling, Rapp PA (p = 2 or 10) on the oversampled signal, per-slot LMMSE detection, rate-1/2
LDPC code spanning the frame (k = 1792, n = 3584 for full occupancy; k = 448, n = 896 for 4 of 16 interleaved
Doppler columns), 30 decoding iterations.

## Where each result comes from

| Paper item | Script | Output |
|---|---|---|
| Table 1 (level-crossing prediction vs Monte Carlo) | `python/rice.py`, `python/rice_decomp.py` | `results/python/rice_validation_F100000.json`, `rice_decomp.json` |
| Table 2 (eleven pulses: PF, ripple, PAPR, ACLR) and Table 3 (Q family) | `python/unified.py` (engine `engine.py`, pulses `pulses.py`) | `results/python/unified_papr.txt/.json` |
| N sweep (Sec. 3) | `python/nsweep_zp.py` | `results/python/nsweep_zp.txt` |
| Oversampling check L = 4, 8, 16 (Sec. 3) | `python/papr_oversampling_check.py` | `results/python/papr_oversampling_check.json` |
| Pareto-optimal Nyquist family (Sec. 3.2, Appendix B, Table 14) | `python/design.py`, `python/validate.py` | `results/python/design_a0.22.json`, `design_a022.txt`, `validate.txt` |
| Independent PAPR check of the −60 dB design (Appendix B) | `python/pareto_new60_check.py` | `results/python/pareto_new60_papr.json` |
| PA-aware pulse (Sec. 3.2, Appendix B) | `python/pa_aware.py` | `results/python/pa_aware_a022_ibo2_p2.txt` |
| Required IBO of the pulses behind the PA (Sec. 3.2) | `python/pa_test.py` (uses `p4sim.py`) | `results/python/pa_test.txt` |
| Circulant Dirichlet comparison (Sec. 3.3) | `python/cdps_check.py` | `results/python/cdps_check.txt` |
| Partial-response / FDSS filters and mask-limited back-off (Sec. 5) | `python/pr_test.py`, `python/mask_test_fair.py` | `results/python/pr_test.txt`, `mask_test_fair.txt` |
| Uncoded check of the interleaved allocation (Sec. 5) | `python/zhu_check.py` (uses `p4sim.py`; prints its result) | — |
| PAPR of the FDSS strengths and of the block allocation | `python/fdss_b_papr.py`, `python/blk_papr.py` (`engine_blk.py`) | `results/python/fdss_b_papr.json`, `blk_papr.json` |
| Cross-check of the Python PAPR engine against MATLAB | `python/check_matlab.py` | printed |
| Tables 4–8, Figures 1–3, Tables 12–13 (coded results, 500 km/h) | `matlab/run_paper4_v4.m` (simulator `Paper4_DFTs_OTFS_v4.m`), then `python/analyse_v4.py` | `results/matlab/P4v4_*`, `results/analysis/v4_analysis.*` |
| Table 9 and Figure 4 (total degradation, block allocation) | `matlab/run_paper4_v5.m` (simulator `Paper4_DFTs_OTFS_v5.m`), then `python/analyse_v5.py` | `results/matlab/P4v5_*_20261205_*`, `results/analysis/v5_analysis.*` |
| Table 10 (second speed, 120 km/h) | `matlab/run_paper4_v7speed.m` (simulator `Paper4_DFTs_OTFS_v5.m`, unchanged, with `speed_kmh` = 120), then `python/analyse_v120.py` | `results/matlab/P4v5_*_v120_*`, `results/matlab/Paper4_v7speed_log.txt`, `results/analysis/v120_analysis.*` |

Table and figure numbers refer to the submitted version of the paper.

## How to reproduce

1. Requirements
   - MATLAB R2023a with the Communications Toolbox (`qammod`, `ldpcEncode`, `ldpcDecode`) and, for the `parfor`
     loops, the Parallel Computing Toolbox.
   - Python 3 with NumPy, SciPy and Matplotlib.
2. Coded results: in MATLAB, `cd matlab` and run `run_paper4_v4`, `run_paper4_v5` and `run_paper4_v7speed`.
   Run times on a 4-core PC: about 2.5–3 h, 2.5 h and 1.6 h (measured for the last: 5742 s). All random-number seeds are fixed in the code
   (frame seed base 5, parity-check matrix seed 7, bit-interleaver seed 2026), so the results are regenerated exactly.
3. Analysis: from `python/`, run
   `python analyse_v4.py ../results/matlab ../out` and then `python analyse_v5.py ../results/matlab ../out`
   and `python analyse_v120.py ../results/matlab ../out` (both read `v4_analysis.json` written by the first).
   The outputs are identical to the files in `results/analysis/`.
4. PAPR and pulse studies: run the scripts in the table above from `python/`.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). Please cite the paper (see `CITATION.cff`).
