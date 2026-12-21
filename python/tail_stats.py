"""Tail statistics of OTFS delay-time samples for 16-QAM (Sec. 4.2 of the paper, 'How far the Gaussian model holds for QAM').
Each frame: 56 data rows x N Doppler columns of unit-energy 16-QAM symbols, unitary N-point IDFT along the Doppler axis.
Reports the excess kurtosis (theory -0.68/N), circularity |E s^2|/E|s|^2, the Kolmogorov-Smirnov distance of the real part
to N(0,1/2) and the power exceeded with probability 1e-2, 1e-3, 1e-4 against the circular Gaussian value -ln(q).
Usage: python3 tail_stats.py [frames] [seed]   (paper: 20000 frames, seed 11)"""
import sys, numpy as np
from scipy import stats
F = int(sys.argv[1]) if len(sys.argv) > 1 else 20000; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 11
lv = np.array([-3, -1, 1, 3]) / np.sqrt(10)
print(f'Tail statistics of OTFS delay-time samples (16-QAM, unitary N-point DFT along Doppler, 56 data rows, {F} frames, seed {seed})')
for N in (4, 8, 16, 32):
    rng = np.random.default_rng(seed)
    X = lv[rng.integers(0, 4, (F, 56, N))] + 1j * lv[rng.integers(0, 4, (F, 56, N))]
    s = (np.fft.ifft(X, axis=2) * np.sqrt(N)).ravel(); p = np.abs(s) ** 2
    k = np.mean(p ** 2) / np.mean(p) ** 2 - 2
    circ = abs(np.mean(s ** 2)) / np.mean(p)
    ks = stats.kstest(s.real / np.sqrt(0.5), 'norm').statistic
    print(f'N={N:2d}: excess kurtosis {k:.4f} (theory {-0.68 / N:.4f}), |E s^2|/E|s|^2 = {circ:.4f}, KS(real part) = {ks:.4f}')
    for q in (1e-2, 1e-3, 1e-4):
        v = 10 * np.log10(np.quantile(p, 1 - q) / np.mean(p)); g = 10 * np.log10(-np.log(q))
        print(f'      power exceeded with prob {q:g}: {v:.2f} dB (circular Gaussian {g:.2f} dB, diff {v - g:+.2f} dB)')
