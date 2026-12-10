"""Total degradation (TD) and block allocation from the v5 run (+ v4 no-PA references).
TD(IBO) = required Es/N0 for coded BER 1e-3 at that IBO + IBO. Bootstrap over frames, the same resample for all
waveforms and all IBO values (all sweeps share the frame seeds). Usage: python3 analyse_v5.py <results_dir> <out_dir>"""
import glob, json, sys, os, numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
RD, OD = sys.argv[1], sys.argv[2]; os.makedirs(OD, exist_ok=True); TGT = 1e-3; NB = 1000
IBOS = [0, 1, 2, 3, 4, 5, 6, 7, 8]; CASES = ['OTFS', 'DFT-s', 'FDSS b=0.3']; ALLOC = ['full', 'int', 'blk']
rng = np.random.default_rng(7)

def load(pat):
    f = sorted(glob.glob(f'{RD}/{pat}')); assert f, pat
    return sio.loadmat(f[-1], squeeze_me=True, struct_as_record=False)['out'], os.path.basename(f[-1])

def req(x, ber):
    if np.any(np.isnan(ber)): return np.nan
    for i in range(1, len(x)):
        if ber[i] < TGT <= ber[i-1]:
            t = (np.log10(TGT) - np.log10(ber[i-1])) / (np.log10(ber[i]) - np.log10(ber[i-1])); return x[i-1] + t*(x[i]-x[i-1])
    return np.nan

def errs(o, names):
    nm = list(np.atleast_1d(o.names)); E = np.asarray(o.err_frames)[:, :, 1, :].astype(float)
    Z = np.full_like(E[0], np.nan)                                   # case not simulated at this IBO -> NaN
    return np.asarray(o.x, float), np.stack([E[nm.index(n)] if n in nm else Z for n in names]), float(o.Ninfo)

data = {}; files = {}
for a in ALLOC:
    for ibo in IBOS:
        o, fn = load(f'P4v5_*td_{a}_ibo{ibo}_SNR.mat'); data[(a, ibo)] = errs(o, CASES); files[f'{a}_ibo{ibo}'] = fn
ref = {}
o, fn = load('P4v4_*s1_noPA_SNR.mat'); ref['full'] = errs(o, CASES); files['full_noPA'] = fn
o, fn = load('P4v4_*s4_noPA_SNR.mat'); ref['int'] = errs(o, CASES); files['int_noPA'] = fn
o, fn = load('P4v5_*blk_noPA_SNR.mat'); ref['blk'] = errs(o, CASES); files['blk_noPA'] = fn
F = data[('full', 2)][1].shape[2]

def curves(idx=None):
    """TD[a][c][i] and no-PA required Es/N0; idx = frame resample (None = all frames)."""
    out = {}; nopa = {}
    for a in ALLOC:
        x, E, Ni = ref[a]; Fr = E.shape[2]
        ii = np.arange(Fr) if idx is None else idx % Fr          # v4 no-PA runs have 4000 frames; first 2000 shared seeds
        if idx is None: ii = np.arange(min(Fr, F))
        nopa[a] = [req(x, E[c][:, ii].sum(1) / (len(ii)*Ni)) for c in range(len(CASES))]
        T = np.full((len(CASES), len(IBOS)), np.nan)
        for j, ibo in enumerate(IBOS):
            x, E, Ni = data[(a, ibo)]; jj = np.arange(F) if idx is None else idx
            for c in range(len(CASES)): T[c, j] = req(x, E[c][:, jj].sum(1) / (len(jj)*Ni)) + ibo
        out[a] = T
    return out, nopa

def tdmin(T):
    """minimum over the IBO grid, refined by a parabola through the minimum and its neighbours."""
    res = []
    for row in T:
        if np.all(np.isnan(row)): res.append((np.nan, np.nan)); continue
        j = int(np.nanargmin(row))
        if 0 < j < len(row)-1 and not np.isnan(row[j-1]) and not np.isnan(row[j+1]):
            y0, y1, y2 = row[j-1], row[j], row[j+1]; d = (y0 - 2*y1 + y2)
            off = 0.5*(y0 - y2)/d if d > 0 else 0.0; off = float(np.clip(off, -1, 1))
            res.append((y1 - 0.25*(y0 - y2)*off, IBOS[j] + off))
        else: res.append((row[j], IBOS[j]))
    return res

T0, N0 = curves(); M0 = {a: tdmin(T0[a]) for a in ALLOC}
B = {a: np.full((NB, len(CASES)), np.nan) for a in ALLOC}
for b in range(NB):
    idx = rng.integers(0, F, F); T, _ = curves(idx)
    for a in ALLOC: B[a][b] = [m[0] for m in tdmin(T[a])]
res = {'files': files, 'frames': F, 'ibos': IBOS, 'cases': CASES}
for a in ALLOC:
    ci = np.nanpercentile(B[a], [2.5, 97.5], axis=0).T
    d = B[a][:, 0] - B[a][:, 1]; d2 = B[a][:, 2] - B[a][:, 1]
    res[a] = dict(TD=T0[a].tolist(), noPA=N0[a], TDmin=[m[0] for m in M0[a]], IBOopt=[m[1] for m in M0[a]], TDmin_ci=ci.tolist(),
                  OTFS_minus_DFTs=[float(M0[a][0][0]-M0[a][1][0])] + np.nanpercentile(d, [2.5, 97.5]).tolist(),
                  FDSS_minus_DFTs=[float(M0[a][2][0]-M0[a][1][0])] + np.nanpercentile(d2, [2.5, 97.5]).tolist())
# block allocation, ACLR-limited IBO and PAPR (MATLAB, 1000 frames)
a_, fn = load('P4v5_*blk_ACLR.mat'); files['blk_aclr'] = fn
ib = np.asarray(a_.ibo, float)[1:]; A = np.asarray(a_.aclr)[:, 1:]; nm = list(np.atleast_1d(a_.names))
def mask_ibo(row, m):
    if row[0] <= m: return ib[0]
    for i in range(1, len(ib)):
        if row[i] <= m < row[i-1]: return ib[i-1] + (m-row[i-1])/(row[i]-row[i-1])*(ib[i]-ib[i-1])
    return np.nan
res['blk_aclr'] = {n: {'m35': mask_ibo(A[nm.index(n)], -35), 'm40': mask_ibo(A[nm.index(n)], -40)} for n in CASES}
V4 = json.load(open(os.path.join(OD, 'v4_analysis.json')))
def mask_ibo_of(a, n, m):
    if a == 'blk': return res['blk_aclr'][n]['m%d' % (-m)]
    A = V4['s1_aclr' if a == 'full' else 's4_aclr']; v = A['ibo_m%d' % (-m)][A['names'].index(n)]
    return np.inf if v is None or v != v else v
def td_at(row, ibo):
    r = np.array(row, float); ok = ~np.isnan(r); xi = np.array(IBOS, float)[ok]
    return float(np.interp(ibo, xi, r[ok])) if xi[0] <= ibo <= xi[-1] else np.nan
for a in ALLOC:
    res[a]['mask'] = {}
    for m in (-35, -40):
        res[a]['mask'][m] = {}
        for c, n in enumerate(CASES):
            ib = max(res[a]['IBOopt'][c], mask_ibo_of(a, n, m))
            res[a]['mask'][m][n] = {'IBO': float(ib), 'TD': td_at(res[a]['TD'][c], ib) if np.isfinite(ib) else np.nan}
json.dump(res, open(f'{OD}/v5_analysis.json', 'w'), indent=1, default=lambda v: None if v is None else float(v))
with open(f'{OD}/v5_analysis.txt', 'w') as h:
    for a in ALLOC:
        R = res[a]; h.write(f'\n== {a}: no-PA req Es/N0 {np.round(R["noPA"],2)}\n')
        for c, n in enumerate(CASES):
            h.write(f'  {n:11s} TD(IBO={IBOS}) = {np.round(R["TD"][c],2)}  min {R["TDmin"][c]:.2f} [{R["TDmin_ci"][c][0]:.2f},{R["TDmin_ci"][c][1]:.2f}] at IBO {R["IBOopt"][c]:.1f}\n')
        h.write(f'  OTFS-DFTs TDmin {np.round(R["OTFS_minus_DFTs"],2)}   FDSS-DFTs {np.round(R["FDSS_minus_DFTs"],2)}\n')
    h.write(f'\nblock ACLR-limited IBO: {res["blk_aclr"]}\n')
    for a in ALLOC: h.write(f'mask-constrained TD {a}: {json.dumps(res[a]["mask"], default=float)}\n')
print(open(f'{OD}/v5_analysis.txt').read())
# Figure 4: TD vs IBO
plt.rcParams.update({"font.family": "serif", "font.size": 11.5, "legend.fontsize": 9.5, "axes.labelsize": 12, "axes.grid": True, "grid.alpha": .35, "lines.linewidth": 2.2, "legend.handlelength": 3.6})
COL = {'OTFS': 'C0', 'DFT-s': 'C3', 'FDSS b=0.3': 'C2'}; MK = {'OTFS': 'o', 'DFT-s': 's', 'FDSS b=0.3': '^'}
LAB = {'OTFS': 'OTFS', 'DFT-s': 'DFT-s-OTFS', 'FDSS b=0.3': 'DFT-s-OTFS + FDSS ($b$=0.3)'}
fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.9), sharey=True)
for k, a in enumerate(ALLOC):
    for c, n in enumerate(CASES):
        ax[k].plot(IBOS, T0[a][c], '-', color=COL[n], marker=MK[n], ms=6, label=LAB[n])
        ax[k].axhline(N0[a][c], color=COL[n], ls=':', lw=1.3)
    ax[k].set_xlabel('IBO (dB)'); ax[k].set_title(['(a) full', '(b) interleaved 4/16', '(c) block 4/16'][k], fontsize=11)
ax[0].set_ylabel('TD (dB)'); h_, l_ = ax[0].get_legend_handles_labels()
fig.legend(h_, l_, loc='lower center', ncol=3, fontsize=9, frameon=False); fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f'{OD}/Figure4_total_degradation.pdf'); fig.savefig(f'{OD}/Figure4_total_degradation.png', dpi=800); print('fig ok')
