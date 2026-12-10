"""Analysis of the Paper-4 v4 reference run (Paper4_DFTs_OTFS_v4.m): required Es/N0 / IBO for coded BER 1e-3 with
95% bootstrap CIs over frames (paired across cases), frame error rates, per-point error statistics, ACLR-limited IBO,
operating IBO, figures. Usage: python3 analyse_v4.py <results_dir> <out_dir>"""
import glob, json, sys, os, numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
RD = sys.argv[1]; OD = sys.argv[2]; os.makedirs(OD, exist_ok=True); TGT = 1e-3; NB = 1000
rng = np.random.default_rng(1)

def load(tag, kind):
    f = sorted(glob.glob(f'{RD}/P4v4_*_{tag}_{kind}.mat'))
    assert f, (tag, kind); o = sio.loadmat(f[-1], squeeze_me=True, struct_as_record=False)['out']; return o, os.path.basename(f[-1])

def interp_req(x, ber, tgt=TGT):
    """first crossing of ber below tgt along x, log-linear interpolation; nan if not bracketed."""
    for i in range(1, len(x)):
        if ber[i] < tgt <= ber[i-1]:
            if ber[i] <= 0: return x[i]  # should not happen at the bracketing point (checked below)
            t = (np.log10(tgt) - np.log10(ber[i-1])) / (np.log10(ber[i]) - np.log10(ber[i-1]))
            return x[i-1] + t * (x[i] - x[i-1])
    return np.nan

def sweep_stats(o, xsel=slice(None)):
    names = list(np.atleast_1d(o.names)); x = np.asarray(o.x, float)[xsel]
    Ef = np.asarray(o.err_frames)[:, xsel, 1, :].astype(float)        # nC x nX x F coded info-bit errors
    F = Ef.shape[2]; Ni = float(o.Ninfo); ber = Ef.sum(2) / (F * Ni); fer = (Ef > 0).mean(2)
    req = np.array([interp_req(x, ber[c]) for c in range(len(names))])
    boot = np.full((NB, len(names)), np.nan)
    for b in range(NB):
        idx = rng.integers(0, F, F); bb = Ef[:, :, idx].sum(2) / (F * Ni)
        boot[b] = [interp_req(x, bb[c]) for c in range(len(names))]
    ci = np.nanpercentile(boot, [2.5, 97.5], axis=0).T
    pts = []
    for c in range(len(names)):                                         # bracketing points of each case
        i = next((i for i in range(1, len(x)) if ber[c, i] < TGT <= ber[c, i-1]), None)
        if i is None: pts.append(None); continue
        pts.append([dict(x=float(x[j]), frames=int(F), info_bits=int(F*Ni), errors=int(Ef[c, j].sum()),
                         failed_frames=int((Ef[c, j] > 0).sum()), ber=float(ber[c, j]), fer=float(fer[c, j])) for j in (i-1, i)])
    return dict(names=names, x=x.tolist(), ber=ber.tolist(), fer=fer.tolist(), req=req.tolist(), ci=ci.tolist(),
                boot=boot, pts=pts, F=F, Ninfo=Ni)

def diff_ci(S, a, b):
    d = S['boot'][:, a] - S['boot'][:, b]; return float(S['req'][a] - S['req'][b]), np.nanpercentile(d, [2.5, 97.5]).tolist()

def aclr_ibo(o, mask):
    ib = np.asarray(o.ibo, float)[1:]; A = np.asarray(o.aclr)[:, 1:]; out = []
    for c in range(A.shape[0]):
        a = A[c]; r = np.nan
        for i in range(1, len(ib)):
            if a[i] <= mask < a[i-1]: r = ib[i-1] + (mask - a[i-1]) / (a[i] - a[i-1]) * (ib[i] - ib[i-1]); break
        if a[0] <= mask: r = ib[0]
        out.append(r)
    return np.array(out)

res = {}; files = {}
def put(key, S, fn): res[key] = {k: v for k, v in S.items() if k != 'boot'}; files[key] = fn
S = {}
for st in (1, 4):
    o, fn = load(f's{st}_noPA', 'SNR'); S[f's{st}_noPA'] = sweep_stats(o); put(f's{st}_noPA', S[f's{st}_noPA'], fn)
    o, fn = load(f's{st}_p2_ibo3', 'SNR'); S[f's{st}_p2_ibo3'] = sweep_stats(o); put(f's{st}_p2_ibo3', S[f's{st}_p2_ibo3'], fn)
    o, fn = load(f's{st}_p2_snr18', 'IBO'); S[f's{st}_ibo'] = sweep_stats(o, slice(1, None)); put(f's{st}_ibo', S[f's{st}_ibo'], fn)
    a, fn = load(f's{st}_p2', 'ACLR'); files[f's{st}_aclr'] = fn
    res[f's{st}_aclr'] = dict(names=list(np.atleast_1d(a.names)), ibo=np.asarray(a.ibo, float).tolist(), aclr=np.asarray(a.aclr).tolist(),
                              ibo_m30=aclr_ibo(a, -30).tolist(), ibo_m35=aclr_ibo(a, -35).tolist(), ibo_m40=aclr_ibo(a, -40).tolist())
for tag in ('s1_p10_ibo3', 's1_p10_ibo1'):
    o, fn = load(tag, 'SNR'); S[tag] = sweep_stats(o); put(tag, S[tag], fn)

# paired differences OTFS - DFT-s (and Q=4 - DFT-s)
def idx(S, n): return S['names'].index(n)
pairs = {}
for k in ('s1_noPA', 's1_p2_ibo3', 's1_p10_ibo3', 's1_p10_ibo1', 's4_noPA', 's4_p2_ibo3', 's1_ibo', 's4_ibo'):
    pairs[k] = {'OTFS-DFTs': diff_ci(S[k], idx(S[k], 'OTFS'), idx(S[k], 'DFT-s'))}
    for n in S[k]['names']:
        if n not in ('OTFS', 'DFT-s'): pairs[k][f'{n}-DFTs'] = diff_ci(S[k], idx(S[k], n), idx(S[k], 'DFT-s'))
res['pairs'] = pairs; res['files'] = files
# operating IBO (max of BER-limited IBO at 18 dB and mask-limited IBO), per case of the b sweep
for st in (1, 4):
    I = S[f's{st}_ibo']; A = res[f's{st}_aclr']; op = {}
    for m in (-30, -35, -40):
        op[m] = {}
        for n in I['names']:
            ib_b = I['req'][I['names'].index(n)]; ib_m = A[f'ibo_m{-m}'][A['names'].index(n)]
            ib_b = np.inf if np.isnan(ib_b) else ib_b; ib_m = np.inf if np.isnan(ib_m) else ib_m   # not reached on the grid
            op[m][n] = float(max(ib_b, ib_m))
    res[f's{st}_operating'] = op
json.dump(res, open(f'{OD}/v4_analysis.json', 'w'), indent=1, default=lambda v: None if v is None else float(v))

# ---------------- text summary
with open(f'{OD}/v4_analysis.txt', 'w') as h:
    for k in ('s1_noPA', 's1_p10_ibo3', 's1_p10_ibo1', 's1_p2_ibo3', 's1_ibo', 's4_noPA', 's4_p2_ibo3', 's4_ibo'):
        R = res[k]; h.write(f'\n== {k} ({files[k]}), {R["F"]} frames, {int(R["Ninfo"])} info bits/frame; required x for coded BER 1e-3 [95% bootstrap CI]\n')
        for c, n in enumerate(R['names']):
            h.write(f'  {n:12s} {R["req"][c]:6.2f} [{R["ci"][c][0]:.2f}, {R["ci"][c][1]:.2f}]')
            if R['pts'][c]: h.write('   bracket: ' + ' | '.join(f'x={p["x"]}: err={p["errors"]}, failed frames={p["failed_frames"]}, BER={p["ber"]:.2e}' for p in R['pts'][c]))
            h.write('\n')
        h.write('  paired differences: ' + json.dumps(pairs.get(k, {})) + '\n')
    for st in (1, 4):
        A = res[f's{st}_aclr']; h.write(f'\n== ACLR-limited IBO step {st}: ' + ', '.join(f'{n}: {A["ibo_m35"][i]:.2f}/{A["ibo_m40"][i]:.2f}' for i, n in enumerate(A['names'])) + '  (mask -35/-40)\n')
        h.write(f'   operating IBO: {json.dumps(res[f"s{st}_operating"])}\n')
print(open(f'{OD}/v4_analysis.txt').read())

# ---------------- figures (larger fonts than v3)
plt.rcParams.update({"font.family": "serif", "font.size": 11.5, "legend.fontsize": 9.5, "axes.labelsize": 12, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "axes.grid": True, "grid.alpha": .35, "lines.linewidth": 2.2, "legend.handlelength": 3.6})
COL = {'OTFS': 'C0', 'Q=4': 'C1', 'DFT-s': 'C3', 'FDSS b=0.15': 'C4', 'FDSS b=0.3': 'C2', 'FDSS b=0.45': 'C5'}
MK = {'OTFS': 'o', 'Q=4': 'v', 'DFT-s': 's', 'FDSS b=0.15': 'D', 'FDSS b=0.3': '^', 'FDSS b=0.45': 'P'}
LAB = {'OTFS': 'OTFS', 'Q=4': '$Q=4$', 'DFT-s': 'DFT-s-OTFS', 'FDSS b=0.15': 'FDSS $b$=0.15', 'FDSS b=0.3': 'DFT-s-OTFS + FDSS ($b$=0.3)', 'FDSS b=0.45': 'FDSS $b$=0.45'}
def mincnt(o, xsel=slice(None)):
    return np.asarray(o.err_frames)[:, xsel, 1, :].astype(float).sum(2)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 4.6), sharey=True)
for k, st in enumerate((1, 4)):
    for tag, ls, lab in (('noPA', '-', 'no PA'), ('p2_ibo3', '--', 'IBO 3 dB')):
        o, _ = load(f's{st}_{tag}', 'SNR'); names = list(np.atleast_1d(o.names)); cnt = mincnt(o)
        for n in ('OTFS', 'DFT-s', 'FDSS b=0.3'):
            c = names.index(n); y = np.where(cnt[c] >= 20, np.asarray(o.coded_ber)[c], np.nan)
            ax[k].semilogy(o.x, y, ls, color=COL[n], marker=MK[n], ms=5.5, label=f'{LAB[n]}, {lab}')
    ax[k].set_ylim(1e-5, 0.3); ax[k].set_xlabel(r'$E_s/N_0$ (dB)'); ax[k].set_title(['(a) full Doppler occupancy', '(b) interleaved, 4 of 16 columns'][k], fontsize=11.5)
ax[0].set_ylabel('coded BER'); h_, l_ = ax[0].get_legend_handles_labels()
fig.legend(h_, l_, loc='lower center', ncol=2, fontsize=9.5, frameon=False); fig.tight_layout(rect=(0, 0.2, 1, 1)); fig.savefig(f'{OD}/Figure1_coded_BER_vs_EsN0.pdf'); fig.savefig(f'{OD}/Figure1_coded_BER_vs_EsN0.png', dpi=800)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 4.6))
for st, ls, lab in ((1, '-', 'full'), (4, '--', '4/16')):
    o, _ = load(f's{st}_p2_snr18', 'IBO'); names = list(np.atleast_1d(o.names)); x = np.asarray(o.x, float)[1:]; cnt = mincnt(o, slice(1, None))
    a, _ = load(f's{st}_p2', 'ACLR'); an = list(np.atleast_1d(a.names)); ib = np.asarray(a.ibo, float)[1:]
    for n in ('OTFS', 'DFT-s', 'FDSS b=0.3'):
        c = names.index(n); y = np.where(cnt[c] >= 20, np.asarray(o.coded_ber)[c][1:], np.nan)
        ax[0].semilogy(x, y, ls, color=COL[n], marker=MK[n], ms=5.5, label=f'{LAB[n]}, {lab}')
        ax[1].plot(ib, np.asarray(a.aclr)[an.index(n)][1:], ls, color=COL[n], marker=MK[n], ms=5.5, label=f'{LAB[n]}, {lab}')
ax[0].axhline(1e-3, color='k', lw=1.1, ls=':'); ax[0].set_xlabel('IBO (dB)'); ax[0].set_ylabel('coded BER'); ax[0].set_title(r'(a) coded BER at $E_s/N_0$ = 18 dB', fontsize=11.5)
for m in (-35, -40): ax[1].axhline(m, color='k', lw=1.1, ls=':')
ax[1].set_xlabel('IBO (dB)'); ax[1].set_ylabel('ACLR (dB)'); ax[1].set_title('(b) ACLR after the PA', fontsize=11.5)
h_, l_ = ax[0].get_legend_handles_labels(); fig.legend(h_, l_, loc='lower center', ncol=2, fontsize=9.5, frameon=False)
fig.tight_layout(rect=(0, 0.2, 1, 1)); fig.savefig(f'{OD}/Figure2_BER_ACLR_vs_IBO.pdf'); fig.savefig(f'{OD}/Figure2_BER_ACLR_vs_IBO.png', dpi=800)
# Figure 3: FDSS strength trade-off -- operating IBO versus ACLR mask
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.7), sharey=True); masks = np.arange(-45, -29.5, 0.5)
for k, st in enumerate((1, 4)):
    o, _ = load(f's{st}_p2', 'ACLR'); I = S[f's{st}_ibo']
    for n in ('OTFS', 'DFT-s', 'FDSS b=0.15', 'FDSS b=0.3', 'FDSS b=0.45'):
        ib_ber = I['req'][I['names'].index(n)]
        if np.isnan(ib_ber): continue                      # BER target not reached at this Es/N0 (b = 0.45)
        ib_m = np.array([aclr_ibo(o, m)[list(np.atleast_1d(o.names)).index(n)] for m in masks])
        ax[k].plot(masks, np.maximum(ib_m, ib_ber), color=COL[n], marker=MK[n], ms=5, markevery=4, label=LAB[n] if n != 'FDSS b=0.3' else 'FDSS $b$=0.3')
    ax[k].set_xlabel('ACLR mask (dB)'); ax[k].set_title(['(a) full occupancy', '(b) interleaved, 4 of 16'][k], fontsize=11.5); ax[k].set_ylim(0, 10.5)
ax[0].set_ylabel('operating IBO (dB)'); ax[0].legend(fontsize=9)
fig.tight_layout(); fig.savefig(f'{OD}/Figure3_FDSS_tradeoff.pdf'); fig.savefig(f'{OD}/Figure3_FDSS_tradeoff.png', dpi=800)
print('figures ok')
