"""Second-speed check (120 km/h) for the ETT paper, run 10 Dec 2026 with run_paper4_v7speed.m (Paper4_DFTs_OTFS_v5.m
unchanged, speed_kmh = 120). Same statistics as analyse_v4.py (functions copied verbatim): required Es/N0 or IBO for
coded BER 1e-3, 95% bootstrap CIs over frames (same resample for all cases), paired differences. The ACLR does not
depend on the channel, so the mask-limited IBO is taken from the 500 km/h ACLR runs (v4_analysis.json).
Usage: python3 analyse_v120.py <results_dir> <out_dir>   (out_dir must contain v4_analysis.json from analyse_v4.py)"""
import glob, json, sys, os, numpy as np, scipy.io as sio
RD = sys.argv[1]; OD = sys.argv[2]; os.makedirs(OD, exist_ok=True); TGT = 1e-3; NB = 1000
rng = np.random.default_rng(1)
def load(tag, kind):
    f = sorted(glob.glob(f'{RD}/P4v5_*_v120_{tag}_{kind}.mat'))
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

V4 = json.load(open(os.path.join(OD, 'v4_analysis.json')))
res = {}; files = {}; S = {}
for st in (1, 4):
    for tag, kind, xs in ((f's{st}_noPA', 'SNR', slice(None)), (f's{st}_p2_ibo3', 'SNR', slice(None)), (f's{st}_p2_snr18', 'IBO', slice(1, None))):
        o, fn = load(tag, kind); S[tag] = sweep_stats(o, xs); files[tag] = fn
        res[tag] = {k: v for k, v in S[tag].items() if k != 'boot'}
        n = S[tag]['names']; res[tag]['pairs'] = {f'{a}-DFTs': diff_ci(S[tag], n.index(a), n.index('DFT-s')) for a in n if a != 'DFT-s'}
    A = V4[f's{st}_aclr']; I = S[f's{st}_p2_snr18']; op = {}
    for m in (-30, -35, -40):
        op[m] = {}
        for n in I['names']:
            ib_b = I['req'][I['names'].index(n)]; ib_m = A[f'ibo_m{-m}'][A['names'].index(n)]
            op[m][n] = float(max(np.inf if np.isnan(ib_b) else ib_b, np.inf if ib_m is None or np.isnan(ib_m) else ib_m))
    res[f's{st}_operating'] = op
res['files'] = files
json.dump(res, open(f'{OD}/v120_analysis.json', 'w'), indent=1, default=lambda v: None if v is None else float(v))
ref = {'s1_noPA': 's1_noPA', 's1_p2_ibo3': 's1_p2_ibo3', 's1_p2_snr18': 's1_ibo', 's4_noPA': 's4_noPA', 's4_p2_ibo3': 's4_p2_ibo3', 's4_p2_snr18': 's4_ibo'}
with open(f'{OD}/v120_analysis.txt', 'w') as h:
    for k in ref:
        R = res[k]; R5 = V4[ref[k]]
        h.write(f'\n== {k} at 120 km/h ({files[k]}), {R["F"]} frames; required x for coded BER 1e-3 [95% CI]  |  500 km/h value\n')
        for c, n in enumerate(R['names']):
            v5 = R5['req'][R5['names'].index(n)] if n in R5['names'] else float('nan')
            h.write(f'  {n:12s} {R["req"][c]:6.2f} [{R["ci"][c][0]:.2f}, {R["ci"][c][1]:.2f}]  |  {v5:6.2f}')
            if R['pts'][c]: h.write('   bracket: ' + ' | '.join(f'x={p["x"]}: err={p["errors"]}, failed={p["failed_frames"]}' for p in R['pts'][c]))
            h.write('\n')
        h.write('  paired differences (x - DFT-s) at 120 km/h: ' + json.dumps(R['pairs']) + '\n')
    for st in (1, 4): h.write(f'\n== operating IBO at 120 km/h, step {st} (mask -30/-35/-40): {json.dumps(res[f"s{st}_operating"])}\n')
print(open(f'{OD}/v120_analysis.txt').read())
