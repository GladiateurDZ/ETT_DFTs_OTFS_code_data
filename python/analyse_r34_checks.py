"""Analysis of the Paper-4 v15 runs (20 Dec 2026): rate-3/4 sweeps (P4v6_r0.75_*), the checks of run_paper4_checks.m (P4v7_*)
and the extra rate-3/4 IBO sweeps. Required Es/N0 or IBO for coded BER 1e-3 (log-linear interpolation), 95 % bootstrap CIs
over frames (1000 resamples, the same resample for all waveforms), paired differences; ACLR aggregate and mask-limited IBO CIs.
Usage (from python/): python3 analyse_r34_checks.py ../results/matlab_r34 ../results/matlab_checks ../results/matlab_rx061
(first folder: the rate-3/4 result files; second: the check runs and SELFTEST files; third: the published rate-1/2 files)"""
import glob, os, sys, numpy as np, scipy.io as sio
R, C, PUB = sys.argv[1] + '/', sys.argv[2] + '/', sys.argv[3]; TGT, NB = 1e-3, 1000
def load(p):
    f = sorted(glob.glob(p)); assert f, p
    return sio.loadmat(f[-1], squeeze_me=True, struct_as_record=False), os.path.basename(f[-1])
def interp_req(x, ber):
    for i in range(1, len(x)):
        if ber[i] < TGT <= ber[i-1]:
            t = (np.log10(TGT) - np.log10(ber[i-1])) / (np.log10(ber[i]) - np.log10(ber[i-1])) if ber[i] > 0 else 1.0
            return x[i-1] + t * (x[i] - x[i-1])
    return np.nan
def stats(o, ibo):
    names = list(np.atleast_1d(o.names)); sl = slice(1, None) if ibo else slice(None)
    x = np.asarray(o.x, float)[sl]; E = np.asarray(o.err_frames)[:, sl, 1, :].astype(float); F = E.shape[2]; Ni = float(o.Ninfo)
    req = np.array([interp_req(x, E[c].sum(1) / (F * Ni)) for c in range(len(names))])
    IDX = np.random.default_rng(1).integers(0, F, (NB, F))
    bt = np.array([[interp_req(x, E[c][:, I].sum(1) / (F * Ni)) for c in range(len(names))] for I in IDX])
    return names, req, bt
def report(tag, o, ibo):
    names, req, bt = stats(o, ibo); ci = np.nanpercentile(bt, [2.5, 97.5], axis=0).T
    print(f'\n== {tag}: ' + ' | '.join(f'{n} {r:.2f} [{c[0]:.2f}, {c[1]:.2f}]' for n, r, c in zip(names, req, ci)))
    j = names.index('DFT-s')
    for i, n in enumerate(names):
        if i != j:
            d = bt[:, i] - bt[:, j]; print(f'   {n} - DFT-s: {req[i]-req[j]:.2f} [{np.nanpercentile(d,2.5):.2f}, {np.nanpercentile(d,97.5):.2f}]')
for tag in ('s1_noPA', 's4_noPA', 's1_p2_ibo3', 's4_p2_ibo3', 's1_p10_ibo3', 's1_p10_ibo1'):
    m, fn = load(R + f'*r34_{tag}_SNR.mat'); report('r=3/4 ' + tag, m['out'], False)
for st, s in ((1, 21), (1, 22), (1, 23), (1, 24), (4, 22), (4, 23), (4, 24)):
    m, fn = load(R + f'*r34_s{st}_p2_snr{s}_IBO.mat'); report(f'r=3/4 IBO step {st} Es/N0 {s}', m['out'], True)
for f in sorted(glob.glob(C + '*SELFTEST.txt')): print('\n' + open(f).read())
for tag, pub, ibo in (('s1_p2_ibo3_phys_SNR', 'P4v4_*_s1_p2_ibo3_SNR.mat', False), ('s1_p2_ibo3_fine_SNR', 'P4v4_*_s1_p2_ibo3_SNR.mat', False),
                      ('s1_p2_snr18_fine_IBO', 'P4v4_*_s1_p2_snr18_IBO.mat', True)):
    m, _ = load(C + f'*{tag}.mat'); m0, fn0 = load(PUB + '/' + pub); report('check ' + tag, m['out'], ibo); report('published ' + fn0, m0['out'], ibo)
for st, pub in ((1, 'P4v4_*step1*_s1_p2_ACLR.mat'), (4, 'P4v4_*step4*_s4_p2_ACLR.mat')):
    m, _ = load(C + f'*s{st}_p2_aclrpf_ACLR.mat'); o = m['out']; o0 = load(PUB + '/' + pub)[0]['out']
    Pin, Padj = np.asarray(o.Pin, float), np.asarray(o.Padj, float); agg = 10 * np.log10(Padj.sum(0) / Pin.sum(0)); ib = np.asarray(o.ibo, float)
    n, n0 = list(o.names), list(o0.names)
    print(f'\n== ACLR step {st}: max |aggregate - published| =', max(np.nanmax(np.abs(agg[n.index(k)] - np.asarray(o0.aclr)[n0.index(k)])) for k in n if k in n0))
    def mask_ibo(a, mask):
        if a[1] <= mask: return ib[1]
        for i in range(2, len(ib)):
            if a[i] <= mask < a[i-1]: return ib[i-1] + (mask - a[i-1]) / (a[i] - a[i-1]) * (ib[i] - ib[i-1])
        return np.nan
    IDX = np.random.default_rng(7).integers(0, Pin.shape[0], (NB, Pin.shape[0]))
    for mask in (-35, -40):
        out = []
        for c, k in enumerate(n):
            bs = [mask_ibo(10 * np.log10(Padj[I, c].sum(0) / Pin[I, c].sum(0)), mask) for I in IDX]
            out.append(f'{k} {mask_ibo(agg[c], mask):.2f} [{np.nanpercentile(bs, 2.5):.2f}, {np.nanpercentile(bs, 97.5):.2f}]')
        print(f'   mask {mask} dB: ' + ' | '.join(out))
