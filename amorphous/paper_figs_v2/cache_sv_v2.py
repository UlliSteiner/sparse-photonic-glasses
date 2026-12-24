"""S_V(k) of the revised cast (simulation size, mean d 210 nm), and per-structure summaries in the film's own n_eff.
ideal30: phi 0.30 frozen liquid, seeds 1-4 (mean); lock45: phi 0.45 partner lock (+40 mV, 30 nm partners), seeds 1-4,
PS only (mean); mrj; stealthy30: chi 0.40 stealthy packing optimised from the phi 0.30 champion (seed 4).
Also: liquid phi 0.45 (seeds 1-4), dried lock (cap 0 / 20 kT), UV lock dried. Writes sv_cache_v2.npz, sv_summary_v2.json."""
_ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[2])  # repository root
import sys, json, numpy as np
sys.path.insert(0, _ROOT + '/tools'); from structure_summary import sv, summary
A = _ROOT + '/amorphous/'
F = A + 'phi_scan/feasibility/'; P = A + 'phi045/'
SUM = json.load(open(A + 'phi_scan/summary.json')); MRJ = json.load(open(P + 'mrj_scale.json'))
items = dict(
    ideal30=[A + 'phi_scan/yk_phi0.30_repel.gsd'] + [A + f'phi_scan/seeds/yk_phi0.30_s{s}_repel.gsd' for s in (2, 3, 4)],
    liquid45=[A + 'phi_scan/yk_phi0.45_repel.gsd'] + [P + f'liquids/yk045_s{s}_repel.gsd' for s in (2, 3, 4)],
    lock45=[F + 'lock045_rp30_n3_q40/B/final_frame.gsd'] + [F + f'lock045s{s}_rp30_n3_q40/B/final_frame.gsd' for s in (2, 3, 4)],
    dry45_cap0=[P + 'dry_s1_cap0/dry.gsd'], dry45_cap20=[P + 'dry_s1/dry.gsd'], uv45_dry=[P + 'uv045_b175/dry.gsd'],
    mrj=[_ROOT + '/mrj/mrj_4x4x3.gsd'], stealthy30=[F + 'stealthy_from_s4_chi0.40.gsd'],
    ideal30_s4=[A + 'phi_scan/seeds/yk_phi0.30_s4_repel.gsd'])
neff = dict(ideal30=SUM['0.30']['n_eff'], ideal30_s4=SUM['0.30']['n_eff'], stealthy30=SUM['0.30']['n_eff'], mrj=MRJ['n_eff'])
out, summ = {}, {}
for k, fs in items.items():
    Ss = []
    for f in fs:
        kd, S, phi, dm = sv(f); Ss.append(S)
    S = np.mean(Ss, 0); ne = neff.get(k, SUM['0.45']['n_eff'])
    s = summary(kd, S, phi, dm, (700,), ne); lo = (kd > 0.5) & (kd < 4)
    out[k + '_kd'] = kd; out[k + '_S'] = S; out[k + '_Sall'] = np.array(Ss)
    pk = [summary(kd, x, phi, dm, (700,), ne)['peak'] for x in Ss]
    summ[k] = dict(n=len(fs), phi=float(phi), peak=float(s['peak']), peak_sd=float(np.std(pk)), kd_peak=float(s['kpk']), fwhm=float(s['width']),
                   S_red700=float(s['q'][700]), low_k=float(S[lo].mean()), n_eff=float(ne))
    print(f'{k:12s} n {len(fs)} phi {phi:.3f} peak {s["peak"]:.2f}±{np.std(pk):.2f} at {s["kpk"]:.2f} FWHM {s["width"]:.2f} low-k {S[lo].mean():.4f}', flush=True)
np.savez('sv_cache_v2.npz', **out); json.dump(summ, open('sv_summary_v2.json', 'w'), indent=1)
