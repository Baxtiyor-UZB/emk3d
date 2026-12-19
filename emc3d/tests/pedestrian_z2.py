"""Tashkent: pedestrian-level statistics exactly at z = 2 m (from saved fields, same method for all runs).
  python pedestrian_z2.py <results_dir> [--z 2] [--L 600] [--out pedestrian_z2]
For each tash_dx*_th*/fields_th*.npz: linear interpolation in z (both neighbouring cells must be fluid),
core region 0 < x, y < L, area-weighted mean; c95/c99/c_max over cells (the grid is uniform in the core).
Same definition as demo_city.py (corrected in v0.9); older summary.json files used the nearest cell (z = 1 m at dx = 2).
Output: <out>.json and <out>.md (including the dx = 2 vs dx = 4 comparison).
"""
import sys, os, glob, json, argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("root"); ap.add_argument("--z", type=float, default=2.0); ap.add_argument("--L", type=float, default=600.0)
ap.add_argument("--out", default="pedestrian_z2")
a = ap.parse_args()


def widths(xc):
    f = np.empty(xc.size + 1); f[1:-1] = 0.5 * (xc[1:] + xc[:-1])
    f[0] = xc[0] - (f[1] - xc[0]); f[-1] = xc[-1] + (xc[-1] - f[-2])
    return np.diff(f)


def stats(npz, zp, L):
    d = np.load(npz)
    xc, yc, zc = d["xc"], d["yc"], d["zc"]; fl = ~d["solid"]
    kp = int(np.clip(np.searchsorted(zc, zp), 1, zc.size - 1)); wz = (zp - zc[kp - 1]) / (zc[kp] - zc[kp - 1])
    m = (xc[:, None] > 0) & (xc[:, None] < L) & (yc[None, :] > 0) & (yc[None, :] < L) & fl[:, :, kp - 1] & fl[:, :, kp]
    zi = lambda f: (1 - wz) * f[:, :, kp - 1] + wz * f[:, :, kp]
    aw = (widths(xc)[:, None] * widths(yc)[None, :])[m]
    c = zi(d["c"])[m]; U = np.hypot(zi(d["u"]), zi(d["v"]))[m]
    return dict(z=zp, z_lo=float(zc[kp - 1]), z_hi=float(zc[kp]), n_cells=int(m.sum()),
                c_mean=float((c * aw).sum() / aw.sum()), c_p95=float(np.percentile(c, 95)), c_p99=float(np.percentile(c, 99)),
                c_max=float(c.max()), U_mean=float((U * aw).sum() / aw.sum()))


res = {}
for f in sorted(glob.glob(os.path.join(a.root, "tash_dx*_th*", "fields_th*.npz"))):
    n = os.path.basename(os.path.dirname(f))
    sj = os.path.join(os.path.dirname(f), "summary.json")
    v = list(json.load(open(sj)).values())[0] if os.path.exists(sj) else {}
    res[n] = dict(theta=v.get("theta"), ground=v.get("ground"), turb=v.get("turb"), iters=v.get("iters"),
                  flow_time_s=v.get("flow_time_s"), balance=(v.get("scalar_info") or {}).get("balance"),
                  ped=stats(f, a.z, a.L))
    print(n, json.dumps(res[n]["ped"]))
json.dump(res, open(a.out + ".json", "w"), indent=1)

rows = [f"| run | θ | ground | model | it | flow, s | balance | c̄ | c₉₅ | c₉₉ | c_max | Ū |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
for n, r in res.items():
    p = r["ped"]; th = r["theta"]
    rows.append(f"| {n} | {th:g}° | {r['ground']} | {r['turb']} | {r['iters']} | {r['flow_time_s']:.0f} | {r['balance']:.1e} | "
                f"{p['c_mean']:.2f} | {p['c_p95']:.1f} | {p['c_p99']:.1f} | {p['c_max']:.1f} | {p['U_mean']:.3f} |")
md = [f"# Pedestrian level (z = {a.z:g} m, linear interpolation), 0 < x, y < {a.L:g} m\n", *rows,
      "\nc — µg/m³, Ū — m/s. Emission: q = 417 µg/(m s) per lane (provisional), intersection queue ×3.\n"]
for ref, cmp_ in (("tash_dx4_th45", "tash_dx2_th45"), ("tash_dx4_th45", "tash_dx4_th45_smooth"), ("tash_dx4_th45", "tash_dx4_th45_kl"),
                  ("tash_dx4_th225", "tash_dx4_th225_cont"),
                  ("tash_dx4_th45", "tash_dx4_th45_sct07r"), ("tash_dx4_th45_sct07r", "tash_dx4_th45_sct03")):   # revision: Sc_t 0.3 vs 0.7 (same restart)
    if ref in res and cmp_ in res:
        p0, p1 = res[ref]["ped"], res[cmp_]["ped"]
        md.append(f"\n**{cmp_} vs {ref}:** " + ", ".join(f"{k} {100 * (p1[k] - p0[k]) / p0[k]:+.1f} %"
                                                        for k in ("c_mean", "c_p95", "c_p99", "c_max", "U_mean")))
open(a.out + ".md", "w").write("\n".join(md) + "\n"); print("\n".join(md))
