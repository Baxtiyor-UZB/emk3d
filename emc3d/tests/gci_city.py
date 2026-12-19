"""City demo grid study: GCI from the dx = 8, 4, 2 (r = 2) results (Celik et al., 2008).
  python gci_city.py tashkent_rh_dx8_th45/fields_th45.npz tashkent_rh_dx4_th45/fields_th45.npz tashkent_rh_dx2_th45/fields_th45.npz
If two files are given (coarse, medium) — relative differences only. Metrics at z = 4 m and z = 12 m (linear in z), plume points c > 1e-6, in the core region (0..L).
"""
import sys, json, numpy as np
from scipy.interpolate import RegularGridInterpolator

files = sys.argv[1:]
L = 600.0
xs = np.arange(5.0, L, 10.0)          # common points (10 m spacing)
probes = [(250, 250), (400, 400), (450, 350), (500, 500), (350, 450), (150, 450), (300, 300)]


def metrics(fn):
    d = np.load(fn)
    xc, yc, zc = d["xc"], d["yc"], d["zc"]; sol = d["solid"]
    out = {}
    def zslice(f, zt):   # linear interpolation between cell centres (z centres differ between grids)
        k = int(np.searchsorted(zc, zt)); k = min(max(k, 1), len(zc) - 1); w = (zt - zc[k - 1]) / (zc[k] - zc[k - 1])
        return (1 - w) * f[:, :, k - 1] + w * f[:, :, k], (sol[:, :, k - 1] if w < 0.5 else sol[:, :, k])
    for zt in (4.0, 12.0):
        u, s = zslice(d["u"], zt); v, _ = zslice(d["v"], zt); c, _ = zslice(d["c"], zt)
        sp = np.where(s, np.nan, np.sqrt(u ** 2 + v ** 2)); c = np.where(s, np.nan, c)
        I = lambda f: RegularGridInterpolator((xc, yc), f, bounds_error=False, fill_value=np.nan, method="linear")
        X, Y = np.meshgrid(xs, xs, indexing="ij"); P = np.c_[X.ravel(), Y.ravel()]
        spi = I(sp)(P); ci = I(c)(P)
        ok = np.isfinite(spi) & np.isfinite(ci)
        out[f"U_mean_z{zt:g}"] = float(np.mean(spi[ok]))
        out[f"c_mean_z{zt:g}"] = float(np.mean(ci[ok]))
        out[f"plume_area_z{zt:g}"] = float((ci[ok] > 1e-5).sum() * 100.0)   # m2, c > 1e-5
        for (px, py) in probes:
            v1 = I(sp)([[px, py]])[0]; w1 = I(c)([[px, py]])[0]
            out[f"U_{px}_{py}_z{zt:g}"] = float(v1)
            out[f"c_{px}_{py}_z{zt:g}"] = float(w1) if np.isfinite(w1) and w1 > 1e-6 else float("nan")
        out[f"_fluid_frac_z{zt:g}"] = float(ok.mean())
    return out


M = [metrics(f) for f in files]
keys = [k for k in M[0] if not k.startswith("_")]
res = {"files": files, "fluid_frac": [{k: m[k] for k in m if k.startswith("_")} for m in M], "metrics": {}}
r = 2.0
print(f"{'metric':24s} " + " ".join(f"{'f' + str(i + 1):>11s}" for i in range(len(M))) + "   p      GCI_fine %")
for k in keys:
    v = [m[k] for m in M]
    row = {"values": v}
    if len(v) == 3 and all(np.isfinite(v)):
        f3, f2, f1 = v   # coarse, medium, fine
        e32, e21 = f3 - f2, f2 - f1
        if e21 != 0 and e32 != 0 and np.sign(e32) == np.sign(e21):
            p = abs(np.log(abs(e32 / e21))) / np.log(r)
            gci = 1.25 * abs((f1 - f2) / f1) / (r ** p - 1) * 100 if f1 != 0 else np.nan
            row.update(p=float(p), gci_fine_pct=float(gci), monotone=True)
        else:
            row.update(p=None, gci_fine_pct=None, monotone=False,
                       rel_diff_fine_pct=float(abs(f1 - f2) / abs(f1) * 100) if f1 else None)
    elif len(v) == 2 and all(np.isfinite(v)):
        row["rel_diff_pct"] = float(abs(v[1] - v[0]) / max(abs(v[1]), 1e-30) * 100)
    res["metrics"][k] = row
    tail = ""
    if row.get("p") is not None: tail = f"{row['p']:6.2f}  {row['gci_fine_pct']:8.2f}"
    elif "rel_diff_fine_pct" in row and row["rel_diff_fine_pct"] is not None: tail = f"  not monotone, |f1-f2|/f1 = {row['rel_diff_fine_pct']:.2f} %"
    elif "rel_diff_pct" in row: tail = f"  diff {row['rel_diff_pct']:.2f} %"
    print(f"{k:24s} " + " ".join(f"{x:11.4g}" for x in v) + "  " + tail)
json.dump(res, open("gci_city.json", "w"), indent=1)
print("fluid_frac (10 m points):", res["fluid_frac"])
