"""v0.9: --ground rough (z0), --turb kl, --roads/--queue (traffic line sources, µg/(m s) -> µg/m³).
Demo: dissertation geometry (geomet2.csv, 200x200 m, 1 m, heights in m) — several wind directions on one grid.
  python demo_city.py --csv geomet2.csv --dx 2 --theta 0 45 90 135 --uH 4 --sources "100,50,2;120,110,2"
Boundaries: wind_bcs(theta) — each lateral face is inflow/outflow/symmetry depending on the direction.
"""
import sys, os, argparse, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, stretch, wind_bcs, INLET, CMU, KAPPA
ap = argparse.ArgumentParser()
ap.add_argument("--csv", required=True); ap.add_argument("--dx", type=float, default=2.0)
ap.add_argument("--theta", type=float, nargs="+", default=[0.0]); ap.add_argument("--uH", type=float, default=4.0)
ap.add_argument("--zref", type=float, default=30.0, help="height at which uH is specified, m"); ap.add_argument("--alpha", type=float, default=0.25)
ap.add_argument("--inlet", choices=["power", "rh"], default="power", help="rh: Richards–Hoxey equilibrium ABL (log u, k = u*^2/sqrt(Cmu), eps = u*^3/(kappa (z+z0)))")
ap.add_argument("--z0", type=float, default=0.5, help="rh: aerodynamic roughness length, m")
ap.add_argument("--margin", type=float, default=150.0, help="extra distance around the domain edges, m (stretched grid)")
ap.add_argument("--ztop", type=float, default=300.0); ap.add_argument("--zfine", type=float, default=60.0)
ap.add_argument("--sources", default="100,50,2", help="x,y,z in m; separated by ';', each Q=1 kg/s")
ap.add_argument("--iters", type=int, default=1500); ap.add_argument("--tol", type=float, default=1e-4)
ap.add_argument("--out", default="run_city")
ap.add_argument("--alpha_p", type=float, default=0.3, help="pressure relaxation")
ap.add_argument("--init_from", default=None, help="initial fields (fields_th*.npz, on the same grid) — continuation")
ap.add_argument("--alpha_u", type=float, default=0.5, help="momentum relaxation; with the Majumdar correction it does not affect the result; 0.5 damps the period-2 oscillation in narrow gaps")
ap.add_argument("--mut_cap", type=float, default=1e9, help="cap on mu_t/mu; at city scale 1e5 corrupts the turbulence")
# v0.9
ap.add_argument("--ground", choices=["rough", "smooth"], default="rough", help="rough: ground wall function with z0 (consistent with the inflow profile, V-4); smooth: as in v0.8")
ap.add_argument("--z0_inner", type=float, default=0.03, help="ground roughness inside the core where buildings are resolved explicitly, m (asphalt/grass); --z0 in the outer zone")
ap.add_argument("--no_top_shear", action="store_true", help="do not apply the rho u*^2 shear stress at the top boundary (only effective with --inlet rh)")
ap.add_argument("--turb", choices=["ske", "kl"], default="ske", help="ske: standard k-eps; kl: Kato-Launder")
ap.add_argument("--sct", type=float, default=0.7, help="turbulent Schmidt number (revision: sensitivity of the district results, 0.3)")
ap.add_argument("--roads", default=None, help="line sources (traffic): 'x1,y1,x2,y2,q[,w]' separated by ';'; q — emission, µg/(m s); w — road width, m (default 20)")
ap.add_argument("--queue", default=None, help="queue zone: 'xc,yc,L,f' — (xc,yc) intersection centre; emission is multiplied by f on road sections within L m of it")
ap.add_argument("--zsrc", type=float, default=0.5, help="line-source height, m (ground cell)")
# v0.10: basis mode — the scalar is linear in the source: each road (f = 1) and each queue interval on the inbound lanes is solved
# separately with a unit emission (--basis_q); the actual emission is applied afterwards by linear combination (tash_emissions.py)
ap.add_argument("--basis", default=None, help="queue interval boundaries, m: e.g. '0,150,200,250' (centre taken from --queue xc,yc); "
                "the queue occupies only the inbound half-width (right-hand traffic)")
ap.add_argument("--basis_q", type=float, default=1000.0, help="basis unit emission, µg/(m s)")
ap.add_argument("--combo", default=None, help="direct scenarios (superposition is not exact because of the TVD limiter): "
                "'name:R0=2.8,R1=2.8,Q0_150=5.2;name2:...' — S = Σ w·S_basis in a single solve; result c_<name>")
ap.add_argument("--no_basis_solve", action="store_true", help="solve only the --combo scenarios")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
h = np.loadtxt(a.csv, delimiter=","); Ny0, Nx0 = h.shape   # CSV: rows y, columns x (1 m)
Lx, Ly = Nx0 * 1.0, Ny0 * 1.0
n = int(round(a.dx))   # coarsening: block maximum (so that no building is lost)
hc = h[: (Ny0 // n) * n, : (Nx0 // n) * n].reshape(Ny0 // n, n, Nx0 // n, n).max(axis=(1, 3)).T   # (nx, ny)
core_x = np.arange(0, hc.shape[0] * a.dx + 1e-9, a.dx); core_y = np.arange(0, hc.shape[1] * a.dx + 1e-9, a.dx)
xf = np.concatenate([stretch(0, -a.margin, a.dx, 1.12, exact=True)[::-1][:-1], core_x, stretch(core_x[-1], core_x[-1] + a.margin, a.dx, 1.12, exact=True)[1:]])
yf = np.concatenate([stretch(0, -a.margin, a.dx, 1.12, exact=True)[::-1][:-1], core_y, stretch(core_y[-1], core_y[-1] + a.margin, a.dx, 1.12, exact=True)[1:]])
zf = np.concatenate([np.arange(0, a.zfine + 1e-9, a.dx), stretch(a.zfine, a.ztop, a.dx, 1.12, exact=True)[1:]])
g = Grid(xf, yf, zf)
solid = np.zeros((g.nx, g.ny, g.nz), bool)
ix0 = np.searchsorted(g.xf, 0.0); iy0 = np.searchsorted(g.yf, 0.0)
for i in range(hc.shape[0]):
    for j in range(hc.shape[1]):
        if hc[i, j] > 0:
            kz = np.searchsorted(g.zf, hc[i, j]) - 1
            solid[ix0 + i, iy0 + j, : max(kz, 1)] = True
g.set_solid(solid)
print(f"Grid {g.nx}x{g.ny}x{g.nz} = {g.N} cells; buildings {solid.sum()} cells ({solid.any(axis=2).mean()*100:.1f} % of area)", flush=True)
srcs = [tuple(float(v) for v in s.split(",")) for s in a.sources.split(";")]
summary = {}
for th in a.theta:
    bc = wind_bcs(th); s = Solver(g, scheme="tvd", turbulence=True, bcs=bc, verbose=True); s.mut_cap = a.mut_cap; s.sct = a.sct
    s.turb_model = a.turb
    us_rh = KAPPA * a.uH / np.log((a.zref + a.z0) / a.z0)
    if a.ground == "rough":   # v0.9: z0 in the outer (stretched) zone — consistent with the inflow profile; z0_inner inside the core
        z0map = np.full((g.nx, g.ny, 1), a.z0)
        core = (g.xc[:, None] > 0) & (g.xc[:, None] < Lx) & (g.yc[None, :] > 0) & (g.yc[None, :] < Ly)
        z0map[core, 0] = a.z0_inner
        s.ground_z0 = z0map
    if a.inlet == "rh" and not a.no_top_shear:
        s.top_tau = (s.rho * us_rh ** 2 * np.cos(np.radians(th)), s.rho * us_rh ** 2 * np.sin(np.radians(th)))
    cx, cy = np.cos(np.radians(th)), np.sin(np.radians(th)); z0 = 0.5 * g.dz[0]
    def prof(zc):
        if a.inlet == "rh":
            us = KAPPA * a.uH / np.log((a.zref + a.z0) / a.z0)
            U = us / KAPPA * np.log((zc + a.z0) / a.z0); k = us ** 2 / np.sqrt(CMU) * np.ones_like(zc)
            return U, k, us ** 3 / (KAPPA * (zc + a.z0))
        U = a.uH * np.clip(zc / a.zref, 1e-3, None) ** a.alpha; k = 1.5 * (0.1 * U) ** 2
        return U, k, CMU ** 0.75 * k ** 1.5 / (KAPPA * np.maximum(zc, z0))
    for f in ("xm", "xp", "ym", "yp"):
        if bc[f] == INLET:
            n1 = g.ny if f in ("xm", "xp") else g.nx
            U, k, e = prof(g.zc[None, :] * np.ones((n1, 1))); s.set_inlet(f, u=U * cx, v=U * cy, w=0.0, k=k, eps=e)
    s.init_fields()
    if a.init_from:   # continue from saved fields (the converged solution does not depend on the initial guess)
        F0 = np.load(a.init_from)
        assert F0["u"].shape == s.u.shape, "init_from grid does not match"
        for nm in ("u", "v", "w", "p", "k", "eps"): setattr(s, nm, F0[nm].astype(float).copy())
        s.update_mut(); s.face_fluxes_from_cells()
        print(f"Initial fields: {a.init_from}", flush=True)
    t0 = time.time()
    s.run(iters=a.iters, tol=a.tol, alpha_u=a.alpha_u, alpha_p=a.alpha_p, ramp=100, log_every=50); tflow = time.time() - t0
    S = np.zeros_like(s.u)
    for (sx, sy, sz) in srcs:
        i = np.argmin(np.abs(g.xc - sx)); j = np.argmin(np.abs(g.yc - sy)); k = np.argmin(np.abs(g.zc - sz))
        if g.solid[i, j, k]:   # if inside a solid — use the nearest fluid cell
            fl = np.argwhere(g.fluid); d2 = ((g.xc[fl[:, 0]] - sx) ** 2 + (g.yc[fl[:, 1]] - sy) ** 2 + (g.zc[fl[:, 2]] - sz) ** 2); i, j, k = fl[np.argmin(d2)]
        S[i, j, k] += 1.0
    road_info = None
    if a.roads:   # v0.9: traffic line sources; S = rho * q * ds  →  c in µg/m³
        S[:] = 0.0; tot = 0.0; lost = 0.0; kz_s = int(np.argmin(np.abs(g.zc - a.zsrc)))
        qz = [float(v) for v in a.queue.split(",")] if a.queue else None
        for seg in a.roads.split(";"):
            v = [float(t) for t in seg.split(",")]; x1, y1, x2, y2, q = v[:5]; wr = v[5] if len(v) > 5 else 20.0
            Ls = np.hypot(x2 - x1, y2 - y1); ns = max(2, int(np.ceil(Ls / (0.25 * a.dx)))); nw = max(1, int(np.ceil(wr / (0.5 * a.dx))))
            tx, ty = (x2 - x1) / Ls, (y2 - y1) / Ls
            for ii in range(ns):
                sm = (ii + 0.5) / ns * Ls; px, py = x1 + sm * tx, y1 + sm * ty
                f = qz[3] if (qz and np.hypot(px - qz[0], py - qz[1]) < qz[2]) else 1.0
                for jj in range(nw):
                    o = ((jj + 0.5) / nw - 0.5) * wr; qx, qy = px - o * ty, py + o * tx
                    if not (0 <= qx <= Lx and 0 <= qy <= Ly): continue
                    i = int(np.searchsorted(g.xf, qx) - 1); j = int(np.searchsorted(g.yf, qy) - 1); dQ = q * f * Ls / ns / nw
                    if g.solid[i, j, kz_s]: lost += dQ; continue
                    S[i, j, kz_s] += s.rho * dQ; tot += dQ
        road_info = dict(total_emission_ug_s=tot, lost_in_buildings_ug_s=lost, source_cells=int((S > 0).sum()))
        print("Line sources:", road_info, flush=True)
    c = s.solve_scalar(S, iters=3000, tol=1e-8)
    bal = s.scalar_balance(S)
    basis = {}
    if a.basis and a.roads:   # v0.10: basis fields (on the same flow)
        cq = [float(v) for v in a.queue.split(",")][:2] if a.queue else [0.5 * Lx, 0.5 * Ly]
        edges = [float(v) for v in a.basis.split(",")]
        def comp(sel_road=None, band=None):
            Sb = np.zeros_like(s.u); tot = 0.0; lost = 0.0; kz_s = int(np.argmin(np.abs(g.zc - a.zsrc)))
            for ri, seg in enumerate(a.roads.split(";")):
                if sel_road is not None and ri != sel_road: continue
                v = [float(t) for t in seg.split(",")]; x1, y1, x2, y2 = v[:4]; wr = v[5] if len(v) > 5 else 20.0
                Ls = np.hypot(x2 - x1, y2 - y1); ns = max(2, int(np.ceil(Ls / (0.25 * a.dx)))); nw = max(2, 2 * int(np.ceil(wr / a.dx)))
                tx, ty = (x2 - x1) / Ls, (y2 - y1) / Ls
                for ii in range(ns):
                    sm = (ii + 0.5) / ns * Ls; px, py = x1 + sm * tx, y1 + sm * ty
                    if band is not None:
                        d = np.hypot(px - cq[0], py - cq[1])
                        if not (band[0] <= d < band[1]): continue
                        s_in = 1.0 if ((cq[0] - px) * tx + (cq[1] - py) * ty) > 0 else -1.0   # direction of travel towards the centre (sign along t)
                    offs = [((jj + 0.5) / nw - 0.5) * wr for jj in range(nw)]
                    if band is not None: offs = [o for o in offs if o * s_in < 0]        # inbound side (right-hand traffic)
                    for o in offs:
                        qx, qy = px - o * ty, py + o * tx
                        if not (0 <= qx <= Lx and 0 <= qy <= Ly): continue
                        i = int(np.searchsorted(g.xf, qx) - 1); j = int(np.searchsorted(g.yf, qy) - 1); dQ = a.basis_q * Ls / ns / len(offs)
                        if g.solid[i, j, kz_s]: lost += dQ; continue
                        Sb[i, j, kz_s] += s.rho * dQ; tot += dQ
            return Sb, dict(total_ug_s=tot, lost_ug_s=lost, cells=int((Sb > 0).sum()))
        specs = [(f"R{ri}", ri, None) for ri in range(len(a.roads.split(";")))] + \
                [(f"Q{int(edges[m])}_{int(edges[m + 1])}", None, (edges[m], edges[m + 1])) for m in range(len(edges) - 1)]
        Sd = {}
        for nm, ri, band in specs:
            Sb, inf = comp(ri, band); Sd[nm] = (Sb, inf)
            if a.no_basis_solve: continue
            cb = s.solve_scalar(Sb, iters=3000, tol=1e-8); inf["balance"] = float(s.scalar_balance(Sb)); inf["scalar_info"] = dict(s.scalar_info)
            inf["neg_cells"] = int((cb < 0).sum()); basis[nm] = (cb, inf)
            print(f"basis {nm}: {json.dumps(inf)}", flush=True)
        for cs in (a.combo.split(";") if a.combo else []):   # direct scenario: weighted sum of the unit basis sources
            nm, ws = cs.split(":"); W = {k: float(v) for k, v in (x.split("=") for x in ws.split(","))}
            Sc = sum(w * Sd[k][0] for k, w in W.items())
            cb = s.solve_scalar(Sc, iters=3000, tol=1e-8)
            inf = dict(weights=W, total_ug_s=float(sum(w * Sd[k][1]["total_ug_s"] for k, w in W.items())), balance=float(s.scalar_balance(Sc)),
                       scalar_info=dict(s.scalar_info), neg_cells=int((cb < 0).sum()))
            basis[nm] = (cb, inf); print(f"scenario {nm}: {json.dumps(inf)}", flush=True)
    tag = f"th{int(th)}"
    np.savez_compressed(os.path.join(a.out, f"fields_{tag}.npz"), xc=g.xc, yc=g.yc, zc=g.zc, u=s.u, v=s.v, w=s.w, p=s.p, k=s.k, eps=s.eps, c=c, solid=g.solid,
                        **{f"c_{nm}": cb for nm, (cb, _) in basis.items()})
    # pedestrian-level (z ~ 1.5–2 m) metrics — inside the core, fluid cells
    # v0.9: linear interpolation to exactly z_ped = 2 m (previously the nearest cell — z=1 m at dx=2, z=2 m at dx=4: the grids could not be compared)
    zp_ = 2.0; kp = int(np.clip(np.searchsorted(g.zc, zp_), 1, g.nz - 1)); wz = (zp_ - g.zc[kp - 1]) / (g.zc[kp] - g.zc[kp - 1])
    corem = (g.xc[:, None] > 0) & (g.xc[:, None] < Lx) & (g.yc[None, :] > 0) & (g.yc[None, :] < Ly) & g.fluid[:, :, kp - 1] & g.fluid[:, :, kp]
    zi = lambda f: (1 - wz) * f[:, :, kp - 1] + wz * f[:, :, kp]
    cped = zi(c)[corem]; aw = (g.dx[:, None] * g.dy[None, :])[corem]
    ped = dict(z=zp_, c_mean=float((cped * aw).sum() / aw.sum()), c_p95=float(np.percentile(cped, 95)), c_p99=float(np.percentile(cped, 99)), c_max=float(cped.max()),
               U_mean=float((np.hypot(zi(s.u), zi(s.v))[corem] * aw).sum() / aw.sum()))
    summary[tag] = dict(theta=th, bc=bc, iters=len(s.hist), flow_time_s=tflow, final_res=float(s.res), scalar_balance=float(bal), scalar_info=s.scalar_info,
                        roads=road_info, pedestrian=ped, ground=a.ground, turb=a.turb,
                        basis={nm: inf for nm, (_, inf) in basis.items()}, basis_q=a.basis_q if basis else None,
                        c_ground_max=float(c[:, :, 0].max()), neg_cells=int((c < 0).sum()), umax=float(np.sqrt(s.u ** 2 + s.v ** 2 + s.w ** 2).max()))
    print(json.dumps(summary[tag], indent=1), flush=True)
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(12, 5.5), dpi=130)
        X, Y = np.meshgrid(g.xc, g.yc, indexing="ij"); kz = np.argmin(np.abs(g.zc - 2.0))
        sp = np.sqrt(s.u[:, :, kz] ** 2 + s.v[:, :, kz] ** 2); sp[g.solid[:, :, kz]] = np.nan
        im = ax[0].pcolormesh(X, Y, sp, shading="auto", cmap="viridis"); fig.colorbar(im, ax=ax[0], label="|u| z=2 m, m/s")
        sk = max(1, g.nx // 30); ax[0].quiver(X[::sk, ::sk], Y[::sk, ::sk], s.u[::sk, ::sk, kz], s.v[::sk, ::sk, kz], color="w", scale=80)
        cc = c[:, :, kz].copy(); cc[g.solid[:, :, kz]] = np.nan
        if a.roads:
            im = ax[1].pcolormesh(X, Y, cc, shading="auto", cmap="magma", vmin=0, vmax=np.nanpercentile(cc, 99.5)); fig.colorbar(im, ax=ax[1], label=f"c, µg/m³, z={g.zc[kz]:.1f} m")
        else:
            im = ax[1].pcolormesh(X, Y, np.log10(np.maximum(cc, 1e-6)), shading="auto", cmap="magma"); fig.colorbar(im, ax=ax[1], label="log10 c, z=2 m")
        for axx in ax: axx.set_aspect("equal"); axx.set_xlim(0, Lx); axx.set_ylim(0, Ly)
        ax[0].set_title(f"theta = {th:g} deg; bc: " + ", ".join(f"{k}:{v[:3]}" for k, v in bc.items() if k[0] != "z")); ax[1].set_title("concentration")
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f"fig_city_{tag}.png")); plt.close(fig)
    except Exception as e:
        print("figure:", e)
json.dump(summary, open(os.path.join(a.out, "summary.json"), "w"), indent=1)
print("Done:", a.out)
