"""V-2: 3D lid-driven cavity (laminar). Comparison with Ku, Hirsh, Taylor (1987)."""
import sys, json, numpy as np, time
import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, uniform, WALL
n = int(sys.argv[1]) if len(sys.argv) > 1 else 24
Re = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
g = Grid(uniform(0, 1, n), uniform(0, 1, n), uniform(0, 1, n)); g.set_solid(np.zeros((n, n, n), bool))
bc = {f: WALL for f in ("xm", "xp", "ym", "yp", "zm", "zp")}
s = Solver(g, rho=1.0, nu=1.0 / Re, scheme="quick", turbulence=False, bcs=bc, verbose=True)
s.wall_vel["zp"] = (1.0, 0.0, 0.0)      # lid at z=1, moving in the +x direction
s.init_fields()
t0 = time.time()
s.run(iters=20000, tol=1e-9, alpha_u=0.7, alpha_p=0.3, ramp=30, log_every=500)
i = n // 2
u_line = 0.5 * (s.u[i, i, :] + s.u[i - 1, i - 1, :]) if n % 2 == 0 else s.u[i, i, :]
print("z, u(0.5,0.5,z):")
for z, u in zip(g.zc, u_line): print(f"{z:.3f} {u:+.4f}")
print("u_min", u_line.min(), "at z", g.zc[u_line.argmin()], " time", time.time() - t0)
# v0.10: w on the horizontal centreline (x, 0.5, 0.5) — for even n, the average of two cells (symmetry in y); extrema from a 3-point parabola
w_line = 0.5 * (s.w[:, i, i] + s.w[:, i - 1, i - 1]) if n % 2 == 0 else s.w[:, i, i]
def ext(xx, f, fn):
    k = int(np.clip(fn(f), 1, f.size - 2)); x0, x1, x2 = xx[k - 1:k + 2]; f0, f1, f2 = f[k - 1:k + 2]
    A = np.array([[x0 ** 2, x0, 1], [x1 ** 2, x1, 1], [x2 ** 2, x2, 1]]); a2, a1, a0 = np.linalg.solve(A, [f0, f1, f2])
    xe = -a1 / (2 * a2); return float(a2 * xe ** 2 + a1 * xe + a0), float(xe)
um, zm = ext(g.zc, u_line, np.argmin); wn, xn = ext(g.xc, w_line, np.argmin); wx, xx_ = ext(g.xc, w_line, np.argmax)
summ = dict(n=n, Re=Re, iters=len(s.hist), time_s=time.time() - t0, final_res=float(s.res), u_min=um, z_umin=zm, w_min=wn, x_wmin=xn, w_max=wx, x_wmax=xx_,
            u_min_node=float(u_line.min()), z_umin_node=float(g.zc[u_line.argmin()]))
print("parabola:", json.dumps(summ), flush=True)
od = os.environ.get("CAVITY_OUT", os.path.dirname(os.path.abspath(__file__)))
json.dump(summ, open(os.path.join(od, f"cavity_n{n}_Re{int(Re)}.json"), "w"), indent=1)
np.savez(os.path.join(od, f"cavity_n{n}_Re{int(Re)}.npz"), zc=g.zc, u=u_line, w=w_line, xc=g.xc)
