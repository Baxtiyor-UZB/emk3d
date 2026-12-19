"""V-3: turbulent channel with wall functions (half-height h=1, symmetry at the top), Dean correlation.
Cf = 0.073 Re_b^(-1/4), Re_b = u_b * 2h / nu."""
import sys, numpy as np, time
import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, uniform, stretch, INLET, OUTLET, WALL, SYMM, CMU, KAPPA
nz = int(sys.argv[1]) if len(sys.argv) > 1 else 16
Re_b = float(sys.argv[2]) if len(sys.argv) > 2 else 1e5
h = 1.0; ub = 1.0; nu = ub * 2 * h / Re_b
L = float(sys.argv[3]) * h if len(sys.argv) > 3 else 400 * h   # long channel for fully developed flow
xf = uniform(0, L, int(L / h)); yf = uniform(0, 1.0, 2); zf = uniform(0, h, nz)
g = Grid(xf, yf, zf); g.set_solid(np.zeros((g.nx, g.ny, g.nz), bool))
bc = {"xm": INLET, "xp": OUTLET, "ym": SYMM, "yp": SYMM, "zm": WALL, "zp": SYMM}
s = Solver(g, rho=1.0, nu=nu, scheme="tvd", turbulence=True, bcs=bc, verbose=True)
z = g.zc
utau0 = ub * np.sqrt(0.5 * 0.073 * Re_b ** -0.25)
u_in = np.minimum(utau0 / KAPPA * np.log(np.maximum(9.793 * utau0 * z / nu, 1.0)), 1.2 * ub)
u_in *= ub / (u_in * g.dz).sum() * h   # bulk = ub
k_in = utau0 ** 2 / np.sqrt(CMU) * np.ones_like(z)
eps_in = utau0 ** 3 / (KAPPA * z)
s.set_inlet("xm", u=np.broadcast_to(u_in[None, :], (g.ny, g.nz)), k=np.broadcast_to(k_in[None, :], (g.ny, g.nz)), eps=np.broadcast_to(eps_in[None, :], (g.ny, g.nz)))
s.init_fields()
t0 = time.time()
s.run(iters=20000, tol=1e-9, alpha_u=0.7, alpha_p=0.3, alpha_k=0.5, ramp=50, log_every=100)
# wall friction near the outflow (x = 0.9 L)
i = int(0.95 * g.nx)
coef, ustar, yplus = s.wall_coeff(np.full(g.k.shape if hasattr(g, 'k') else s.k.shape, 0.5 * g.dz[0]))
tauw = coef[i, 0, 0] * s.u[i, 0, 0]
ubulk = (s.u[i, 0, :] * g.dz).sum() / h
Cf = tauw / (0.5 * ubulk ** 2)
Cf_dean = 0.073 * (ubulk * 2 * h / nu) ** -0.25
print(f"nz={nz} L={L:.0f}h eps_mode={s.eps_mode}  y+={yplus[i,0,0]:.1f}  Cf={Cf:.5f}  Dean={Cf_dean:.5f}  diff={(Cf/Cf_dean-1)*100:+.1f}%  u_b={ubulk:.3f}  {time.time()-t0:.0f}s")
# profile compared with the log law
up = s.u[i, 0, :] / np.sqrt(tauw); zp = z * np.sqrt(tauw) / nu
for a, b_ in zip(zp[:6], up[:6]): print(f"  y+={a:7.1f}  u+={b_:6.2f}  log={1/KAPPA*np.log(9.793*a):6.2f}")
