"""V-1: 3D laminar MMS (manufactured solution), Dirichlet velocity on all boundaries.
u = sin(pi x) cos(pi y) cos(pi z),  v = cos(pi x) sin(pi y) cos(pi z),  w = -2 cos(pi x) cos(pi y) sin(pi z)
p = cos(pi x) cos(pi y) cos(pi z).   Source terms from sympy."""
import sys, numpy as np, time
import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from emc3d.core import Grid, Solver, uniform, INLET
import sympy as sp_
n = int(sys.argv[1]) if len(sys.argv) > 1 else 16
scheme = sys.argv[2] if len(sys.argv) > 2 else "quick"
Re = float(sys.argv[3]) if len(sys.argv) > 3 else 100.0
rho = 1.0; nu = 1.0 / Re; mu = rho * nu
X, Y, Z = sp_.symbols('x y z')
pi = sp_.pi
U = sp_.sin(pi*X)*sp_.cos(pi*Y)*sp_.cos(pi*Z); V = sp_.cos(pi*X)*sp_.sin(pi*Y)*sp_.cos(pi*Z); W = -2*sp_.cos(pi*X)*sp_.cos(pi*Y)*sp_.sin(pi*Z)
P = sp_.cos(pi*X)*sp_.cos(pi*Y)*sp_.cos(pi*Z)
assert sp_.simplify(sp_.diff(U,X)+sp_.diff(V,Y)+sp_.diff(W,Z)) == 0
def src(F, dP):
    conv = rho*(U*sp_.diff(F,X)+V*sp_.diff(F,Y)+W*sp_.diff(F,Z))
    lap = sp_.diff(F,X,2)+sp_.diff(F,Y,2)+sp_.diff(F,Z,2)
    return sp_.lambdify((X,Y,Z), conv + dP - mu*lap, 'numpy')
fu, fv, fw = src(U, sp_.diff(P,X)), src(V, sp_.diff(P,Y)), src(W, sp_.diff(P,Z))
Ue, Ve, We, Pe = [sp_.lambdify((X,Y,Z), F, 'numpy') for F in (U,V,W,P)]
g = Grid(uniform(0,1,n), uniform(0,1,n), uniform(0,1,n)); g.set_solid(np.zeros((n,n,n),bool))
XC, YC, ZC = np.meshgrid(g.xc, g.yc, g.zc, indexing='ij')
bc = {f: INLET for f in ("xm","xp","ym","yp","zm","zp")}
s = Solver(g, rho=rho, nu=nu, scheme=scheme, turbulence=False, bcs=bc, verbose=False)
# boundary values (at face centres)
def face_vals(face):
    if face in ("xm","xp"):
        x0 = 0.0 if face=="xm" else 1.0; yy, zz = np.meshgrid(g.yc, g.zc, indexing='ij'); xx = np.full_like(yy, x0)
    elif face in ("ym","yp"):
        y0 = 0.0 if face=="ym" else 1.0; xx, zz = np.meshgrid(g.xc, g.zc, indexing='ij'); yy = np.full_like(xx, y0)
    else:
        z0 = 0.0 if face=="zm" else 1.0; xx, yy = np.meshgrid(g.xc, g.yc, indexing='ij'); zz = np.full_like(xx, z0)
    return dict(u=Ue(xx,yy,zz), v=Ve(xx,yy,zz), w=We(xx,yy,zz))
for f in bc: s.set_inlet(f, **face_vals(f))
s.mom_src = dict(u=fu(XC,YC,ZC), v=fv(XC,YC,ZC), w=fw(XC,YC,ZC))
s.u[:] = 0; s.v[:] = 0; s.w[:] = 0; s.update_mut(); s.face_fluxes_from_cells()
t0 = time.time()
s.run(iters=20000, tol=1e-9, alpha_u=0.7, alpha_p=0.3, ramp=30, log_every=10**9)
def l2(a, b): return np.sqrt(np.mean((a-b)**2))
eu, ev, ew = l2(s.u, Ue(XC,YC,ZC)), l2(s.v, Ve(XC,YC,ZC)), l2(s.w, We(XC,YC,ZC))
pe = Pe(XC,YC,ZC); ep = l2(s.p - s.p.mean(), pe - pe.mean())
print(f"MMS n={n} scheme={scheme} Re={Re}: L2 err u={eu:.3e} v={ev:.3e} w={ew:.3e} p={ep:.3e}  it={len(s.hist)}  {time.time()-t0:.0f}s")
