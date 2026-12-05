def natural_spline(x, y):
    n = len(x) - 1
    h = [x[i+1]-x[i] for i in range(n)]
    a = [0.0]*(n+1); b=[0.0]*(n+1); c=[0.0]*(n+1); d=[0.0]*(n+1)
    # tridiagonal for second derivatives M
    A=[0.0]*(n+1); B=[1.0]*(n+1); C=[0.0]*(n+1); D=[0.0]*(n+1)
    for i in range(1,n):
        A[i]=h[i-1]; B[i]=2*(h[i-1]+h[i]); C[i]=h[i]
        D[i]=6*((y[i+1]-y[i])/h[i]-(y[i]-y[i-1])/h[i-1])
    # Thomas
    for i in range(1,n+1):
        m=A[i]/B[i-1]; B[i]-=m*C[i-1]; D[i]-=m*D[i-1]
    M=[0.0]*(n+1); M[n]=D[n]/B[n]
    for i in range(n-1,-1,-1): M[i]=(D[i]-C[i]*M[i+1])/B[i]
    M[0]=0.0; M[n]=0.0
    def f(t):
        for i in range(n):
            if x[i] <= t <= x[i+1]: break
        hi=h[i]; A1=(x[i+1]-t)/hi; B1=(t-x[i])/hi
        return A1*y[i]+B1*y[i+1]+((A1**3-A1)*M[i]+(B1**3-B1)*M[i+1])*hi*hi/6
    return f
def ext(f,lo,hi,mode):
    best=None
    N=200000
    for k in range(N+1):
        t=lo+(hi-lo)*k/N; v=f(t)
        if best is None or (v<best[0] if mode=='min' else v>best[0]): best=(v,t)
    return best
y=[0.5,0.4766,0.4688,0.4609,0.4531,0.3516,0.2344,0.1172,0,-0.0469,-0.2187,-0.3281,-0.3984,-0.4297,-0.4375,-0.4453,-0.5]
u=[1000,589.6,484.4,398.2,331.7,121.8,73.34,39.05,8.018,-6.119,-110.0,-251.6,-272.9,-237.0,-222.8,-206.2,0]
z=[v+0.5 for v in y[::-1]]; uu=[v/1000 for v in u[::-1]]
f=natural_spline(z,uu); print('u_min spline: %.4f at z=%.4f'%ext(f,0.05,0.3,'min'))
x=[0.5,0.4688,0.4609,0.4531,0.4453,0.4063,0.3594,0.3047,0,-0.2656,-0.2734,-0.3437,-0.4062,-0.4219,-0.4297,-0.4375,-0.5]
w=[0,-188.6,-240.9,-290.3,-335.1,-434.2,-311.2,-152.2,36.74,169.9,175.8,229.2,244.1,235.0,227.5,217.4,0]
xs=[v+0.5 for v in x[::-1]]; ws=[v/1000 for v in w[::-1]]
g=natural_spline(xs,ws); print('w_min spline: %.4f at x=%.4f'%ext(g,0.7,0.99,'min')); print('w_max spline: %.4f at x=%.4f'%ext(g,0.01,0.3,'max'))
