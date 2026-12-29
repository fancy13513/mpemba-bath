"""Small dense reversible generators. Python 3.9+ standard library."""
from math import exp, expm1, sqrt, hypot, fsum, copysign

def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))

def gibbs(x, theta):
    w = [exp(-theta*(t-min(x))) for t in x]
    z = fsum(w)
    return [t/z for t in w]

def generator(x,s,c):
    n = len(x)
    L = [[0.0]*n for _ in x]
    for i in range(n):
        for j in range(i):
            d = x[i]-x[j]
            assert d>0
            L[i][j] = d**(s-1)*exp(-c*d)/(-expm1(-d))
            L[j][i] = exp(-d)*L[i][j]
    for i,row in enumerate(L):
        row[i] = -fsum(row)
    return L

def modes(x,L):
    """Jacobi rotations on diag(sqrt(pi)) L diag(1/sqrt(pi))."""
    n = len(x)
    w = [sqrt(t) for t in gibbs(x,1)]
    a = [[y*w[i]/w[j] for j,y in enumerate(r)] for i,r in enumerate(L)]
    v = [[float(i==j) for j in range(n)] for i in range(n)]
    scale = max(abs(a[i][i]) for i in range(n))
    pairs = [(i,j) for i in range(n) for j in range(i)]
    for _ in range(100*n*n):
        i,j = max(pairs,key=lambda ij:abs(a[ij[0]][ij[1]]))
        if abs(a[i][j]) <= scale*2e-16:
            break
        tau = (a[j][j]-a[i][i])/(2*a[i][j])
        t = copysign(1.,tau)/(abs(tau)+hypot(1,tau))
        co = 1/hypot(1,t)
        si = co*t
        a[i][i] -= t*a[i][j]
        a[j][j] += t*a[i][j]
        a[i][j] = a[j][i] = 0.
        for k in range(n):
            if k!=i and k!=j:
                u,z = a[k][i],a[k][j]
                a[k][i]=a[i][k]=co*u-si*z
                a[k][j]=a[j][k]=si*u+co*z
            u,z = v[k][i],v[k][j]
            v[k][i],v[k][j] = co*u-si*z, si*u+co*z
    else:
        raise ArithmeticError("rotation limit")
    out = []
    for j in range(n):
        sign = copysign(1.,v[0][j])
        out.append((a[j][j],[sign*r[j]/z for r,z in zip(v,w)]))
    return sorted(out,key=lambda pair:-pair[0])

def amplitude(x,v,b):
    return dot(v,gibbs(x,b))

def bisect(f,lo,hi):
    fl,fh=f(lo),f(hi)
    assert fl*fh<0,(lo,hi,fl,fh)
    for _ in range(55):
        mid = (lo+hi)*0.5
        if f(mid)*fl>0:
            lo=mid
        else:
            hi=mid
    return (lo+hi)*0.5
