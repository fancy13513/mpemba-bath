"""Adversarial diagnostics for Sections 3-6. Sampling is not a proof.
Usage: python -I -S -B stress.py
"""
from decimal import Decimal as D, localcontext
from math import exp, expm1, fsum
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spectrum import generator, modes, gibbs, amplitude, bisect

def check(ok):
    if not ok:
        raise ArithmeticError("diagnostic failed")
def cubic_test():
    # Evaluate the initial ratio in the original three rows.
    # No estimate of E from (17) is used to compute the residual.
    with localcontext() as ctx:
        ctx.prec=90
        args=[D(10)**i for i in range(-9,2)]+[D(".25"),D("2.7"),D(12),D(32)]
        n=0
        minbound=D("Infinity")
        for a in args:
            for b in args:
                z=a+b
                F=lambda t:t/(1-(-t).exp())
                R=lambda t:t/(t.exp()-1)
                U=lambda t:R(t)*t*t
                down=lambda t:F(t)*t*t
                lower=a*b*(F(a)-R(b))+b*b*(F(b)-F(a))+a*a*(R(b)-R(a))
                check(lower>0)
                for k in map(D,("1",".9",".3",".000001","-.000001","-.3","-2","-10")):
                    # Differences scaled by the value at the middle level
                    left=1-(-k*a).exp()
                    right=(k*b).exp()-1
                    low=U(a)*left+U(z)*(left+right)
                    mid=-down(a)*left+U(b)*right
                    high=-down(z)*(left+right)-down(b)*right
                    E=(mid-low)/left-(high-mid)/right
                    check(E>lower)
                    minbound=min(minbound,E/lower)
                    n+=1
        print("uncut cubic, 90 digits:",n,"tests; min E/lower %.10g"%float(minbound))

def quotient_test():
    # Direct matrix images of contrasts, with no generation from (9).
    count=0
    with localcontext() as ctx:
        ctx.prec=90
        for p in map(D,(".01",".33",".95","1")):
            for c in (D(0),p/4,p/2):
                for xx in [["0","1e-12",".001","1","1.00000000001","21","45"],
                           ["0",".1",".8","2","2.000001","2.000002","2.000003","3","5"]]:
                    x=list(map(D,xx))
                    w=[(c*t).exp() for t in x]
                    n=len(x)
                    M=[[D(0)]*n for _ in x]
                    for i in range(n):
                        for j in range(i):
                            d=x[i]-x[j]
                            M[i][j]=d**p*(-c*d).exp()/(1-(-d).exp())
                            M[j][i]=M[i][j]*(-d).exp()
                    for j in range(1,n):
                        h=[-1]*j+[sum(w[:j])/w[j]]+[0]*(n-j-1)
                        f=[sum(q*(b-h[i]) for q,b in zip(row,h)) for i,row in enumerate(M)]
                        for i in range(1,n):
                            if i!=j:
                                check(f[i]*sum(w[:i])>sum(a*b for a,b in zip(f[:i],w[:i])))
                                count+=1
    print("direct low-prefix signs on clustered and wide spectra:",count)

def cubic_cutoff():
    # For very small positive c the large-gap endpoint bracket is exponentially
    # ill-conditioned in a floating point eigensolver. Test its signs directly.
    n=0
    for c in (1e-4,.001,.01,.1):
        for k in (.75,.25,-.1,-1):
            for j in (-1,1):
                t=3/c+j
                u=exp(-t)
                invA=k/(-expm1(-k*t)) if -k*t<600 else 0.0
                value=3/t-c-u/(1-u)-2*u*invA
                check(j*value<0)
                n+=1
    print("singular cutoff endpoint signs (P divided by AD):",n)

def four():
    X=bisect(lambda t:3*(-expm1(-t))-t,2.,3.)
    u=X**3/expm1(X)
    w=u*(-3/X**2+exp(X)/expm1(X)**2)
    gamma=6+w/3
    print("X=%.11f gamma=%.11f v4/e^2 limit=%.11f"%(X,gamma,w/(3*u)))
    print("theta epsilon    r            splitting/e^2   v4/e^2       |residual|")
    for theta in (.25,.75,1.25,3.):
        for e in (.04,.02,.01,.005,.0025):
            def get(r):
                x=[0.,e,2*e,X+e*(r+1)]
                sp=modes(x,generator(x,4,0))
                v=sp[1][1]
                norm=(v[0]-2*v[1]+v[2])/6
                v=[t/norm for t in v]
                return amplitude(x,v,theta),(sp[1][0]-sp[2][0])/e**2,v[-1]/e**2,v,x
            r=bisect(lambda r:get(r)[0],-2.,2.)
            res,g,high,v,x=get(r)
            check(abs(res)<1e-9 and g>0)
            check(amplitude(x,v,(theta+1)/2)<0)
            check(amplitude(x,v,theta+(theta-1)*.2)>0)
            print("%4.2f   %.4f % .9f  %.9f  % .9f  %.3g"%(theta,e,r,g,high,abs(res)))
        check(abs(g-gamma)<.001 and abs(high-w/(3*u))<.001 and abs(r)<.09)

if __name__=="__main__":
    quotient_test()
    cubic_test()
    cubic_cutoff()
    four()
    print("PASS: sampled diagnostics")
