"""Rational interval audit. No calls to a numerical eigensolver or to the v1 code.
Python 3.10 or later, standard library. No file writes.
"""
from fractions import Fraction as Q
from itertools import permutations
from decimal import Decimal, localcontext
from math import prod

# s, cutoff, d, level indices, 4 theta_left, 4 theta_right,
# disjoint bracketing intervals for the positive eigenvalues in units u^(s-1).
CASES = [
 (3,1,27,(0,8,9),1,2,((41,42),(46,47))),
 (4,1,17,(0,11,12),1,2,((124,125),(135,136))),
 (8,1,45,(0,3,11),1,2,((1452742,1452743),(18130647,18130648))),
 (8,1,124,(0,2,9),20,12,((3686000,3686001),(27138275,27138276))),
 (4,0,15,(0,1,2,9),1,3,((85,86),(107,108),(1879,1880))),
 (4,0,20,(0,1,2,11),6,12,((179,180),(209,210),(3720,3721)))
]
def require(ok):
    if not ok:
        raise ArithmeticError("inconclusive certificate")
class I:
    def __init__(self,x,y=None):
        if isinstance(x,I):
            self.l,self.r=x.l,x.r
        else:
            self.l,self.r=Q(x),Q(x if y is None else y)
        require(self.l<=self.r)
    def __add__(a,b):
        b=I(b)
        return I(a.l+b.l,a.r+b.r)
    __radd__=__add__
    def __neg__(a):
        return I(-a.r,-a.l)
    def __sub__(a,b):
        return a+(-I(b))
    def __rsub__(a,b):
        return I(b)+(-a)
    def __mul__(a,b):
        b=I(b)
        v=[j*k for j in (a.l,a.r) for k in (b.l,b.r)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b)
        require(b.l*b.r>0)
        return a*I(1/b.r,1/b.l)
    def __pow__(a,n):
        require(n>=0)
        return prod((a for _ in range(n)),start=I(1))
    def sign(a):
        require(a.l*a.r>0)
        return 1 if a.l>0 else -1
    def mid(a):
        return (a.l+a.r)/2

def show(x):
    return "%.12g"%float(I(x).mid())  # for output, never used below for tests

def det(A):
    n=len(A)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(A[i][p[i]] for i in range(n)) for p in permutations(range(n)))

def bisect(f,lo,hi,steps):
    lo,hi=Q(lo),Q(hi)
    sign=I(f(lo)).sign()
    require(sign*I(f(hi)).sign()==-1)
    for _ in range(steps):
        m=(lo+hi)/2
        if I(f(m)).sign()==sign: lo=m
        else: hi=m
    require(I(f(lo)).sign()*I(f(hi)).sign()==-1)
    return I(lo,hi)

def law(z,k):
    a=[z**j for j in k]
    return [t/sum(a) for t in a]

def matrix(case):
    s,c,d,k,*_=case
    q=Q(d,d+1)
    pi=law(q**4,k)
    # K=-L/u^(s-1) from symmetric equilibrium fluxes, not the v1 rate loops.
    K=[]
    for i,a in enumerate(k):
        row=[]
        for j,b in enumerate(k):
            h=abs(a-b)
            if h==0:
                row.append(Q(0))
            else:
                flux=min(pi[i],pi[j])*h**(s-1)*q**(4*c*h)/(1-q**(4*h))
                row.append(-flux/pi[i])
        row[i]=-sum(row)
        K.append(row)
    require(all(sum(row)==0 for row in K) and det(K)==0)
    return q,pi,K

def eigensystem(case):
    q,pi,K=matrix(case)
    n=len(K)
    shifted=lambda x:[[a-x if i==j else a for j,a in enumerate(row)] for i,row in enumerate(K)]
    intervals=case[-1]
    require(len(intervals)==n-1 and intervals[0][0]>0)
    require(all(a[1]<b[0] for a,b in zip(intervals,intervals[1:])))
    # n distinct roots including zero exhaust a degree-n polynomial.
    rates=[bisect(lambda x:det(shifted(x)),lo,hi,125) for lo,hi in intervals]
    M=shifted(rates[0])
    # Column zero of the adjugate. Its first entry is bounded away from zero.
    v=[(-1)**j*det([row[:j]+row[j+1:] for row in M[1:]]) for j in range(n)]
    v=[a/v[0] for a in v]
    for row in M+[pi]:
        z=sum(x*y for x,y in zip(row,v))
        require(z.l<=0<=z.r and z.r-z.l<Q(1,10**20))
    return q,pi,rates,v

def projection(pi,v,z,k):
    g=law(z,k)
    b=sum(w*f for w,f in zip(g,v))/sum(w*f*f for w,f in zip(pi,v))
    return b,[b*f for f in v],[w/p-1 for w,p in zip(g,pi)]

def run(case):
    s,c,d,k,a,b,_=case
    q,pi,rates,v=eigensystem(case)
    poly=lambda z:sum(co*z**j for co,j in zip(v,k))
    root=bisect(poly,*sorted((q**a,q**b)),70)
    require((root.r<q**4 or root.l>q**4) and 0<root.l<root.r<1)
    der=sum(co*j*root**(j-1) for co,j in zip(v[1:],k[1:]))
    der.sign()
    require(root.r-root.l<Q(1,2**70))
    with localcontext() as ctx:
        ctx.prec=35
        log=lambda r:(Decimal(r.numerator)/Decimal(r.denominator)).ln()
        theta=log(root.mid())/(4*log(q))
    print("s=%d c=%d d=%d k=%s"%(s,c,d,k))
    print("  scaled rates",*[show(r) for r in rates])
    print("  v/v_ground",*[show(t) for t in v])
    print("  exact z bracket",root.l,root.r)
    print("  theta (rounded) %.12f; polynomial derivative sign %+d"%(theta,der.sign()))
    p1=projection(pi,v,q**a,k)
    p2=projection(pi,v,q**b,k)
    print("  slow ground coefficients",*[show(t[0]*pi[0]) for t in (p1,p2)])
    require(p1[0].sign()*p2[0].sign()<0)
    if s==8:
        require((rates[1]/rates[0]).l>Q(33,5))
        margins=[]
        for t in (Q(0),Q(1,256)):
            def scaled(p):
                return [(1-t)*y+t*z for y,z in zip(p[1],p[2])]
            F,N=scaled(p1),scaled(p2)
            for y in F:
                margins.extend([(y-N[0]).l,(y-N[2]).l,(N[1]-y).l])
        require(min(margins)>Q(1,2000))
        print("  all remaining times: scaled margin > 1/2000")
    return root

if __name__=='__main__':
    for case in CASES: run(case)
    print("PASS: 6 isolated nonbath roots with nonzero derivative; 2 all-later-time tests")
