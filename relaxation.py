"""Export Fig. 2 or its samples to stdout, without installing plotting packages."""
from pathlib import Path
import sys
from math import hypot, exp, log, log10
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spectrum import modes, generator, amplitude
CASES = [None,None,(8,45,3,8,1,2),(8,124,2,7,20,12)]

def panel(case):
    s,d,m,n,a,b=case
    u=4*log(1+1/d)
    x=[0,m*u,(m+n)*u]
    sp=modes(x,generator(x,s,1))
    r=sp[2][0]/sp[1][0]
    amps=[[amplitude(x,v,k/4) for _,v in sp[1:]] for k in (a,b)]
    def value(t):
        return [hypot(l*exp(-t),f*exp(-r*t)) for l,f in amps]
    (l,f),(y,z)=amps
    root=log((f*f-z*z)/(y*y-l*l))/(2*(r-1))
    return [(j/200,*value(j/200)) for j in range(241)], 8*log(2)/(r-1), root, value(root)[0]

def csv():
    print("d,tau,far,near")
    for case in CASES[2:]:
        for t,a,b in panel(case)[0]:
            print("%d,%.3f,%.13g,%.13g"%(case[1],t,a,b))

def svg():
    print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 498" width="1120" height="498" role="img" aria-labelledby="title desc">')
    print('<title id="title">Pearson distance during cooling and heating</title>')
    print('<desc id="desc">The farther preparation overtakes the nearer one. The shaded region is certified for all convex divergences.</desc>')
    print('<rect width="1120" height="498" fill="white"/>')
    print('<g font-family="Arial,Helvetica,sans-serif" fill="#142840">')
    def label(x,y,t,size=15,anchor="start",color="#142840",weight="400"):
        print(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{color}" font-weight="{weight}">{t}</text>')
    far,near="#ae421b","#12638b"
    for i,case in enumerate(CASES[2:]):
        data,t8,t0,d0=panel(case)
        l=86+i*542
        def X(t):
            return l+460*t/1.2
        def Y(y):
            return 84-74*log10(y)
        label(l,34,["A    Cooling","B    Heating"][i],21,weight="700")
        label(l,60,["s = 8     d = 45     θ = 0.25 and 0.50","s = 8     d = 124     θ = 5 and 3"][i],16,color="#43576a")
        print(f'<rect x="{X(t8)}" y="84" width="{X(1.2)-X(t8)}" height="296" fill="#e2f2eb"/>')
        for j in range(5):
            y=84+74*j
            print(f'<path d="M{l} {y}h460" stroke="#cbd8df"/>')
            label(l-10,y+5,["1","0.1","0.01","0.001","0.0001"][j],14,"end")
        for j in range(7):
            x=X(.2*j)
            print(f'<path d="M{x} 380v5" stroke="#647482"/>')
            label(x,404,format(.2*j,".1f"),14,"middle")
        print(f'<path d="M{l} 84v296h460" stroke="#647482" fill="none"/>')
        print(f'<path d="M{X(t8)} 84v296" stroke="#248164" stroke-width="1.5" stroke-dasharray="4 4"/>')
        label(X(t8)+8,110,"τ₈ = %.3f"%t8,15,color="#0c614a",weight="700")
        for k,color,dash in [(2,near,"9 5"),(1,far,"none")]:
            points=" ".join("%.2f,%.2f"%(X(row[0]),Y(row[k])) for row in data)
            print(f'<polyline points="{points}" stroke="{color}" stroke-width="3.2" stroke-linejoin="round" stroke-dasharray="{dash}" fill="none"/>')
        print(f'<circle cx="{X(t0)}" cy="{Y(d0)}" r="5" fill="white" stroke="#172941" stroke-width="2"/>')
        label(X(t0)-11,Y(d0)+26,"%.3f"%t0,15,"end",weight="700")
        label(l+230,430,"Time τ = μ₂ t",16,"middle")
    print('<path d="M111 466h42" stroke="#ae421b" stroke-width="3.2"/>')
    label(165,471,"Farther start",16)
    print('<path d="M322 466h42" stroke="#12638b" stroke-width="3.2" stroke-dasharray="9 5"/>')
    label(373,471,"Nearer start",16)
    print('<rect x="539" y="456" width="28" height="18" fill="#e2f2eb" stroke="#248164"/>')
    label(581,471,"Permanent reversal certified for all convex divergences",16)
    print('</g></svg>')

if __name__=="__main__":
    if sys.argv[1:]==["--csv"]:
        csv()
    else:
        svg()
