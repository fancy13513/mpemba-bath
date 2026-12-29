"""Figure 1: cubic spectrum with and without the auxiliary state."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from math import log, fsum
from spectrum import modes, generator, gibbs, amplitude, bisect
def curve(d,n,start,step):
    e=4*log(1+1/d)
    def line(k):
        x=[j*e for j in (0,1,2,n)[:k]]
        _,v=modes(x,generator(x,4,0))[1]
        def value(t):
            if t==1:
                p=gibbs(x,1)
                return -fsum(u*w*y for u,w,y in zip(p,v,x))
            return amplitude(x,v,t)/(t-1)
        return value
    three,four=line(3),line(4)
    data=[(t,three(t),four(t)) for t in (start+j*step for j in range(121))]
    root=bisect(four,data[0][0],data[-1][0])
    return data,root

def run(csv):
    if csv:
        print("d,theta,three,four")
    else:
        print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 474" width="1120" height="474" role="img" aria-label="Reduced slow overlap for the uncut cubic law">')
        print('<rect width="1120" height="474" fill="white"/><g font-family="Arial,Helvetica,sans-serif" fill="#142840">')
    def text(x,y,t,size=16,align="start",color="#142840",w=400):
        print(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" text-anchor="{align}" fill="{color}">{t}</text>')
    if not csv:
        text(80,35,"Reduced slow overlap  b(θ) / (θ − 1)",20,w=700)
        print('<path d="M602 28h42" stroke="#12638b" stroke-width="3" stroke-dasharray="9 5"/><path d="M862 28h42" stroke="#ae421b" stroke-width="3"/>')
        text(658,34,"Three lowest levels")
        text(918,34,"All four levels")
    for i,(d,n,begin,step) in enumerate(((15,9,0,.01),(20,11,1,.025))):
        data,root=curve(d,n,begin,step)
        if csv:
            for t,a,b in data:
                print("%d,%.4f,%.14g,%.14g"%(d,t,a,b))
            continue
        left=85+i*548
        def X(t):
            return left+450*(t-begin)/(120*step)
        def Y(y):
            return 321-4400*y
        text(left,81,("A    Cooling     d = 15","B    Heating     d = 20")[i],19,w=700)
        for j in range(-2,6):
            y=Y(.01*j)
            color="#758492" if j==0 else "#d4dfe5"
            print(f'<path d="M{left} {y}h450" stroke="{color}"/>')
            text(left-12,y+5,"%.2f"%(.01*j),14,"end")
        for j in range(7):
            x=X(begin+20*j*step)
            print(f'<path d="M{x} 409v5" stroke="#667580"/>')
            text(x,435,"%.1f"%(begin+20*j*step),14,"middle")
        print(f'<path d="M{left} 101v308h450" fill="none" stroke="#667580"/>')
        for k,color,dash in [(1,"#12638b","9 5"),(2,"#ae421b","none")]:
            points=" ".join("%.2f,%.2f"%(X(r[0]),Y(r[k])) for r in data)
            print(f'<polyline points="{points}" stroke="{color}" fill="none" stroke-width="3.2" stroke-dasharray="{dash}"/>')
        x=X(root)
        print(f'<circle cx="{x}" cy="321" r="5" stroke="#142840" stroke-width="2" fill="white"/>')
        text(x+11,350,"θ* = %.5f"%root,16,w=700)
        text(left+225,463,"Initial inverse-temperature ratio θ",16,"middle")
    if not csv:
        print("</g></svg>")
if __name__=="__main__":
    run("--csv" in sys.argv)
