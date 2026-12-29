"""Typeset the bundled manuscript for offline reading using native MathML.
This small translator supports the notation in this article only.
"""
from html import escape
from pathlib import Path
import re
from xml.etree import ElementTree as ET

letters=dict(beta="β",theta="θ",Delta="Δ",pi="π",mu="μ",partial="∂",
             chi="χ",delta="δ",ell="ℓ",Phi="Φ",alpha="α",varepsilon="ε",
             Pi="Π",nu="ν",gamma="γ",eta="η",rho="ρ",tau="τ",xi="ξ")
letters["lambda"]="λ"
signs=dict(leq="≤",geq="≥",infty="∞",ne="≠",ldots="…",cdots="⋯",
           Vert="‖",downarrow="↓",square="□",mapsto="↦",sim="∼",
           to="→",pm="±",perp="⊥",longrightarrow="⟶",simeq="≃",cdot="⋅")
signs.update({"{":"{","}":"}"})
def math(src,block=False):
    # Preserve source TeX as a tooltip. Matrices do not nest in this paper.
    env=r"\\begin\{(cases|array|pmatrix|aligned)\}(.*?)\\end\{\1\}"
    parts=[]
    def table(m):
        name,s=m.groups()
        if name=="array":
            s=re.sub(r'^\{[^}]+\}','',s)
        s=s.replace(r"\hline","")
        align={"cases":"left left","aligned":"right left"}.get(name,"center")
        a='<mtable columnalign="'+align+'" columnspacing="'+('0.3em' if name=='aligned' else '0.85em')+'">'
        for line in s.strip().split(r"\\"):
            a+="<mtr>"+"".join("<mtd>"+parse(z)+"</mtd>" for z in line.split("&"))+"</mtr>"
        a+="</mtable>"
        if name=="cases": a="<mo stretchy='true'>{</mo>"+a
        if name=="pmatrix": a="<mo>(</mo>"+a+"<mo>)</mo>"
        n=len(parts)
        parts.append("<mrow>"+a+"</mrow>")
        return "@"+str(n)+"@"
    def parse(s):
        s=re.sub(r'\\(?:left|right)\b','',s)
        s=s.replace(r'\hspace{1em}',r'\quad ')
        s=re.sub(r'\{\\rm ([a-zA-Z]+)\}',r'{\\operatorname{\1}}',s)
        toks=re.findall(r'@[0-9]+@|\\[A-Za-z]+|\\.|[0-9]+(?:\.[0-9]+)?|[^\s]',s)
        idx=0
        def take():
            nonlocal idx
            t=toks[idx]; idx+=1
            return t
        def peek():
            return toks[idx] if idx<len(toks) else ""
        def atom():
            t=take()
            if t=="{":
                a=expr()
                assert take()=="}"
                return a
            if t.startswith("@"):
                return parts[int(t[1:-1])]
            if t.isalpha(): return "<mi>"+t+"</mi>"
            if t[0].isdigit(): return "<mn>"+t+"</mn>"
            if not t.startswith("\\"):
                assert t not in ("^","_","}","'")
                return "<mo>"+escape("−" if t=="-" else t)+"</mo>"
            v=t[1:]
            if v in letters: return "<mi>"+letters[v]+"</mi>"
            if v in signs: return "<mo>"+signs[v]+"</mo>"
            if v in ("min","max","sinh","cosh","coth","log"):
                return "<mi mathvariant='normal'>"+v+"</mi>"
            if v in ("sum","int"):return "<mo>"+("∑" if v=="sum" else "∫")+"</mo>"
            if v in ("quad","qquad",","," "):
                return '<mspace width="'+{"quad":"1em","qquad":"2em",",":"0.17em"," ":"0.28em"}[v]+'"/>'
            if v=="frac":return "<mfrac>"+atom()+atom()+"</mfrac>"
            if v=="sqrt":return "<msqrt>"+atom()+"</msqrt>"
            if v in ("operatorname","mathcal"):
                assert take()=="{"
                name=""
                while peek()!="}":name+=take()
                take()
                if v=="mathcal":
                    assert name=="C"
                    return "<mi>𝒞</mi>"
                return "<mi mathvariant='normal'>"+name+"</mi>"
            raise ValueError((src,t))
        def expr():
            out=""
            while peek() and peek()!="}":
                big=block and peek()==r"\sum"
                base=atom()
                sub=sup=""
                while peek() in ("_","^","'"):
                    op=take()
                    if op=="_":
                        assert not sub
                        sub=atom()
                    elif op=="^":
                        assert not sup
                        sup=atom()
                    else:
                        assert not sup
                        val="′"
                        while peek()=="'":
                            take();val+="′"
                        sup="<mo>"+val+"</mo>"
                if sub or sup:
                    tag="m"+(("under" if big else "sub") if sub else "")+(("over" if big else "sup") if sup else "")
                    base="<"+tag+">"+base+sub+sup+"</"+tag+">"
                out+=base
            return "<mrow>"+out+"</mrow>"
        out=expr()
        assert idx==len(toks),src
        return out
    markup=parse(re.sub(env,table,src,flags=re.S))
    res='<math xmlns="http://www.w3.org/1998/Math/MathML" display="'+("block" if block else "inline")+'" title="'+escape(src)+'">'+markup+'</math>'
    ET.fromstring(res)
    return res

def inline(t):
    def one(s):
        s=escape(s)
        s=re.sub(r"\[([^\]]+)\]\((https?://[^)]+)\)",r'<a href="\2">\1</a>',s)
        s=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',s)
        return s
    return "".join(one(z) if j%2==0 else math(z) for j,z in enumerate(t.split('$')))

def render():
    content=Path("manuscript.md").read_text(encoding="utf-8").strip().split("\n\n")
    css="""
    body{color:#172d40;font:18px/1.62 Georgia,'Times New Roman',serif;background:#f3f6f5;margin:0}
    article{max-width:845px;margin:auto;padding:3.5em 6vw 6em;background:white}
    h1,h2,h3{line-height:1.18;text-wrap:balance;break-after:avoid}
    h1{font-size:2.15em} h2{margin-top:1.85em;border-top:1px solid #becdc9;padding-top:.8em}
    h3{font-size:1.15em;margin-top:1.65em}a{color:#086354}
    header{letter-spacing:.06em;font:600 .76em system-ui,sans-serif;color:#086354}
    math{font-family:'Cambria Math','STIX Two Math',math} math[display=inline]{font-size:1.02em}
    .display{display:flex;align-items:center;gap:.5em;break-inside:avoid;padding:.45em 0}
    .formula{flex:1;text-align:center;overflow:auto;padding:.23em 0}
    .num{font-size:.89em}.ref,.caption{font-size:.9em}svg{display:block;width:100%;height:auto;margin-top:1em;break-inside:avoid;break-after:avoid}
    @page{size:A4;margin:17mm 18mm}
    @media print{body{background:white;font-size:10.6pt}article{padding:0}header{font-size:8pt}
    h1{font-size:21pt}p{orphans:3;widows:3}.formula{overflow:visible}.display{font-size:9.8pt}
    svg{max-height:80mm}a{color:inherit;text-decoration:none}}
    """
    out=['<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+escape(content[0][2:])+'</title><style>'+css+'</style></head><body><article><header>STATISTICAL PHYSICS　 /　 RESEARCH DRAFT　 /　 29 DEC 2026</header>']
    for t in content:
        if t.startswith('#'):
            n=t.index(" ")
            out.append(f"<h{n}>"+inline(t[n+1:])+f"</h{n}>")
        elif t.startswith("$$"):
            assert t.endswith("$$")
            tag=re.search(r'\\tag\{(\d+)\}',t)
            src=re.sub(r'\\tag\{\d+\}',"",t[2:-2]).strip()
            out.append('<div class="display"><div class="formula">'+math(src,True)+'</div>'+('<div class="num">('+tag[1]+')</div>' if tag else "")+'</div>')
        elif t.startswith("!["):
            alt,link=re.fullmatch(r'!\[(.*?)\]\((.+)\)',t).groups()
            assert link in ("four.svg","relaxation.svg")
            out.append(Path(link).read_text(encoding="utf-8").strip())
        else:
            style="ref" if t.startswith("[") else "caption" if t.startswith("**Figure") else ""
            out.append('<p class="'+style+'">'+inline(t)+'</p>')
    out.append('</article></body></html>')
    return "\n".join(out)
if __name__=="__main__":
    print(render())
