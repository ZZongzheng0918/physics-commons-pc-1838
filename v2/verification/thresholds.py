"""Rounded table and vector illustration inputs. Python >=3.7, no external packages."""
import csv, math
from decimal import Decimal as D, localcontext
from pathlib import Path

root=Path(__file__).resolve().parents[1]
pi=D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
refs=("1.5765","1.5342")

def bound(q,u,w,L):
    k=(6*math.pi**2/q)**(1/3)
    cd=3*k/(4*math.pi)
    t=max((u/k)**(1/3),math.sqrt(w))
    if t==0:
        return cd
    if t>1e-3:
        return L
    return min(L,cd+(250+255/math.sqrt(k))*t*math.log(4/t)**1.5)

def threshold(q,L):
    k=(6*pi*pi/q)**(D(1)/3)
    cd=3*k/(4*pi)
    cq=250+255/k.sqrt()
    def gap(x):
        a=(4/x).ln()
        return cd+cq*x*a*a.sqrt()-L
    lo,hi=D('1e-25'),D('.001')
    assert gap(lo)<0<gap(hi)
    for i in range(160):
        x=(lo+hi)/2
        if gap(x)<0:
            lo=x
        else:
            hi=x
    t=(lo+hi)/2
    assert gap(lo)<=0<=gap(hi) and abs(gap(t))<D('1e-42')
    assert bound(q,0,float((t*D('.999'))**2),float(L))<float(L)
    assert bound(q,0,float((t*D('1.001'))**2),float(L))==float(L)
    return (q,L,cd,cq,t,k*t**3,t*t)

def texnum(x):
    a,b=('%0.5e'%float(x)).split('e')
    return '$'+a+r'\cdot10^{'+str(int(b))+'}$'

if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=64
        rows=[threshold(q,D(L)) for L in refs for q in (1,2,4)]
    with (root/'records'/'thresholds.csv').open('w',newline='',encoding='ascii') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['q','L','CD','Cq','t_star','u_star','w_star'])
        writer.writerows(rows)
    lines=["\\begin{tabular}{@{}rcccccc@{}}\n\\toprule\n$q$ & $L$ & $C_D$ & $C_q$ & $t_*$ & $k t_*^3$ & $t_*^2$\\\\\n\\midrule"]
    for q,L,cd,cq,t,u,w in rows:
        if q==1 and len(lines)>1:
            lines.append(r'\midrule')
        lines.append(' & '.join([str(q),str(L),format(cd,'.6f'),format(cq,'.3f')]+[texnum(z) for z in (t,u,w)])+r' \\')
        print("q=%d L=%s t=%.10e u=%.10e w=%.10e"%(q,L,t,u,w))
    lines.append("\\bottomrule\n\\end{tabular}")
    (root/'src'/'thresholds.tex').write_bytes(('\n'.join(lines)+'\n').encode('ascii'))
    print('q=2 example %.12f'%bound(2,1e-18,1e-12,1.5342))
