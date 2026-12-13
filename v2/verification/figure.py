"""Two views of the analytic coefficient. Uses the same function as thresholds.py."""
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
import runpy,math
root=Path(__file__).resolve().parents[1]
m=runpy.run_path(str(root/'verification/thresholds.py'))
c=Canvas(str(root/'src/envelope.pdf'),pagesize=(474,206),invariant=1)
c.setTitle('Analytical bounds in the kinetic regime')
c.setAuthor('Zongzheng Zhang')
def ink(v):
    c.setFillColor(HexColor(v))
    c.setStrokeColor(HexColor(v))
navy='#19344B'
gray='#475F71'
lines=[(1,'#A64719',[4,1.8]),(2,'#006F72',[]),(4,'#41478F',[1.3,1.5])]
c.setFont('Helvetica-Bold',10)
ink(navy)
c.drawString(26,193,'Coefficient in the lower bound')
for j,(q,h,dash) in enumerate(lines):
    l=[247,308,417][j]
    ink(h)
    c.setLineWidth(1.6)
    c.setDash(dash)
    c.line(l,196,l+16,196)
    c.setDash()
    c.setFont("Helvetica",9)
    c.drawString(l+20,193,'q = '+str(q)+('   (paired case)' if q==2 else ''))
for j,v in enumerate(m['refs']):
    L=float(v)
    left=26+236*j
    right=left+202
    x=lambda s: left+(right-left)*(s+14)/7
    y=lambda b: 34+116*(b-.5)/1.16
    ink(navy)
    c.setFont('Helvetica-Bold',9.4)
    c.drawString(left,170,['A    L = 1.5765','B    L = 1.5342'][j])
    c.setFont('Helvetica',8.4)
    for val in (.6,.8,1,1.2,1.4,1.6):
        ink('#DFE7EB')
        c.setLineWidth(.45)
        c.line(left,y(val),right,y(val))
        ink(gray)
        c.drawRightString(left-5,y(val)-3,'%.1f'%val)
    for p in range(-14,-6):
        c.drawCentredString(x(p),20,str(p))
        c.line(x(p),34,x(p),31)
    c.line(left,34,right,34)
    c.line(left,34,left,150)
    c.setDash(3,2)
    c.setLineWidth(.9)
    c.line(left,y(L),right,y(L))
    c.setDash()
    for q,h,dash in lines:
        ink(h)
        c.setLineWidth(1.55)
        c.setDash(dash)
        path=c.beginPath()
        for i in range(801):
            l=-14+7*i/800
            b=m["bound"](q,0,10**l,L)
            (path.lineTo if i else path.moveTo)(x(l),y(b))
        c.drawPath(path)
        c.setDash()
    with m["localcontext"]() as ctx:
        ctx.prec=64
        w=float(m["threshold"](2,m['D'](v))[-1])
    ink(lines[1][1])
    c.circle(x(math.log10(w)),y(L),2.65,fill=1,stroke=0)
    c.setFont('Helvetica',8.4)
    c.drawRightString(right,170,'q = 2   cutoff %.3g'%w)
ink(navy)
c.setFont('Helvetica',9.4)
c.drawCentredString(237,3,'Base-10 logarithm of the weighted kinetic excess w')
c.showPage()
c.save()
