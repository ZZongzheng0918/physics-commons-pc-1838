"""Vector illustration of the *formula*, not simulated systems. Requires reportlab."""
from pathlib import Path
import runpy
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

root=Path(__file__).resolve().parents[1]
profile=runpy.run_path(str(root/'checks/profile.py'))
c=Canvas(str(root/'src/envelope.pdf'),pagesize=(468,185),invariant=1)
c.setTitle("The kinetic-dominated coefficient for three spin counts")
def col(h):
    c.setStrokeColor(HexColor(h))
    c.setFillColor(HexColor(h))
navy='#153650'
gray='#516375'
x=lambda p:42+406*(p+14)/7
y=lambda v:29+129*(v-.5)/1.15
c.setFont("Helvetica",9)
for v in [.6,.8,1,1.2,1.4,1.6]:
    col('#DFE5EC')
    c.setLineWidth(.4)
    c.line(42,y(v),448,y(v))
    col(gray)
    c.drawRightString(35,y(v)-3,'%.1f'%v)
for p in range(-14,-6):
    c.drawCentredString(x(p),16,str(p))
    c.setLineWidth(.6)
    c.line(x(p),29,x(p),26)
col(navy)
c.drawString(42,171,"Coefficient in the lower bound")
c.drawCentredString(246,2,"Base-10 logarithm of the kinetic excess w")
c.line(42,29,448,29)
c.line(42,29,42,158)
c.setLineWidth(1.05)
col('#7A8390')
c.setDash(4,3)
c.line(42,y(1.5765),448,y(1.5765))
c.setDash()
c.setFont("Helvetica",8.5)
c.drawString(48,y(1.5765)-11,"L = 1.5765")
for q,h,dash in [(1,'#96421D',[5,2]),(2,'#006B72',[]),(4,'#324C89',[2,2])]:
    col(h)
    c.setLineWidth(1.65)
    c.setDash(dash)
    path=c.beginPath()
    for i in range(1001):
        l=-14+7*i/1000
        b=profile['bound'](q,0,10**l)
        (path.lineTo if i else path.moveTo)(x(l),y(b))
    c.drawPath(path)
    left={1:266,2:329,4:392}[q]
    c.line(left,174,left+19,174)
    c.setDash()
    c.setFont('Helvetica',9)
    c.drawString(left+23,171,'q = '+str(q))
c.showPage()
c.save()
