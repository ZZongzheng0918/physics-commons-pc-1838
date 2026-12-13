"""Independent moment recurrences and the fixed-amplitude example."""
from math import pi,sqrt
from fractions import Fraction as F
D=40/(277*pi*pi)
k=(3*pi*pi)**(1/3)
C=3*k/(4*pi)
rho=(3/(2*pi))**3
K=.6*k*k
s=.001
a=50*rho*s*s/K
w=a/(sqrt(1+a)+1)
gap=2*s*sqrt(1-s*s)*rho*D-(2*s*s-s**4)*C
ratio=2*D*sqrt(rho*K)/5
assert gap>1e-6 and w>2e-7 and ratio>.004
# Independently sum the coefficients including both signs.
for n in range(2,302,2):
    m=3*n
    a=sum((m-abs(j))**2 for j in range(-m,m+1))
    b=sum(j*j*(m-abs(j))**2 for j in range(-m,m+1))
    assert F(3*b,n*n*a)==F(3*(m**4-1),5*n*n*(2*m*m+1))
    assert F(a,2*n*m*m)==1+F(1,2*m*m)
print("packet gradient ratio and L2 moment for 150 even sizes PASS")
print("D_* %.12f, ratio %.12f, w0 %.12g, t_global %.12g"%(D,ratio,w,sqrt(w/2)))
print("paired cube lower expression %.12g, two-cube lower expression %.12g"%(gap,gap/2))
for L in (1.5765,1.5342):
    print("L=%.4f limiting localized coefficient %.10f"%(L,(L+C)/2))
