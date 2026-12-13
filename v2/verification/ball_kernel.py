"""Floating-point diagnostics for the overlap and surface integrals, a=1 by scaling."""
from math import exp
def simpson(f,a,b,n=40000):
    h=(b-a)/n
    return h/3*(f(a)+f(b)+sum((2 if j%2==0 else 4)*f(a+j*h) for j in range(1,n)))
def p(d):
    return exp(-d)*(d*d+d)/3
assert abs(simpson(p,0,50)-1)<1.e-11
assert abs(simpson(lambda d:2*exp(-d)*(d+1),0,50)-4)<1.e-11
errors=[]
for r in [.05,.3,1,2,5,9,16]:
    weight=lambda d:p(d)*(1-1.5*r/d+.5*(r/d)**3)
    v=simpson(weight,r,50,120000)
    errors.append(abs(v-exp(-r)))
assert max(errors)<1.e-10,errors
print("unit diameter law, mean surface and seven overlap integrals PASS")
print("max absolute quadrature error %.4g"%max(errors))
