"""Scalar checks of the Gaussian decomposition. No sampling in the proof."""
from math import pi,sqrt,exp
from fractions import Fraction as F
def simpson(f,a,b,n=40000):
    h=(b-a)/n
    return h/3*(f(a)+f(b)+sum((2 if j%2==0 else 4)*f(a+j*h) for j in range(1,n)))
# Momentum overlap integral with k=1, scaled by 4*pi^2.
assert F(4,3)*(2-F(3,4)*2+F(1,16)*4)==1
# Dimensionless radius, v = |x-y|/(2r).
assert abs(2/sqrt(pi)*simpson(lambda v:exp(-v*v),0,10)-1)<1e-12
# Integrate the second half of the beta integral by v=1/s.
B=4*simpson(lambda s:(1+s)/(1+s**3),0,1)
assert abs(B-8*pi/(3*sqrt(3)))<1e-12
# Gaussian radial probability has density proportional to v^2 exp(-v^2).
norm=simpson(lambda v:v**2*exp(-v*v),0,10)
mean=simpson(lambda v:v**3*exp(-v*v),0,10)/norm
assert abs(mean-2/sqrt(pi))<1.e-11
assert 3/4*mean*2**(-1.5)<.3
print("Gaussian identity, B_*, reference moment and normalized overlap PASS")
print("B_* = %.12f, variance coefficient = %.12f"%(B,3/4*mean*2**(-1.5)))
