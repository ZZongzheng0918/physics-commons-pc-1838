"""Exact scalar majorants. Run python -I -B checks/constants.py without -O."""
from fractions import Fraction as F
from math import factorial

def sqrt_up(x, digits=10):
    # Integer bisection, rounded upward.
    scale=10**digits
    lo,hi=0,scale
    while hi*hi < x*scale**2:
        hi*=2
    while hi-lo > 1:
        m=(hi+lo)//2
        if m*m >= x*scale**2:
            hi=m
        else:
            lo=m
    return F(hi,scale)

def main():
    if not __debug__:
        raise ValueError("Do not disable assertions")
    s=sqrt_up
    T=F(1,1000)
    d=8*T
    pl,ph=F(314159,100000),F(314160,100000)
    # Bounds for e, pi via the exponential series and Machin's identity.
    eo=sum(F(1,factorial(j)) for j in range(14))
    eu=eo+F(2,factorial(14))
    def atan(x,n):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    assert pl < 16*atan(F(1,5),10)-4*atan(F(1,239),11)
    assert ph > 16*atan(F(1,5),11)-4*atan(F(1,239),10)
    assert 6*ph**2 < 4**3 and eu**8 < 4000 < eo**9
    assert eu**200 < 2**290
    # log(4000) < 8.3 from exp(83)>4000^10
    assert 4000**10 < eo**83
    lower,upper=8,F(83,10)
    # For t<=T, Lambda>=8, t Lambda^a (0<=a<=1.5) is increasing.
    Zmax=1/(1-F(4,3)*d)
    J=F(101,100)
    A=F(136,100)
    assert 1/(1-F(2,3)*d)<J and F(4,3)*Zmax<A
    assert F(13,60)*F(8,9)*Zmax < F(1,5)
    assert (F(3,2)*s(F(3,5))+F(1,4))/(1-d/2) < F(143,100)
    assert F(1,4)/(1-d) < F(26,100)
    assert s(F(80,7))*(2*s(F(3,5))+s(F(1,3)))<F(73,10)
    assert s(120)<11
    assert F(2,5)*F(1,5)*64+76*F(143,100)/(1-d/2)<120
    assert 3*A*120 < 23**2
    assert 6*(3+s(F(3,2)))**2/pl < 40
    assert F(26,100)*(1+40*2*lower) < 36*lower
    assert 12*F(26,100)>2*A and F(26,100)*4>J
    # (m+1)<=log(2/t)/log 2 and 1/log 2 < 1.45.
    assert eu**20 < 2**29
    transfer=s(F(3,2)*286*F(145,100))+s(286*F(145,100))+6*s(F(3,2))/(1-s(F(1,2)))
    assert transfer < 72
    assert F(26,100)*(4*s(3)+T*(1+4*upper))<3
    leakage=J*(4/(1-4*T)+1)+F(3,8)
    assert leakage+F(7,8)*4*s(3)*T*upper<6
    assert leakage/F(lower)+F(7,8)*4*s(3)<7
    assert F(9,32)/pl < F(3,10)**2 # W/V coefficient
    x=72*T*s(upper)
    assert 76*s(F(1,8))+8*s(J)*72+2*72*x<650
    assert 4*s(J)*72<300
    assert 21+98*s(F(1,8))/8+2*s(J)*72*s(F(1,8))<82
    assert 2*72*s(J*F(3,10))<80
    c=2*ph*s(2*ph)
    a=(650*c**2/32+300*c*s(c))/(2*pl**2)
    b=328*c/(2*pl**2)
    g=80*c*s(c)/(2*pl**2)
    assert a<1220 and b<270 and g<255 and c/pl**2<2
    assert F(1220,8)+270*s(F(1,8))+2*s(F(1,8))/8 < 250
    assert 250*T*8*s(8)>F(15765,10000)
    # Additional checks in v2. B_*^2=64 pi^2/27.
    assert (250*T*8)**2*8>64*ph**2/27
    assert F(3,5)*F(4,3)*150==120 and 150+1==151
    assert 40*2*F(26,100)<36
    assert F(3,2)**3-1>1 and F(3,2)**3<4  # radii 3/2 and sqrt(3/2)
    assert F(3,5)*F(7,2)**2==F(735,100)
    assert F(3,4)*F(7,2)/pl<F(84,100)
    assert (250*3*F(1,10000))**2*8**3 > F(158,100)**2
    for m in range(1,501):
        assert 3*sum((m-abs(j))**2 for j in range(1-m,m))==2*m**3+m
        assert 15*sum(j*j*(m-abs(j))**2 for j in range(1-m,m))==m**5-m
    # 3 < k < 3.5 at q=2, rho_* and D_* lower bounds.
    assert 3*pl**2>27 and 3*ph**2<F(7,2)**3
    r=(3/(2*ph))**3
    D=40/(277*ph**2)
    assert F(4,25)*D**2*r*F(3,5)*9>F(1,250)**2
    assert r>F(1,10) and D>F(14,1000)
    assert F(4,25)*F(14,1000)**2*F(1,10)*F(27,5)>F(1,250)**2
    S=F(1,1000)
    assert 1+50*r*S**2/F(735,100)>(1+F(2,10**7))**2
    assert F(1,10**7)>F(3,10000)**2
    assert 1-S**2>F(99,100)**2
    assert 2*S*F(99,100)*F(1,10)*F(14,1000)-2*S**2*F(84,100)>F(1,10**6)
    print("two-sided deficit, analytic fallback and zero-current example PASS")
    print("two packet sums (m=1,...,500) and rational lower coefficient > 1/250 PASS")
    print("rational majorants PASS")
    print("transfer < %.6f    integrated terms < %.6f, %.6f, %.6f" %
          tuple(float(v)+0.000001 for v in (transfer,a,b,g)))

if __name__=="__main__":
    main()
