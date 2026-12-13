"""Sufficient regimes and illustrative input values. Rounding is for display."""
import math

def coeffs(q):
    k=(6*math.pi**2/q)**(1/3)
    return k,3*k/(4*math.pi),250+255/math.sqrt(k)

def bound(q,u,w,L=1.5765):
    k,CD,A=coeffs(q)
    t=max((u/k)**(1/3),math.sqrt(w))
    if t<=0:
        return CD
    return L if t>1e-3 else min(L, CD+A*t*math.log(4/t)**1.5)

def profile(q,L=1.5765):
    k,CD,A=coeffs(q)
    lo,hi=0.,1e-3
    for _ in range(80):
        t=(lo+hi)/2
        if CD+A*t*math.log(4/t)**1.5<L:
            lo=t
        else:
            hi=t
    t=lo
    return (q,CD,t,k*t**3,t*t)

if __name__=="__main__":
    print("q  Dirac  t_star  u_star  w_star")
    for q in [1,2,4]:
        print("%d  %.9g  %.9g  %.9g  %.9g" % profile(q))
    k,CD,A=coeffs(2)
    print("q=2, old sufficient thresholds",k*((1.5765-CD)/18)**24,((1.5765-CD)/18)**18)
    print("q=2, new coefficient at u=1e-18 and w=1e-12",bound(2,1e-18,1e-12))
    assert bound(2,5.69e-13,3.23e-9)<1.5765
    assert bound(2,5.71e-13,0)==bound(2,0,3.25e-9)==1.5765
