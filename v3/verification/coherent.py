"""Independent cyclic-lattice CAR test. No determinant matrix-element formula in the energy routine."""
from collections import defaultdict
from itertools import product
from math import pi, sqrt
import numpy as np

L = 101
def interaction(t):
    return 1.0/(1+min(t % L, (-t) % L)**2)

def sign(bits, i):
    return (-1)**bin(bits & ((1 << i)-1)).count("1")

def form(orbitals):
    bits, a = 0, 1
    for i in reversed(orbitals):
        i %= L
        assert not (bits & (1<<i))
        a *= sign(bits,i)
        bits |= 1<<i
    return bits,a

def apply_density(det,h):
    bits,sgn = det
    out = defaultdict(float)
    for p in range(L):
        if bits & (1<<p):
            a = bits ^ (1<<p)
            q = (p+h)%L
            if not a & (1<<q):
                out[a | (1<<q)] += sgn * sign(bits,p) * sign(a,q)
    return out

def matrix(dets,N):
    z = np.zeros((len(dets),len(dets)))
    for h in range(L):
        vecs = [apply_density(v,h) for v in dets]
        for i,u in enumerate(vecs):
            for j,v in enumerate(vecs):
                z[i,j] += .5*interaction(h)*(sum(x*v.get(key,0) for key,x in u.items())-N*(i==j))
    return z

worst=0.
for M in range(1,6):
    pp=[8+4*i for i in range(M)]
    lo=[0]+[q for p in pp for q in (p,-p)]
    excit=list(product(range(M),repeat=2))
    allslots=[lo]
    for i,j in excit:
        changed=lo[:]
        changed[1+2*i]+=1
        changed[2+2*j]-=1
        allslots.append(changed)
    dets=[form(row) for row in allslots]
    assert len(set(x[0] for x in dets))==len(dets)
    assert all(sum(row)==0 for row in allslots)
    A=matrix(dets,len(lo))
    assert np.max(abs(A-A.T))<1.e-12
    expect=np.array([interaction(1)-interaction(pp[i]+pp[j]+1) for i,j in excit])
    worst=max(worst,max(abs(A[0,1:]-expect)))
    assert min(A[0,1:])>0
    E=A[1:,1:]-np.diag(np.diag(A[1:,1:]))
    assert np.count_nonzero(abs(E)>1.e-11)<=2*M**3
    for a,(i,j) in enumerate(excit):
        for b,(p,r) in enumerate(excit):
            if i!=p and j!=r:
                assert abs(E[a,b])<1.e-12
    for s in (.0005,.07,.31):
        v=np.array([sqrt(1-s*s)]+[-s/M]*(M*M))
        assert abs(v@v-1)<1.e-12
        cost=sum(vv**2*(sum(x*x for x in row)-sum(x*x for x in lo)) for vv,row in zip(v,allslots))
        expected=s*s*np.mean([2*(pp[i]+pp[j])+2 for i,j in excit])
        assert abs(cost-expected)<1.e-11
        assert np.allclose(v@A@v-(v*v)@np.diag(A),
          -2*s*sqrt(1-s*s)/M*sum(expect)+s*s/M**2*E.sum())
assert worst<1.e-12
print("Cyclic CAR test M=1..5 with spectator: direct-exchange, signs, norm, current, kinetic and zero cross terms PASS")
print("Maximum direct-exchange residual %.3e" % worst)

# Independent 3D packet and geometry checks for macroscopic bands and small q-dependent k.
for q in [1,2,3,4,5,8,16,100,1000000]:
    k=(6*pi*pi/q)**(1/3)
    d=2.**np.floor(np.log2(min(k/100.,.125)))
    for level in range(8):
        for i,j in product([-1.,-.5,0,.5,1.],repeat=2):
            y=np.floor(np.array([i,j])*k/(8*d))*d
            y=np.clip(y,-np.floor(k/(8*d))*d,np.floor(k/(8*d))*d)
            p=np.r_[d*np.floor(sqrt(k*k-y@y)/d)-3*d,y]
            assert p[0]>=.9*k
            for direction in [-1,1]:
                for corner in product([-.5,.5],repeat=3):
                    v=direction*p+d*np.array(corner)
                    assert d<k-np.linalg.norm(v)<5*d
                    assert d<np.linalg.norm(v+direction*np.array([7*d,0,0]))-k<5*d
        d/=8.
print("Cube corners, 9 spin counts, 8 layers, both signs PASS")
a,w=np.polynomial.legendre.leggauss(28)
a=np.r_[(a-1)/2,(a+1)/2]
w=np.tile(w/2,2)*(1-abs(a))**2
X,Y,Z=np.meshgrid(a,a,a,indexing="ij")
W=np.einsum("i,j,k->ijk",w,w,w)
def D(b):
    return (4*pi/(2*pi)**3)*(W/((X+b)**2+Y**2+Z**2)).sum()
assert abs(W.sum()-8/27.)<1.e-12
c0=4*pi/(27*pi**3)*(1/81.-1/2500.)
assert D(7)-D(50)>c0
print("Unit packet D(7)-D(50) %.12g > c0 %.12g (illustrative quadrature)"%(D(7)-D(50),c0))

from fractions import Fraction as R
upper_pi=R(22,7)
rho=(R(3,2)/upper_pi)**3
pol=2/upper_pi**2*(R(15,34*67)+R(33,67*118))
assert pol>R(21,10000)
assert R(19,5)**3 < 6*R(314,100)**2
assert 4*pol**2*rho*R(3,5)*R(19,5)**2/28 > R(1,1500)**2
Dstar=40/(277*pi*pi)
rho=(3/(2*pi))**3
K2=.6*(3*pi*pi)**(2/3.)
for q in (2,3,4,5,8,16,100):
    lam=(2./q)**(1./3)
    f=2.*(q//2)/q
    assert abs(q*lam**3/2-1)<1.e-12
    coeff=2*Dstar*lam*sqrt(f*rho*K2)/5
    assert coeff>lam*sqrt(f)/250
print("Polarized rational bound > 1/1500 and seven paired-spin scaling checks PASS")
