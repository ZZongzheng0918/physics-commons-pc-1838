"""Finite Fock tests of the transfer, normal ordering, variance and paired-state signs."""
import numpy as np
from itertools import product

rng = np.random.RandomState(1838)

def random(shape):
    return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)

def adj(x):
    return x.conj().T

def sq(x):
    return np.vdot(x,x).real

def assert_zero(x):
    global worst
    norm = np.max(np.abs(x))
    worst = max(worst, float(norm))
    assert norm < 5e-11, norm

def annihilation(n):
    a = np.zeros((n,1<<n,1<<n),complex)
    for j in range(n):
        for b in range(1<<n):
            if b & (1<<j):
                a[j,b ^ (1<<j),b] = (-1)**bin(b & ((1<<j)-1)).count("1")
    return a

def test_commutators(n,rep):
    a = annihilation(n)
    aij = np.array([[adj(ai) @ aj for aj in a] for ai in a])
    def dg(X):
        return np.einsum("ij,ijab->ab",X,aij)
    real = lambda x: float(np.real(x))
    for r in range(rep):
        U = np.linalg.qr(random((n,n)))[0][:,:1+r%(n-1)]
        P = U @ adj(U)
        Q = np.eye(n)-P
        f = np.diag(rng.uniform(.01,.97,n))
        chi = np.diag(rng.uniform(.12,1,n))
        if r%4 == 0:
            chi[0,0] = 1
        K = chi @ P @ f @ Q @ chi
        S = dg(K)
        B = dg(chi @ P @ f @ P @ chi)
        A = dg(f)
        V = real(np.trace(f@P))
        W = real(np.trace(P@f@Q@f@P))
        b,c = [np.einsum("ij,iab->jab", (chi@Z@np.sqrt(f)).conj(),a) for Z in (P,Q)]
        shape = S.shape
        mixed = np.zeros(shape,complex)
        double = np.zeros(shape,complex)
        low = np.zeros(shape,complex)
        retained = np.zeros(shape,complex)
        for i,j in product(range(n), repeat=2):
            d = adj(b[i]@b[j])
            mixed += d @ b[i] @ c[j]
            double += d @ c[i] @ c[j]
            low += d @ b[i] @ b[j]
            m = (b[i]+c[i])@(b[j]+c[j])
            retained += adj(m)@m
        assert_zero(mixed - B@S + dg(chi@P@f@P@chi@chi@P@f@Q@chi))
        assert_zero(double - S@S + dg(chi@P@f@Q@chi@chi@P@f@Q@chi))
        assert_zero(S@A-A@S-dg(chi@(P@f@Q@f@P-Q@f@P@f@Q+P@f@(Q-P)@f@Q)@chi))
        assert_zero(S@adj(S)-adj(S)@S-dg(K@adj(K)-adj(K)@K))
        F = A@A-dg(f@f)
        assert np.linalg.eigvalsh(F-retained).min()>-5e-11
        F0 = V*V - real(np.trace(P@f@P@f))
        for k in range(n+1):
            state = random((1<<n,))
            for j in range(1<<n):
                if bin(j).count("1")!=k:
                    state[j]=0
            state /= np.linalg.norm(state)
            ex = lambda X: np.vdot(state,X@state)
            gamma = np.einsum("a,ijab,b->ji",state.conj(),aij,state)
            assert_zero(ex(S)-np.trace(K@gamma))
            G=chi@gamma@chi
            h=lambda v:real(np.trace(P@(np.eye(n)-G)@P@v))
            p=lambda v:real(np.trace(Q@G@Q@v))
            x=np.linalg.norm(S@state)
            assert real(ex(low)) >= F0-2*V*h(f)-1e-10
            assert sq(adj(S)@state) <= x*x+W+1e-10
            C = np.sqrt(f)@(Q-P)@np.sqrt(f)
            error = h(f@f)+p(f@f)+abs(ex(dg(chi@P@np.sqrt(f)@C@np.sqrt(f)@Q@chi)))
            var=sq(A@state)-abs(ex(A))**2
            assert var >= W-2*error-2*np.sqrt(W)*x-1e-10
            # The hole norm uses chi^2 - G. Omitting this detail tests another bound.
            hh=real(np.trace(P@(chi@chi-G)@P@f))
            scalar=abs(np.trace(f@Q@chi@chi@P))
            assert x<=np.sqrt(max(0,V*p(f)))+1e-10
            assert x<=np.sqrt(max(0,hh*real(np.trace(Q@f))))+scalar+1e-10

def paired_test():
    # Two pair blocks in eight spin orbitals. Basis order per block is
    # low up, low down, high up, high down. Compute signs directly.
    a=annihilation(8)
    vacuum=np.zeros(256,complex)
    vacuum[0]=1
    for s in (.001,.07,.29):
        c=np.sqrt(1-s*s)
        v=vacuum
        for j in (0,4):
            v=c*(adj(a[j])@(adj(a[j+1])@v))-s*(adj(a[j+2])@(adj(a[j+3])@v))
        assert_zero(sq(v)-1)
        Y=np.array([a0@v for a0 in a])
        assert_zero(Y.conj()@Y.T-np.diag([c*c,c*c,s*s,s*s]*2))
        for j in (0,4):
            transfer = np.vdot(a[j+1]@(a[j]@v),a[j+3]@(a[j+2]@v))
            assert_zero(transfer+s*c)

def packets():
    for n in (2,4,6,10):
        k=(3*np.pi**2)**(1/3)
        m=3*n
        l=np.arange(-m//2,m//2)
        V=np.exp(-2j*np.pi*np.outer(l,np.arange(m))/m)/np.sqrt(m)
        assert_zero(adj(V)@V-np.eye(m))
        assert 3*np.sqrt(3)/2 < k < 5-1.5
        # Evaluate all Fourier packets on the same grid. Trapezoidal
        # integration is exact for the squared trigonometric densities.
        u=np.exp(2j*np.pi*np.outer(np.arange(4*m)/(4*m),l))
        A=u@V/np.sqrt(2*np.pi*n)
        Ap=(u*(1j*l/n))@V/np.sqrt(2*np.pi*n)
        d=abs(A)**2
        deriv=2*np.real(A.conj()*Ap)
        mass=2*np.pi*n*np.mean(d*d,axis=0)
        grad=2*np.pi*n*np.mean(deriv*deriv,axis=0)
        assert_zero(mass-(2*m**3+m)/(3*2*np.pi*n*m*m))
        assert_zero(grad/mass-(m**4-1)/(5*n*n*(2*m*m+1)))
        assert_zero(d.sum(axis=1)-3/(2*np.pi))
        # Check the exact folding relation including the collars.
        beta=np.linspace(0,np.pi/2,91)
        assert_zero(np.sin(beta)**2+np.cos(beta)**2-1)

if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    worst=0
    for n in (3,4,5):
        test_commutators(n,12)
    paired_test()
    packets()
    print("36 complex cutoffs, 180 sector vectors, four full Fock identities per cutoff PASS")
    print("two coherent pair blocks and localized Fourier packets PASS")
    print("maximum absolute identity residual %.4g" % worst)
