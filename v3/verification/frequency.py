"""Finite Fourier regression for the signed estimate. Complex states, noncommuting mask and cutoffs."""
import numpy as np
rng=np.random.RandomState(8121838)
def random(shape):
    return rng.randn(*shape)+1j*rng.randn(*shape)
def adj(A):
    return A.conj().T
def fft(U):
    return np.fft.fft(U,axis=0)/np.sqrt(len(U))
def norm(A):
    return np.vdot(A,A).real
def annihilators(n):
    a=np.zeros((n,2**n,2**n))
    for i in range(n):
        for state in range(2**n):
            if state & (1<<i):
                a[i,state^(1<<i),state]=(-1)**bin(state&((1<<i)-1)).count("1")
    return a
n=6
a=annihilators(n)
U=np.exp(2j*np.pi*np.arange(n)[:,None]*np.arange(n)/n)/np.sqrt(n)
def projection(rows):
    return U[:,rows]@adj(U[:,rows])
P=projection([0,1,5])
Q=np.eye(n)-P
E=projection([1,5])
F=projection([2])
neg=(-np.arange(n))%n
gap=np.minimum(np.arange(n),neg)
tol=3.e-11
err=0.
for trial in range(24):
    omega=random((2**n,))
    omega/=np.linalg.norm(omega)
    basis=np.array([[ai.T@(aj@omega) for aj in a] for ai in a])
    def dg(A):
        return np.einsum("ij,ijb->b",A,basis)
    def cent(X):
        return X-np.vdot(omega,X)*omega
    mask=(rng.rand(n)<.4).astype(float)
    mask[0]=1.
    chi=np.diag(np.maximum(mask,rng.rand(n)))
    vals=[np.diag(v) for v in np.eye(n)]
    def S(p,f,q):
        return cent(dg(chi@p@f@q@chi))
    sparse=fft([S(E,f,F) for f in vals])
    # h in {2-1,2-5} modulo 6. Neither chi nor omega is translation invariant.
    err=max(err,np.max(abs(sparse[[0,2,4,5]])))
    bare=fft([S(P,f,Q) for f in vals])
    for radius in (.13,.67,1.8):
        weights=np.exp(-.5*(radius*gap)**2)
        window=np.fft.ifft(weights).real
        fs=np.array([np.diag(np.roll(window,z)) for z in range(n)])
        Y=np.array([S(P,f,Q) for f in fs])
        Z=np.array([S(Q,f,P) for f in fs])
        B=np.array([cent(dg(f)) for f in fs])
        err=max(err,np.max(abs(fft(Y)-weights[:,None]*bare)))
        W=np.array([norm(Q@f@P) for f in fs])
        # Use exact signed commutator for the preliminary defect.
        D=W-np.einsum("zi,zi->z",(Z-Y).conj(),B).real
        lhs=W@mask-norm(mask[:,None]*B)
        cross=np.vdot(mask[:,None]*Z,Y)
        rhs=2*D@mask+2*norm(Y)+2*abs(cross)
        assert lhs<=rhs+tol
        AZ=fft(mask[:,None]*Z)
        AY=fft(mask[:,None]*Y)
        Ah=fft(mask[:,None,None]*fs)
        err=max(err,abs(cross-np.vdot(AZ,fft(Y))))
        for h in range(n):
            ref=norm(Q@Ah[h]@P)
            assert norm(AZ[h])<=norm(AY[neg[h]])+ref+tol
            err=max(err,max(abs(AZ[h]-cent(dg(chi@Q@Ah[h]@P@chi)))))
        err=max(err,abs(sum(norm(Q@b@P) for b in Ah)-mask@W))
assert err<tol,err
print("24 correlated sector superpositions x 3 Fourier windows x 6 frequencies PASS")
print("Transfer support, filter multiplier, signed square, masked adjoint (opposite frequency), integrated HS cost")
print("Maximum identity residual %.3e"%err)

# Positive residual under phase, including velocities that do not match the phases.
for it in range(300):
    U,V,g=random((11,)),random((3,11)),rng.randn(3)
    rho=norm(U)
    j=(U.conj()@V.T).imag
    T=norm(V)
    Tint=T-np.dot(j,j)/rho
    Vp=V+1j*g[:,None]*U
    vp=j/rho+g
    assert abs(norm(Vp)-Tint-rho*np.dot(vp,vp))<tol
    assert np.sqrt(rho*norm(Vp))<=np.sqrt(rho*Tint)+rho*np.linalg.norm(vp)+tol
print("300 common-phase transformations PASS")
