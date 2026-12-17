#!/usr/bin/env python3
"""Finite checks of noncommuting-charge cooling. Requires NumPy.

This constructs conserving unitaries in a recursively built Schur basis,
checks their actual physical spin commutators, evaluates all four matrix
units of the induced channel, and compares finite formulas. The analytical
note, not this script, supplies universal and asymptotic converses.
"""
import math
import numpy as np
from fractions import Fraction

TOL = 2e-10


def mult(n, j2):
    if j2 < 0 or j2 > n or (n-j2) % 2:
        return 0
    r = (n-j2)//2
    return math.comb(n,r) - (math.comb(n,r-1) if r else 0)


def coupled(bath):
    """Prepend one spin. Key J2 -> [(old j2, old multiplicity, {M2: vector})].
    Standard real CG conventions: higher J has both positive components.
    Lower J has a negative up component and positive down component.
    """
    out = {}
    for j2, copies in sorted(bath.items()):
        for i, copy in enumerate(copies):
            for J2 in (j2+1,j2-1):
                if J2 < 0:
                    continue
                states = {}
                dimension = len(next(iter(copy.values())))
                for M2 in range(-J2,J2+1,2):
                    # m2 for target up/down equals M2-1 / M2+1
                    if J2 == j2+1:
                        a = math.sqrt((J2+M2)/(2*J2))
                        d = math.sqrt((J2-M2)/(2*J2))
                    else:
                        a = -math.sqrt((J2+2-M2)/(2*(J2+2)))
                        d = math.sqrt((J2+2+M2)/(2*(J2+2)))
                    vec = np.zeros(2*dimension)
                    if M2-1 in copy:
                        vec[:dimension] = a*copy[M2-1]
                    else:
                        assert abs(a) < TOL
                    if M2+1 in copy:
                        vec[dimension:] = d*copy[M2+1]
                    else:
                        assert abs(d) < TOL
                    states[M2] = vec
                out.setdefault(J2,[]).append((j2,i,states))
    return out


def bath_basis(n):
    basis = {0:[{0: np.ones(1)}]}
    for k in range(n):
        result = coupled(basis)
        basis = {j2:[states for _,_,states in v] for j2,v in result.items()}
        assert all(len(v)==mult(k+1,j2) for j2,v in basis.items())
    return basis


def maximal_exchange(a,b):
    M=np.eye(a+b)
    for i in range(min(a,b)):
        M[i,i]=M[a+i,a+i]=0
        M[i,a+i]=M[a+i,i]=1
    return M


def invariant_unitary(n, mode="maximal", x=0.0, rng=None):
    joint=coupled(bath_basis(n))
    N=2**(n+1)
    U=np.zeros((N,N),complex)
    for J2, copies in joint.items():
        a=mult(n,J2-1); b=mult(n,J2+1)
        assert len(copies)==a+b
        assert [row[0] for row in copies]==[J2-1]*a+[J2+1]*b
        if mode=="maximal":
            block=maximal_exchange(a,b)
        elif mode=="exact3":
            assert n==3 and J2 in (0,2,4)
            if J2==0 or J2==4:
                block=-np.eye(a+b)
            else:
                assert (a,b)==(2,1)
                s=math.sqrt(1-x*x)
                block=np.array([[1,0,0],[0,x,-s],[0,s,x]])
        elif mode=="random":
            raw=rng.normal(size=(a+b,a+b))+1j*rng.normal(size=(a+b,a+b))
            block=np.linalg.qr(raw)[0]
        else:
            raise ValueError(mode)
        for M2 in range(-J2,J2+1,2):
            V=np.column_stack([states[M2] for _,_,states in copies])
            assert np.linalg.norm(V.T@V-np.eye(a+b)) < TOL
            U+=V@block@V.T
    return U


def global_ops(n):
    N=2**(n+1)
    Z=np.diag([(n+1)/2-i.bit_count() for i in range(N)])
    P=np.zeros((N,N))
    for i in range(N):
        for k in range(n+1):
            if i&(1<<k):
                P[i^(1<<k),i]=1
    return Z,P


def assert_conserves(U,n,full=True):
    Z,P=global_ops(n)
    assert np.linalg.norm(U@U.conj().T-np.eye(len(U))) < 1e-8
    assert np.linalg.norm(U@Z-Z@U) < 1e-8
    if full:
        assert np.linalg.norm(U@P-P@U) < 1e-8


def channel(U,n,q):
    d=2**n
    weights=np.array([q**(n-i.bit_count())*(1-q)**i.bit_count() for i in range(d)])
    U=U.reshape(2,d,2,d)
    # L[out,row, input,row] arrangement L[a,b,i,j]
    L=np.einsum("akil,bkjl,l->abij",U,U.conj(),weights,optimize=True)
    delta=L[1,1,1,1].real
    c=L[0,1,0,1]
    b=(1-q)/q
    expected=np.zeros_like(L)
    expected[:,:,0,0]=np.diag([1-b*(1-delta), b*(1-delta)])
    expected[:,:,1,1]=np.diag([1-delta,delta])
    expected[0,1,0,1]=c
    expected[1,0,1,0]=c.conjugate()
    assert np.max(np.abs(expected-L))<TOL
    p_up=.5*(L[0,0,0,0]+L[0,0,1,1]).real
    assert abs(p_up-(1-b/2-(1-b)*delta/2))<TOL
    return delta,c,p_up


def abelian_delta(n,q):
    total=0.
    for k in range(n+1):
        d=math.comb(n,k)
        a=math.comb(n,k-1) if k else 0
        total+=max(d-a,0)*q**k*(1-q)**(n-k)
    return total


def abelian_unitary(n):
    d=2**n
    U=np.eye(2*d)
    for k in range(n+1):
        down=[d+i for i in range(d) if n-i.bit_count()==k]
        up=[i for i in range(d) if n-i.bit_count()==k-1]
        for a,b in zip(down,up):
            U[a,a]=U[b,b]=0
            U[a,b]=U[b,a]=1
    return U


def schur_population_formula(n,q):
    """Evaluate maximal exchange exactly in weights (float arithmetic)."""
    total=0.
    b=(1-q)/q
    lower=0.
    coherence_upper=0.
    for j2 in range(n%2,n+1,2):
        g=mult(n,j2)
        gm=mult(n,j2-2)
        gp=mult(n,j2+2)
        # On every common multiplicity space, choose exchanges of first indices
        swap_minus=min(g,gm)/g
        swap_plus=min(g,gp)/g
        d_same=1-swap_minus
        a_same=1-swap_plus
        overlap=min(d_same,a_same)
        # bath probability per multiplicity, m=j-r:
        up_at_top=(n+j2)//2
        w=g*q**up_at_top*(1-q)**(n-up_at_top)
        for r in range(j2+1):
            u=(r+1)/(j2+1); v=(j2-r)/(j2+1)
            p_minus=(v*r/(j2-1))*swap_minus if gm and j2>1 else 0.
            p_plus=u*(j2-r+1)/(j2+3)*swap_plus
            p_same=u*u*a_same + v*v*d_same + 2*u*v*overlap
            total+=w*(p_minus+p_plus+p_same)
            if j2>=8 and r==1:
                lower+=w/(2*(j2+1))
            if gm>=g and j2>1:
                c_bound=r/math.sqrt((j2+1)*(j2-1))+(r+1)/math.sqrt((j2+1)*(j2+3))+(r+1)/(j2+1)
                coherence_upper+=w*min(1.,c_bound)
            else:
                coherence_upper+=w
            w*=b
    return total,lower,coherence_upper


def exact3(q):
    a=q*(1-q)
    x=(3+2*a)/(9*(1-2*a))
    p=q+a*(2*q-1)*(3-2*a)/(18*(1-2*a))
    return x,p


def exact_coefficients_rational():
    """Check the weighted-overlap quadratic and exact optimum rationally."""
    for q in (Fraction(51,100),Fraction(3,5),Fraction(7,10),
              Fraction(9,10),Fraction(99,100)):
        v=Fraction(0); w=[]; const=Fraction(0)
        for J,a,b in ((0,0,2),(1,2,1),(2,1,0)):
            wj=Fraction(0)
            for M in range(-J,J+1):
                p=q**(M+2)*(1-q)**(2-M)
                pa=Fraction(J+M,2*J) if a else 0
                pb=Fraction(J+1-M,2*(J+1)) if b else 0
                if a and b:
                    dv=pa-pb
                    const+=p*(pb*pb*(a+b)+2*pb*dv*a)
                    v+=p*dv*dv
                elif a:
                    const+=p*pa*pa*a
                elif b:
                    const+=p*pb*pb*b
                if b:
                    wj+=p*Fraction((J+1)**2-M*M,4*(J+1)**2)
            w.append(wj)
        a=q*(1-q)
        assert v==9*a*(1-2*a)/16
        assert w[0]+w[1]==a*(3+2*a)/16
        x=(w[0]+w[1])/v
        for xx,expected in ((x,exact3(q)[1]),(Fraction(1,3),q+a*(2*q-1)/6)):
            T=const+v*(1+xx*xx)-2*w[0]*(1+xx)-2*w[1]*xx
            p=(q*q-(2*q-1)*T)/(2*q*(1-q))
            assert p==expected


def direct_checks():
    rng=np.random.default_rng(20261217)
    for n in range(1,7):
        U=invariant_unitary(n)
        V=abelian_unitary(n)
        assert_conserves(U,n)
        assert_conserves(V,n,False)
        for q in (.51,.7,.9):
            delta,c,p=channel(U,n,q)
            expected,lower,c_upper=schur_population_formula(n,q)
            assert abs(delta-expected)<TOL
            assert delta+TOL>=lower
            assert abs(c)<=c_upper+TOL
            dz,cz,pz=channel(V,n,q)
            assert abs(dz-abelian_delta(n,q))<TOL
            assert abs(cz)<=dz+TOL
            assert p<=pz+TOL
            if n<=2:
                assert abs(pz-q)<TOL
            if n==3:
                x,p3=exact3(q)
                for xx,target in ((x,p3),(1/3,q+q*(1-q)*(2*q-1)/6)):
                    W=invariant_unitary(3,"exact3",xx)
                    assert_conserves(W,3)
                    assert abs(channel(W,3,q)[2]-target)<TOL
                assert abs(pz-(q+q*(1-q)*(2*q-1)/2))<TOL
                for _ in range(10):
                    W=invariant_unitary(3,"random",rng=rng)
                    assert_conserves(W,3)
                    assert channel(W,3,q)[2]<=p3+TOL
    # Exercise the converse on random unitaries in larger irreps.
    # Rather than exponentiate total arrays, verify its scalar inequality.
    for j2 in range(8,1001):
        u=2/(j2+1); v=(j2-1)/(j2+1)
        assert (v/math.sqrt(2)-u)**2 >= 1/(2*(j2+1))
    print("PASS: actual unitaries, spin commutators, 4 matrix-unit channels,")
    print("      finite Schur formulas, exact 3-spin optimum witness, U(1) comparator")
    print("      and finite scalar converse inequality.")


def scale_table():
    q=.7
    print("n       SU(2) construction delta     n*delta        U(1) exact delta")
    for n in (16,32,64,128,256,512):
        ds,lower,cu=schur_population_formula(n,q)
        dz=abelian_delta(n,q)
        assert ds>=lower
        assert ds>dz
        print(f"{n:<6}  {ds:>20.10g}  {n*ds:>12.6f}  {dz:>20.10g}")
    print("Finite values illustrate rates; they do not establish asymptotic proofs.")


if __name__=="__main__":
    exact_coefficients_rational()
    direct_checks()
    scale_table()
