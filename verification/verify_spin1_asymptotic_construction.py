"""Small-n direct evaluation in Schur basis of deterministic signed-permutation lift.
No dense physical Hilbert matrices. Uses SymPy's CG convention matching proof.
This is a construction check, not a finite-n optimization or asymptotic proof.
"""
import math
import itertools
from collections import defaultdict
from functools import lru_cache
import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan
r=(math.sqrt(5)-1)/2

@lru_cache(None)
def cg(n,l,h,e,t):
    j2=n-2*l; J2=n+2-2*t
    if h<0 or h>j2 or J2<0: return 0.
    j=Rational(j2,2); J=Rational(J2,2); mb=j-h; m=1-e
    if not abs(j-1)<=J<=j+1 or abs(mb+m)>J: return 0.
    return float(clebsch_gordan(j,1,J,mb,m,mb+m))

def setup(n):
    g=[math.comb(n,l)-(math.comb(n,l-1) if l else 0) for l in range(n//2+1)]
    # Effective block permutation on (l,alpha), e=t-l implicit.
    P={}
    for t in range(len(g)+2):
        d=[g[t-e] if 0<=t-e<len(g) else 0 for e in range(3)]
        s=d[1]+d[2]; b=min(d[0],s)
        M=[0,0,0]
        if s:
            M[1]=(b*d[1])//s
            M[2]=b-M[1]
        block={(t-e,a):(t-e,a) for e in range(3) for a in range(d[e])}
        cursor=0
        for e in [1,2]:
            for a in range(M[e]):
                x=(t,cursor); y=(t-e,a)
                block[x]=y; block[y]=x; cursor+=1
        P[t]=block
    # Deterministic phase quartets per output triple/collision pattern.
    signs={}
    hadamard=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1))
    for l,gl in enumerate(g):
        groups=defaultdict(list)
        for alpha in range(gl):
            out=[P[l+e][l,alpha] for e in range(3)]
            targets=tuple(l+e-out[e][0] for e in range(3))
            collide=tuple(out[e]==out[f] for e,f in [(0,1),(0,2),(1,2)])
            groups[targets,collide].append(alpha)
        for group in groups.values():
            for i,alpha in enumerate(group):
                for e in range(3):
                    signs[l,e,alpha]=hadamard[e][i%4]
    return g,P,signs

def calc(n):
    g,P,signs=setup(n)
    valid={}
    for t,block in P.items():
        J2=n+2-2*t
        valid[t]=all(J2>=0 and abs((n-2*l)-2)<=J2<=n-2*l+2 for l,a in block)
    C=np.zeros((3,3,3,3)); D=np.zeros_like(C)
    Z=sum(gl*r**l for l,gl in enumerate(g))/((1+r)**n*(1-r))
    for l,gl in enumerate(g):
        for alpha in range(gl):
            w=r**l/((1+r)**n*(1-r)*Z)
            # Effective channel.
            out=[P[l+e][l,alpha] for e in range(3)]
            target=[l+e-out[e][0] for e in range(3)]
            for e in range(3):
                for f in range(3):
                    if out[e]==out[f]:
                        D[target[e],target[f],e,f]+=w*signs[l,e,alpha]*signs[l,f,alpha]
            # Physical channel.
            for h in range(n-2*l+1):
                w=r**(l+h)/(1+r)**n
                A=[[defaultdict(float) for a in range(3)] for e in range(3)]
                for e in range(3):
                    for t in range(l,l+3):
                        c0=cg(n,l,h,e,t)
                        if c0==0: continue
                        if valid[t]:
                            lp,beta=P[t][l,alpha]; sgn=signs[l,t-l,alpha]
                        else:
                            lp,beta=l,alpha; sgn=1
                        for a in range(3):
                            hp=h+l-lp-a+e
                            # m_b'=m_b+a-e; j'=n/2-lp => h'=h+l-lp-a+e.
                            c1=cg(n,lp,hp,a,t)
                            if c1:
                                A[e][a][lp,hp,beta]+=c0*c1*sgn
                for e in range(3):
                    for f in range(3):
                        for a in range(3):
                            b=a-e+f
                            if 0<=b<3:
                                C[a,b,e,f]+=w*sum(v*A[f][b].get(k,0.) for k,v in A[e][a].items())
    assert np.max(np.abs(np.einsum('aaef->ef',C)-np.eye(3)))<1e-9
    assert np.max(np.abs(np.einsum('aaef->ef',D)-np.eye(3)))<1e-9
    pop=np.array([[C[a,a,e,e] for e in range(3)] for a in range(3)])
    eff=np.array([[D[a,a,e,e] for e in range(3)] for a in range(3)])
    p=[math.comb(n,l)*r**l/(1+r)**n for l in range(n+1)]
    B=max(p[l]+r*r*(p[l-1] if l else 0) for l in range(n+1))
    gap1=np.array([[C[a,a+1,e,e+1] for e in range(2)] for a in range(2)])
    gap2=C[0,2,0,2]
    print(f'n={n} B={B:.9f} eff_res={eff[0,0]:.9f} actual_res={pop[0,0]:.9f} delta_max_entry={np.max(np.abs(C-D)):.9f}')
    print('physical population:',pop,sep='\n')
    print('physical gap-one:',gap1,sep='\n')
    print('physical gap-two:',gap2)
    print('effective gap-one:', [[D[a,a+1,e,e+1] for e in range(2)]for a in range(2)])
    return C,D
if __name__=='__main__':
    import sys
    for n in map(int,sys.argv[1:] or [4,6,8,10,12]): calc(n)
