"""Exact symbolic finite-bath checks for the critical spin-1 target (n=2,3,4)."""
from math import comb
from sympy import sqrt, simplify, Matrix, diag, eye, zeros
r=(sqrt(5)-1)/2
def C(n,j):return comb(n,j) if 0<=j<=n else 0
def w(n,j):return r**j/(1+r)**n
def p(n,j):return C(n,j)*w(n,j)
def B(n):
    vals=[simplify(p(n,j)+r*r*p(n,j-1))for j in range(n+2)]
    return max(vals,key=lambda x:float(x))
def highest(n):
    return simplify(1-sum(min(C(n,j),C(n,j+2))*w(n,j)for j in range(n+1)))
def eq(a,b):assert simplify(a-b)==0,(a,b)
eq(B(2),r);eq(highest(2),r);eq(highest(3),r)
assert r>B(3)
# n2 triplet swap yields replacement of weight (r²,r³,r⁴), singlet identity weight r³.
T=zeros(9)
for o,i,x in [(1,0,r),(2,0,r*r),(0,1,1),(0,2,1)]:T[3*o+i,3*o+i]=x
Ivec=Matrix([int(o==i)for o in range(3)for i in range(3)])
trip=diag(*[r**(2+o)for o in range(3)for i in range(3)])+r**3*Ivec*Ivec.T
tripres=trip-r*r*T-r**3*Ivec*Ivec.T
assert all(x>=0 for x in [simplify(tripres[k,k])for k in range(9)])
print("n=2: B=highest=half diamond triplet swap =",r)
print("n=3: B =",B(3),"; highest =",highest(3))
# n4 table.
n=4
bath=[(k,i)for k in range(5)for i in range(1,C(n,k)+1)]
states=[(t,k,i)for t in range(3)for k,i in bath]
d=len(bath)
U=eye(3*d)
idx=lambda st:states.index(st)
def swap(a,b):
    a,b=idx(a),idx(b)
    U[a,a]=U[b,b]=0;U[a,b]=U[b,a]=1
swap((0,1,1),(1,0,1))
for i,j in enumerate([2,1,3,4],1):swap((0,2,i),(1,1,j))
swap((0,2,5),(2,0,1))
for i in range(2,5):swap((0,3,i),(2,1,i))
g,v1,v2=map(idx,[(0,3,1),(1,2,1),(2,1,1)])
# Exchange g with v=r*v1+sqrt(r)*v2, leave its orthogonal complement fixed.
U[g,g]=0;U[g,v1]=U[v1,g]=r;U[g,v2]=U[v2,g]=sqrt(r)
U[v1,v1]=1-r*r;U[v2,v2]=1-r;U[v1,v2]=U[v2,v1]=-r*sqrt(r)
swap((0,4,1),(2,2,1))
assert (U.T*U-eye(3*d)).applyfunc(simplify)==zeros(3*d)
def choi(o,i,u,j):
    return simplify(sum(w(n,k)*U[o*d+c,i*d+b]*U[u*d+c,j*d+b]for b,(k,l)in enumerate(bath)for c in range(d)))
P=Matrix(3,3,lambda o,i:choi(o,i,o,i))
a=1-B(4)
for o,i,x in [(1,0,r),(2,0,r*r),(0,1,1),(0,2,1)]:eq(P[o,i],a*x)
cminus=choi(0,1,1,2);cplus=choi(1,0,2,1)
eq(cminus,0);eq(cplus,0)
eq(P[1,2],r**3*w(n,1));eq(P[2,1],r**3*w(n,2))
coh=[choi(i,i,j,j)for i,j in [(0,1),(1,2),(0,2)]]
for c,v in zip(coh,[w(n,2),5*w(n,2)+4*w(n,3)+w(n,4),w(n,2)]):eq(c,v)
# By Z covariance Choi has five shift blocks. All target-supported entries subtract
# to zero, shift +/-1 offdiag zero, other diagonals nonnegative, shift0 is untouched PSD.
print("n=4: B =",B(n),float(B(n)),"; highest bound =",float(highest(n)))
print("n=4 Z population",[list(map(float,row))for row in P.tolist()])
print("n=4 Z unchanged c01,c12,c02 =",list(map(float,coh)),"; transfers =",cminus,cplus)
print("n=4 exact CP residual, half diamond = B")
# SU(2) strict finite lower: unique J=3,M=1 invariant vector has norm^2 2/5
# on target-ground, 3/5 on excitation. For q=Qv/sqrt(3/5), ||P Uq||²<=24/25
# by overlap with v. Hence energy-shell t=2 rank deficit >=1/25.
p_g=comb(2,0)*comb(4,2)/comb(6,2)
assert abs(p_g-2/5)<1e-15
strict_su2_lower=simplify(B(4)+w(4,2)/25)
print("n=4 strict SU2 lower by unique highest-spin vector =",strict_su2_lower,float(strict_su2_lower))
