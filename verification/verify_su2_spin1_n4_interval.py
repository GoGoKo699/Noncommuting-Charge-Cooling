"""Exact rational-angle SU(2)-invariant n=4 witness and interval CP checks."""
from math import comb
from mpmath import iv
from sympy.physics.wigner import clebsch_gordan
iv.dps=50
Q=lambda p,q=1:iv.mpf(p)/q
r=(iv.sqrt(Q(5))-1)/2
a=Q(1003,2000)  # CP weight .5015; error <= .4985
n=4
bth=[(j,m,l) for j in range(3) for m in range(-j,j+1) for l in range(comb(n,2-j)-(comb(n,1-j) if j<=1 else 0))]
d=len(bth)
weights=[r**(2-m)/(1+r)**4 for j,m,l in bth]
labels={J:sorted(set((j,l) for j,m,l in bth if abs(j-1)<=J<=j+1)) for J in range(4)}
def mm(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))]for i in range(len(A))]
def eye(k,s=1):return [[Q(s if i==j else 0)for j in range(k)]for i in range(k)]
def setblock(A,idx,B):
    for i,x in enumerate(idx):
      for j,y in enumerate(idx):A[x][y]=B[i][j]
M=[[Q(0),Q(-13,100),Q(5,100)],[Q(13,100),Q(0),Q(13,100)],[Q(-5,100),Q(-13,100),Q(0)]]
z=iv.sqrt(Q(13,100)**2+Q(5,100)**2+Q(13,100)**2)
M2=mm(M,M)
expM=[[Q(int(i==j))+iv.sin(z)/z*M[i][j]+(1-iv.cos(z))/z**2*M2[i][j] for j in range(3)]for i in range(3)]
A0=[[0,0,1],[0,-1,0],[-1,0,0]]
U1=eye(6,-1);setblock(U1,[0,2,5],mm(A0,expM))
U2=eye(4);c,s=iv.cos(Q(44,100)),iv.sin(Q(44,100));setblock(U2,[0,3],[[c,s],[-s,c]])
Ublocks=[eye(3),U1,U2,eye(1,-1)]
def cg(J,t,j,m):
    val=clebsch_gordan(1,j,J,1-t,m,m+1-t)
    if not val:return Q(0)
    p,q=(val*val).as_numer_denom()
    return (1 if val>0 else -1)*iv.sqrt(Q(int(p),int(q)))
states=[(t,b)for t in range(3)for b in range(d)]
U=[[Q(0)for _ in states]for _ in states]
cgcache={}
for out,(to,bo) in enumerate(states):
    jo,mo,lo=bth[bo]
    for inp,(ti,bi) in enumerate(states):
      ji,mi,li=bth[bi]
      if mo+1-to!=mi+1-ti:continue
      for J,L in labels.items():
        if (jo,lo)not in L or(ji,li)not in L:continue
        for j,m,t in [(jo,mo,to),(ji,mi,ti)]:
          if (J,t,j,m)not in cgcache:cgcache[J,t,j,m]=cg(J,t,j,m)
        U[out][inp]+=cgcache[J,to,jo,mo]*Ublocks[J][L.index((jo,lo))][L.index((ji,li))]*cgcache[J,ti,ji,mi]
def choi(to,ti,uo,ui):
    return sum(weights[b]*U[to*d+c][ti*d+b]*U[uo*d+c][ui*d+b]for b in range(d)for c in range(d))
P=[[choi(o,i,o,i)for i in range(3)]for o in range(3)]
cminus=choi(0,1,1,2)
cplus=choi(1,0,2,1)
cd=[choi(i,i,j,j)for i,j in [(0,1),(1,2),(0,2)]]
checks=[P[0][2]-a, P[2][0]-a*r*r, P[1][2],
        P[0][1]-a-cminus**2/P[1][2],
        P[2][1],P[1][0]-a*r-cplus**2/P[2][1]]
assert all(x>0 for x in checks)
for i,x in enumerate(checks):print("margin",i,x)
for row in P:print("pop",[str(x)for x in row])
print("shift -1",cminus,"shift +1",cplus)
print("unchanged coherence c01,c12,c02",*[str(x)for x in cd])
print("half diamond <= ",1-a,"; highest-input lower ",1-P[0][2])
