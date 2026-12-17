from math import comb,sqrt
from collections import defaultdict

def mult(n):
 return {j2:comb(n,(n-j2)//2)-(comb(n,(n-j2)//2-1) if (n-j2)//2 else 0) for j2 in range(n%2,n+1,2)}
# Coupled basis indexed by twice-spin J, bath j, bath multiplicity k and twice-M.
def cg(j,m,s):
 den=2*(j+1); M=m+s
 if s==1:
  u=sqrt((j+m+2)/den);v=-sqrt((j-m)/den)
 else:
  u=sqrt((j-m+2)/den);v=sqrt((j+m)/den)
 a=[]
 if u:a.append((j+1,M,u))
 if v:a.append((j-1,M,v))
 return a

def swap_labels(g,J,j,k):
 lo,hi=J-1,J+1
 count=min(g.get(lo,0),g.get(hi,0))
 if k<count:return (hi if j==lo else lo),k
 return j,k

def output(g,j,m,k,s):
 out=defaultdict(float)
 for J,M,c in cg(j,m,s):
  jp,kp=swap_labels(g,J,j,k)
  for sp in (-1,1):
   mp=M-sp
   if abs(mp)>jp:continue
   for JJ,MM,d in cg(jp,mp,sp):
    if JJ==J:out[(sp,jp,mp,kp)]+=c*d
 return dict(out)

def calc(n,q):
 g=mult(n); down=up=coh=norm=0
 for j,dim in g.items():
  for m in range(-j,j+1,2):
   k=(n+m)//2; p=q**k*(1-q)**(n-k)
   for l in range(dim):
    v=output(g,j,m,l,-1); u=output(g,j,m,l,1)
    assert abs(sum(x*x for x in v.values())-1)<1e-12
    assert abs(sum(x*x for x in u.values())-1)<1e-12
    down+=p*sum(x*x for key,x in v.items() if key[0]==-1)
    up+=p*sum(x*x for key,x in u.items() if key[0]==-1)
    coh+=p*sum(x*v.get((-1,*key[1:]),0) for key,x in u.items() if key[0]==1)
    norm+=p
 assert abs(norm-1)<1e-10
 assert abs(up-(1-q)/q*(1-down))<1e-10
 return down,coh

def analytic(n,q):
 g=mult(n); d=0
 for j,dim in g.items():
  for m in range(-j,j+1,2):
   k=(n+m)//2;p=q**k*(1-q)**(n-k)
   r=(j-m)//2; a=(r+1)/(j+1);b=(j-r)/(j+1)
   lo=min(dim,g.get(j-2,0));hi=min(dim,g.get(j+2,0))
   # In this particular permutation residual same-j branches have the same phase.
   v=(b*r/(j-1)*lo if j>1 else 0)+a*(j+1-r)/(j+3)*hi
   v+=a*a*(dim-hi)+b*b*(dim-lo)+2*a*b*(dim-max(hi,lo))
   d+=p*v
 return d

def u1(n,q):
 return sum(comb(n,k)*q**k*(1-q)**(n-k)*max(0,1-k/(n-k+1)) for k in range(n+1))
if __name__=='__main__':
 for q in (.6,.7,.9):
  for n in range(1,11):
   d,c=calc(n,q); e=analytic(n,q)
   assert abs(d-e)<1e-11,(n,q,d,e)
   assert d+1e-12>=u1(n,q)
  print(q,'n=10 SU2 delta, coherence:',calc(10,q),'U1 delta:',u1(10,q))
 print('Finite invariant construction checks passed.')
