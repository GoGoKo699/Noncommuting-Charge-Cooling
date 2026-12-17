"""Explicit Z-conserving n=4 construction, exactly B_4, no coherence."""
import numpy as np
from math import sqrt, acos
r=(sqrt(5)-1)/2
n=4
N=2**n
Ws={k:[b for b in range(N) if b.bit_count()==k] for k in range(n+1)}
idx=lambda i,b:i*N+b
U=np.eye(3*N,dtype=complex)
def swap(a,b):
    U[:,[a,b]]=U[:,[b,a]]
swap(idx(0,Ws[1][0]),idx(1,0))
for a,b in zip(Ws[2],[idx(1,b) for b in Ws[1]]+[idx(2,0)]):
    swap(idx(0,a),b)
for a,b in zip(Ws[3],Ws[1]):
    swap(idx(0,a),idx(2,b))
b1,b2=Ws[3][0],Ws[2][0]
g,s,t=idx(0,Ws[4][0]),idx(1,b1),idx(2,b2)
chi=np.zeros(3*N);chi[s]=sqrt(r);chi[t]=r
e=np.zeros(3*N);e[g]=1
v=e-chi
U-=np.outer(v,v)  # Householder on disjoint shell k=4.
# Pick exactly two ordinary labels as matches in bath weight 2, rotate remaining four.
matches=Ws[2][1:3]
cycle=[b for b in Ws[2] if b not in matches]
P=np.eye(3*N)
def permute_rows(i,cycle):
    for b,c in zip(cycle,cycle[1:]+cycle[:1]):
        P[idx(i,b),idx(i,b)]=0
        P[idx(i,c),idx(i,b)]=1
permute_rows(2,cycle)
permute_rows(2,Ws[3])  # derange bath weight-3 output for target2
# Only staying ground input with weight2 must have distinct output label.
b=Ws[2][-1]
target2_out=cycle[(cycle.index(b)+1)%len(cycle)] if b in cycle else b
ground_out=next(c for c in Ws[2] if c!=b and c!=target2_out)
permute_rows(0,[b,ground_out])
U=P@U
theta=acos(-r*r/2)
U[:,idx(1,matches[0])]*=np.exp(1j*theta)
U[:,idx(1,matches[1])]*=np.exp(-1j*theta)
assert np.max(abs(U.conj().T@U-np.eye(3*N)))<1e-12
energy=np.array([i+b.bit_count() for i in range(3) for b in range(N)])
assert np.max(abs(U*(energy[:,None]-energy[None,:])))<1e-12
w=np.array([r**b.bit_count()/(1+r)**n for b in range(N)])
A=U.reshape(3,N,3,N)
C=np.einsum('axib,cxjb,b->acij',A,A.conj(),w)
P=np.array([[C[o,o,i,i].real for i in range(3)] for o in range(3)])
B=4*r-2
print("population matrix (rows outputs, cols inputs):\n",P)
print("errors",P[0,0],1-P[0,1],1-P[0,2],"B",B)
print("gap one",np.array([[C[a,a+1,i,i+1] for i in range(2)] for a in range(2)]))
print("gap two",C[0,2,0,2])
C0=C.copy()
for i in range(3):
    for a in range(3):
        C0[a,a,i,i]=0
assert np.max(abs(C0))<1e-12
assert np.max(abs(np.array([P[0,0],1-P[0,1],1-P[0,2]])-B))<1e-12
T=np.array([[0,1,1],[r,0,0],[r*r,0,0]])
assert np.max(np.sum(abs(P-T),axis=0)/2-B)<1e-12
