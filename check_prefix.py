"""Independent prefix span construction checks, two layers of disjoint record banks."""
import numpy as np
from itertools import product
rng=np.random.default_rng(14213)
def orth(d):
    return np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
def rows(mask,n):
    return np.array(sorted(range(8),key=lambda x:(x&mask,x&~mask))).reshape(1<<mask.bit_count(),-1)
def transform(v,M,new):
    z=[]
    for a in M:
        order=rows(new,3)
        w=np.zeros_like(v)
        c=v[order].reshape(order.shape[0],-1)
        w[order]=(c@a.T).reshape(w[order].shape)
        z.append(w)
    return z
def run(masks,counts):
    # Original layers commute with the protected classical register projections.
    # Distinct protected strings can use different maps.
    H=2
    y=orth(8*H)[:,0].reshape(8,H)
    states=[y]
    for m,c in zip(masks,counts):
        order=rows(m,3)
        layer=np.zeros((len(states),c,8,H),dtype=complex)
        for i in order:
            d=i.size*H
            U=orth(d)
            for k in range(c):
                Q=U[:,k::c]
                for a,w in enumerate(states):
                    layer[a,k,i]=(Q@(Q.conj().T@w[i].reshape(-1))).reshape(i.size,H)
        states=layer.reshape(-1,8,H)
    # Orthogonal hidden space for each terminal outcome sector.
    N=np.prod(counts)
    end=np.zeros((N,8,8*H),complex)
    for i in range(8):end[:,i,i*H:(i+1)*H]=states[:,i]
    curr=[end.sum(axis=0)]
    worst=0.
    for m,c in zip(masks,counts):
        order=rows(m,3)
        pref=end.reshape(len(curr),c,-1,8,8*H).sum(axis=2)
        sp=[]
        for k in range(c):
            M=np.column_stack([w[i].ravel() for w in pref[:,k] for i in order])
            U,s,_=np.linalg.svd(M,full_matrices=False)
            Q=U[:,s>1e-11]
            sp.append(Q@Q.conj().T)
        sp[-1]=np.eye(len(sp[-1]))-sum(sp[:-1])
        for P in sp:worst=max(worst,np.max(np.abs(P@P-P)))
        curr=[a for v in curr for a in transform(v,sp,m)]
        worst=max(worst,np.max(np.abs(curr-pref.reshape(len(curr),8,8*H))))
    return worst
W=[]
for m in product(range(8),repeat=2):
    for c in ((4,2),(2,4),(2,2)):W.append(run(m,c))
print('cases',len(W),'largest absolute error',max(W))
assert max(W)<1e-10
