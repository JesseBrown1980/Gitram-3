"""test 1: Lemma P point by point with |chi_1|^2; suprema against states.c / means.py with A empty (label set by label set)"""
import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import numpy as np, means
from rat import Q
from mine import *
from pair import *
rng=np.random.default_rng(5)
one=[Q(1)]*7
worst=0
for E in (4,6):
    S=means.sets(E); mine,_=orbits(E)
    m={n:k for n,k in mine}; P=means.label_sets(E)
    assert dict(P)==m, 'orbit lists differ'
    print('energy',E,'orbits',len(P))
    for (n,k),(f,lab,size,form) in zip(P,S):
        U=haar(rng,(4000,24)); U[0]=[1,0,0,0]
        near=U[2000:3000]*0.12; near[...,0]=1; U[2000:3000]=near/np.linalg.norm(near,axis=-1,keepdims=True)
        # flat fields with holonomies in U(1): random gauge copies not needed
        r=rho(n,U); p,sup=pointwise(n,U)
        v=means.value(form,one); v=v.n/v.d
        cl,terms_,ch,colour=means.loops(n)
        q=(r/np.maximum(p,1e-300)).max(); worst=max(worst,q)
        print(E,f,lab,size,'rho/pointwise max %.9f'%q,'| sup unreduced %.6f program(A empty) %.6f colour %.4f'%(sup,v,colour.n/colour.d),'| rho(1) %.6f max rho %.6f'%(r[0],r.max()),flush=True)
        assert q<1+1e-9 and r.max()<=v*(1+1e-9)
print('worst',worst)
