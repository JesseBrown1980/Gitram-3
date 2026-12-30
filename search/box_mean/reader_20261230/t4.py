"""test 4: mean of sum |s|^2 under W^2 (weight 2 beta) by heat bath, every orbit, all 8 twists, against the program's bound at that beta"""
import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import numpy as np, means, time
from scipy.special import ive
from rat import Q
from mine import *
beta=float(sys.argv[1]); F=int(sys.argv[2]); n0=int(sys.argv[3]); rounds=int(sys.argv[4]); rng=np.random.default_rng(int(1000*beta)+7)
r=[Q(1)]+[Q(int(float(ive(2*j+1,8*beta)/ive(1,8*beta))*2**50)+2,2**50) for j in range(1,7)]
S=[(n,k,E,s) for E in (4,6) for (n,k),s in zip(means.label_sets(E),means.sets(E))]
bd=np.array([(lambda v:v.n/v.d)(means.value(s[3],r)) for n,k,E,s in S]); sup=np.array([(lambda v:v.n/v.d)(means.value(s[3],[Q(1)]*7)) for n,k,E,s in S])
worst={}
for tw in itertools.product((0,1),repeat=3):
    sg=twist_signs(tw); U=haar(rng,(F,24)); U[:F//2]=[1,0,0,0]
    for _ in range(n0): sweep(rng,U,2*beta,sg)
    acc=[]
    for _ in range(rounds):
        for _ in range(5): sweep(rng,U,2*beta,sg)
        acc.append([ (lambda x:(x.mean(),x.std()/np.sqrt(F)))(rho(n,U)) for n,k,E,s in S])
    acc=np.array(acc); m=acc[:,:,0].mean(0); er=np.sqrt((acc[:,:,1]**2).mean(0)/rounds)
    q=m/bd; i=q.argmax(); z=((m-bd)/er).max()
    w6=[sum(k*x for (n,k,E,s),x in zip(S,v) if E==6 and s[0]==0) for v in (m,bd,sup)]
    print('beta',beta,'twist',tw,'largest mean/bound %.4f +- %.4f'%(q[i],er[i]/bd[i]),'at',''.join(map(str,S[i][0])),'| worst sigma %.1f'%z,'| plaquette %.4f'%(plaq(U)*sg).mean(),flush=True)
    for i in range(len(S)): worst[i]=max(worst.get(i,(0,0)),(q[i],m[i],er[i],tw))
print('--- every orbit, twist with the largest quotient')
for i,(n,k,E,s) in enumerate(S): print(E,s[0],''.join(map(str,n)),k,'mean %.4f(%.4f)'%worst[i][1:3],'bound %.4f sup %.3f quotient %.3f'%(bd[i],sup[i],worst[i][0]),worst[i][3])
