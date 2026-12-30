# gluing on the torus of coarse side four (12^4 sites), new tables: counts, shares, lending; random orientation for every window
import sys; sys.path.insert(0,"/home/claude/readers/r134/work")
from form import *
R_="/home/claude/readers/r134/"; rng=np.random.default_rng(0); Ls=12
def sid(x): x=np.mod(x,Ls); return ((x[...,0]*Ls+x[...,1])*Ls+x[...,2])*Ls+x[...,3]
sites=np.array(list(product(range(Ls),repeat=4))); nl=4*Ls**4
lx=np.array([x for x,a in LINK]); la=np.array([a for x,a in LINK])
plaqs={}   # all squares: (site, a<b) -> links
def coarse(x): return np.mod(np.round(np.asarray(x)/3).astype(int),4)
cnt_sq=np.zeros((Ls**4,4,4),int); 
for name,path in (("1/36",R_+"repo/tests/review134/table134.txt"),("1/34",R_+"repo/tests/review133/table133.txt"),("1/33",R_+"bound/t33.txt")):
    T=Table(path); share=np.zeros((Ls**4,4,4)); tau=np.zeros(nl); inl=np.zeros(nl,int); count=np.zeros((Ls**4,4,4),int); a=rng.normal(size=nl); tot=0.; lend=0.; m=np.zeros(nl)
    for c in product(range(4),repeat=4):
        for axis in range(4):
            # window: left block centre 3c, right block along +axis (or seen from the other side)
            perm=[axis]+[k for k in range(4) if k!=axis]; tail=perm[1:]; rng.shuffle(tail); perm=[axis]+list(tail); sg=np.array([1]+list(rng.choice([-1,1],3))); flip=rng.integers(2)
            base=3*np.array(c)
            def mp(x):
                x=np.array(x,float).copy()
                if flip: x[:,0]=3-x[:,0]
                y=np.zeros_like(x); 
                for k in range(4): y[:,perm[k]]=x[:,k]*sg[k]
                return (y+base).astype(int)
            p,q=mp(lx),mp(np.array([add(x,ax) for x,ax in LINK])); dirn=np.array([perm[k] for k in la]); step=(q-p)[np.arange(N),dirn]; start=np.where((step>0)[:,None],p,q); idx=sid(start)*4+dirn
            assert len(set(idx.tolist()))==N
            at=a[idx]*step; tau[idx]+=T.tau; inl[idx]+=1; m[idx]+=INN/8
            curl=(SG*at[RING]).sum(1); tot+=(T.sq*curl**2).sum()-(T.tau*at**2).sum(); lend+=at@T.q@at
            # square bookkeeping
            lo=np.minimum.reduce([p[RING[:,0]],q[RING[:,0]],p[RING[:,2]],q[RING[:,2]]]); d1,d2=dirn[RING[:,0]],dirn[RING[:,1]]; i,j=np.minimum(d1,d2),np.maximum(d1,d2)
            np.add.at(share,(sid(lo),i,j),T.sq); np.add.at(count,(sid(lo),i,j),1)
    S=sites; cross=lambda k:(np.mod(S[:,k],3)==1)
    ref=0.; ok=True; two=0
    A=a.reshape(Ls**4,4); nxt=lambda k:sid(S+np.eye(4,dtype=int)[k])
    for i in range(4):
        for j in range(i+1,4):
            cu=A[:,i]+A[nxt(i),j]-A[nxt(j),i]-A[:,j]; t=cross(i)&cross(j); two+=t.sum(); ref+=(cu[~t]**2).sum()
            ok&=np.allclose(share[~t,i,j],1) and (count[t,i,j]==0).all() and set(count[~t,i,j].tolist())=={1,8}
    cr=np.stack([cross(k) for k in range(4)],1).reshape(-1)
    print(name,"shares add to one, two-face squares in no window:",ok,"two-face squares per block",two/256,"windows per link: crossing",set(inl[cr].tolist()),"internal",set(inl[~cr].tolist()))
    print("   link shares: min %.2e max %.2e; m/8 adds to"%(tau.min(),tau.max()),set(np.round(m[~cr],12).tolist()),set(m[cr].tolist()),"; lending sum",lend,"; squares: windows %.6f torus %.6f"%(tot,ref-(tau*a*a).sum()))
# two-face squares: how often does a crossing link occur
occ=np.zeros(nl,int)
for i in range(4):
    for j in range(i+1,4):
        t=np.where((np.mod(sites[:,i],3)==1)&(np.mod(sites[:,j],3)==1))[0]; e=np.eye(4,dtype=int)
        for l in (t*4+i,sid(sites[t]+e[i])*4+j,sid(sites[t]+e[j])*4+i,t*4+j): np.add.at(occ,l,1)
W0=np.array([sum(1 for t in x[1:] if abs(t)==1) if CR[l] else 0 for l,(x,_) in enumerate(LINK)])
print("two-face squares through a link: torus histogram",np.bincount(occ),"window rule, 27 crossing links",np.bincount(W0[CR])," x 1024 windows")
