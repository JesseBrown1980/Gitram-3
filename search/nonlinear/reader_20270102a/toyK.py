# Floating point, exact enumeration. A chain of L spins; values -a,0,a (the "small set K") or -b,b ("defects", rare). Nearest-neighbour energy.
# The structure of Draft 10 is copied: defects joined at distance <=J, values frozen within distance 1 of a cluster (range of a term is 1 here),
# law of the clusters with values w(Gamma), lambda, rho, A, Phi, Psi; then every step of section 5 is compared with exact sums.
import numpy as np, sys
from collections import defaultdict
def model(L,beta,mass,cost,a=0.5,b=2.0,J=3,seed=0,verbose=True,x=0,ys=None,asym=0.0):
    rng=np.random.default_rng(seed)
    vals=np.array([-a,0,a,b]); isd=np.array([0,0,0,1],bool); V=len(vals)
    n=V**L; st=np.zeros((n,L),np.int8); k=np.arange(n)
    for i in range(L): st[:,i]=k%V; k//=V
    ph=vals[st]; E=beta*((ph[:,1:]-ph[:,:-1])**2).sum(1)/2+mass*(ph**2).sum(1)/2+cost*isd[st].sum(1)+asym*ph.sum(1)
    w=np.exp(-E); w/=w.sum()
    d=isd[st]; fro=d.copy(); fro[:,1:]|=d[:,:-1]; fro[:,:-1]|=d[:,1:]
    key=((st+1)*fro*(6**np.arange(L))[None,:]).sum(1)
    uk,inv=np.unique(key,return_inverse=True)
    W=np.bincount(inv,w)
    obs=lambda i:np.sign(ph[:,i])+0.3*isd[st][:,i]*(ph[:,i]>0)
    def mk(i): f=obs(i); return f/np.abs(f).max()
    f=mk(x); F=np.bincount(inv,w*f)/W
    # decode clusters
    idx={int(u):j for j,u in enumerate(uk)}
    def clusters(u):
        s=[]; 
        for i in range(L): s.append(u%6); u//=6
        D=[i for i in range(L) if s[i]>=4]; cl=[]
        for i in D:
            if cl and i-cl[-1][-1]<=J: cl[-1].append(i)
            else: cl.append([i])
        out=[]
        for c in cl:
            kk=sum(s[i]*6**i for i in range(L) if s[i] and min(abs(i-j) for j in c)<=1); out.append((tuple(c),kk))
        assert sum(k for _,k in out)==sum(s[i]*6**i for i in range(L))
        return out
    CL=[clusters(int(u)) for u in uk]
    # lambda(gh|G) = W[G+gh]/W[G]
    lam=defaultdict(dict)   # lam[G][(gamma,key)]
    hered=True
    for j,cl in enumerate(CL):
        for g,kk in cl:
            G=int(uk[j])-kk
            if G not in idx: hered=False; continue
            lam[G][(g,kk)]=W[j]/W[idx[G]]
    kinds=sorted({g for cl in CL for g,_ in cl}); ki={g:i for i,g in enumerate(kinds)}
    rho=np.zeros(len(kinds)); A=np.zeros((len(kinds),)*2)
    sums={}
    for G,dct in lam.items():
        s=np.zeros(len(kinds))
        for (g,kk),l in dct.items(): s[ki[g]]+=l
        rho=np.maximum(rho,s); sums[G]=s
    ratio_dep=defaultdict(lambda:[9e9,-9e9]); quot=defaultdict(float)
    for G,dct in lam.items():
        for (g,kk),l in dct.items():
            G1=G+kk; d1=lam.get(G1,{}); diff=np.zeros(len(kinds))
            for (g2,k2),l2 in dct.items():
                l3=d1.get((g2,k2),0.0); diff[ki[g2]]+=abs(l3-l2)
                if l3>0:
                    dist=min(abs(i-j) for i in g for j in g2); q=abs(np.log(l3/l2)); quot[dist]=max(quot[dist],q)
            A[ki[g]]=np.maximum(A[ki[g]],diff)
    def supD(F):
        s=np.zeros(len(kinds))
        for G,dct in lam.items():
            for (g,kk),l in dct.items(): s[ki[g]]=max(s[ki[g]],abs(F[idx[G+kk]]-F[idx[G]]))
        return s
    sF=supD(F); spec=max(abs(np.linalg.eigvals(A)))
    U=np.linalg.solve(np.eye(len(kinds))-A,sF) if spec<1 else None
    infl=defaultdict(float)
    for g in kinds: infl[min(abs(i-x) for i in g)]=max(infl[min(abs(i-x) for i in g)],sF[ki[g]])
    if verbose:
        print("L",L,"beta",beta,"cost",cost,"clusters with values",len(uk),"kinds",len(kinds),"hereditary",hered,"P(0 defect)",w[d[:,0]].sum(),"spectral radius of A %.3g"%spec)
        print("  sup|log quotient| by distance",{k:float("%.3g"%v) for k,v in sorted(quot.items())})
        print("  sup|D Phi| by distance",{k:float("%.3g"%v) for k,v in sorted(infl.items())})
    rows=[]
    for y in (ys or range(1,L)):
        g=mk(y); Gg=np.bincount(inv,w*g)/W; FG=np.bincount(inv,w*f*g)/W
        cov=(w*f*g).sum()-(w*f).sum()*(w*g).sum()
        first=(W*(FG-F*Gg)).sum(); supfirst=np.abs(FG-F*Gg).max(); second=(W*F*Gg).sum()-(W*F).sum()*(W*Gg).sum()
        bound=(rho*supD(Gg)*U).sum() if U is not None else np.nan
        assert abs(first+second-cov)<1e-12
        rows.append((y,cov,first,supfirst,second,bound,abs(second)/bound))
        if verbose: print("  y=%d cov %.3e = mean cov given clusters %.3e (sup %.3e) + cov of means %.3e; Lemma 4 bound %.3e, quotient %.3g"%rows[-1])
    return rows
if __name__=="__main__":
    model(8,1.0,0.6,6.0)
    model(8,3.0,0.2,9.0)
    model(8,1.0,0.3,3.0)
    model(8,1.0,0.6,6.0,J=5)
    worst=0
    for s in range(10):
        r=np.random.default_rng(100+s)
        rows=model(7,r.uniform(.2,4),r.uniform(0,1),r.uniform(2,8),a=r.uniform(.2,1),b=r.uniform(1.2,3),verbose=False,asym=r.uniform(-.3,.3))
        q=[t[-1] for t in rows if t[-1]==t[-1]]
        if q: worst=max(worst,max(q))
    print("10 random chains: largest |cov of means| / bound of Lemma 4:",worst)
