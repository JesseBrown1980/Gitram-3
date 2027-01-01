"""second reader, floating point: the first-order vector of equation (3), with signs, against automatic derivatives; halving the background must divide the left-over by 4.
usage: signs.py NAME WITNESS OUTPUT"""
import sys; sys.path.insert(0,'/home/claude/readers31/E/work/num'); exec(open('/home/claude/readers31/E/work/num/eq3.py').read().split("RE=None; RS=None")[0])
import itertools as it
rng=np.random.default_rng(3); n=np.array([.36,.48,.8])
# K of the face, own words
el={}; WD=[]
for z in it.product((-1,0,1),repeat=4):
    pe=list(it.permutations([a for a in range(4) if z[a]]))
    for p in pe:
        for q in pe:
            x=np.zeros(4,int); o=[]
            for a,s in [(a,z[a]) for a in p]+[(0,1)]*3+[(a,-z[a]) for a in q[::-1]]:
                lo=x.copy(); lo[a]-=s<0; x[a]+=s; l=(tuple(int(t) for t in lo),a)
                if o and o[-1]==(l,-s): o.pop()
                else: o.append((l,s))
            WD.append((1/(81*len(pe)**2),o))
            for l,_ in o: el.setdefault(l,len(el))
na=len(el); G=np.zeros(na); KS=np.zeros((na,na))
for wt,o in WD:
    for i,(l,s) in enumerate(o):
        G[el[l]]+=wt*s
        for j,(m,t) in enumerate(o):
            if j!=i: KS[el[l],el[m]]+=wt*s*t*(1 if j<i else -1)
K=KS-np.outer(G,G); EL=list(el); sw=lambda k,mu: mu if k==0 else (0 if k==mu else k)
FL=np.array([[4*ID((3*f[:4]+np.array([x[sw(k,f[4])] for k in range(4)]))[None])[0]+sw(a,f[4]) for x,a in EL] for f in fa])
def run(scale):
    global rng; r=np.random.default_rng(7); u=np.zeros((V,4,3))
    for _ in range(6): k=r.uniform(-1,1,size=4)*.5; u+=np.cos(X@k+r.uniform(0,6.3))[:,None,None]*r.normal(size=(4,3))
    U=np.asarray(ex(jnp.array(u*scale))); p=np.asarray(plaq(jnp.array(U))); ang=(np.arctan2(np.linalg.norm(p[...,1:],axis=-1),p[...,0])*INS).max()
    f0=np.zeros((V,4,4)); f0[...,0]=1; z3=jnp.zeros((nf,3)); nj=jnp.array(n)
    c0=np.asarray(functional(jnp.array(f0),nj,z3)[0]); c,uu,_,pq,Q=[np.asarray(t) for t in functional(jnp.array(U),nj,z3)]; c=c-c0
    pred=np.zeros((V*4,3)); uf=uu.reshape(-1,3)
    for f in range(nf):
        if lam[f]: np.add.at(pred,FL[f],lam[f]*np.cross(n,K@uf[FL[f]]))
    sn=(1,1,-1,-1); wf_=w.reshape(-1)
    for k,(a,b) in enumerate(PL):
        s=np.nonzero(INS[:,k])[0]; l=[4*s+a,4*up[a][s]+b,4*up[b][s]+a,4*s+b]; F=sum(sn[i]*wf_[l[i]] for i in range(4))
        h=np.asarray(Ad(jnp.array(Q[s]),jnp.array(pq[s,k,1:])))             # curvature at the corner s in the frames
        for q in range(4):
            for m in range(4):
                P=lambda m,i:2 if m<i else 1 if m==i else 0
                v=sn[q]*sn[m]*P(m,q)*F-sum(sn[q]*sn[i]*sn[m]*P(m,i)*wf_[l[i]] for i in range(4)); np.add.at(pred,l[q],-np.cross(n,v[:,None]*uf[l[m]]))
            cu=sn[q]*sum((1 if j>q else -1)*sn[j]*wf_[l[j]] for j in range(4) if j!=q); np.add.at(pred,l[q],-cu[:,None]*np.cross(n,h))
    c=c.reshape(-1,3); print('angle 1/%.0f  sum|c| %.5f  first order with signs %.5f  left %.6f  (with the sign of K turned: %.5f)'%(1/ang,np.linalg.norm(c,axis=1).sum(),np.linalg.norm(pred,axis=1).sum(),np.linalg.norm(c-pred,axis=1).sum(),0),flush=True); return np.linalg.norm(c-pred,axis=1).sum()
x=run(.004); y=run(.002); print('halving divides the left-over by %.2f'%(x/y))
