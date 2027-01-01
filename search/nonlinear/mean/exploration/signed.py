# exploration: all first-order effects of the background with their signs, as chains of plaquettes
import numpy as np, scipy.sparse as sp, sys, time
sys.path.insert(0,'/tmp/mean'); from flux import link_chain
import words as Wd
nm=sys.argv[1]; x0=np.array([int(t) for t in sys.argv[2:6]]); RAD=int(sys.argv[6]) if len(sys.argv)>6 else 7
raw=np.fromfile('/tmp/mean/%s.bin'%nm,dtype=np.int64); hd=raw[:16]; V,nf=int(hd[0]),int(hd[1]); n=hd[2:6]; off=hd[6:10]; w=raw[16:16+4*V]/2.0**40; lam=raw[16+4*V:16+4*V+nf]/2.0**40; fa=raw[16+4*V+nf:].reshape(nf,6)
st=np.array([n[1]*n[2]*n[3],n[2]*n[3],n[3],1]); X=np.array(np.unravel_index(np.arange(V),tuple(n))).T+off; site=lambda x:int((np.array(x)-off)@st)
cls=Wd.lc
# window data
E=[];K0={}
for (e,f),v in Wd.ks.items(): K0[e,f]=v
Eidx={}
for y in __import__('itertools').product(range(-1,5),(-1,0,1),(-1,0,1),(-1,0,1)):
    for a in range(4):
        if y[a]+1>(1 if a else 4): continue
        Eidx[y,a]=len(E); E.append((y,a))
G0=np.zeros(459)
for wt,p in Wd.words():
    for e,s in p: G0[Eidx[e]]+=wt*s
KS=np.zeros((459,459))
for (e,f),v in K0.items(): KS[Eidx[e],Eidx[f]]=v
K=KS-np.outer(G0,G0)
Ey=np.array([e[0] for e in E]); Ea=np.array([e[1] for e in E])
def flinks(c,mu):
    p=[mu if k==0 else (0 if k==mu else k) for k in range(4)]; Y=np.zeros((459,4),int)
    for k in range(4): Y[:,p[k]]=Ey[:,k]
    Y+=3*np.array(c); return 4*((Y-off)@st)+np.array([p[a] for a in Ea])
FL=np.array([flinks(f[:4],f[4]) for f in fa])
# T: chains, cached by relative position; plaquette index = 6*site+k
PL={(0,1):0,(0,2):1,(0,3):2,(1,2):3,(1,3):4,(2,3):5}; cache={}
def chain(l):
    s,a=divmod(int(l),4); d=tuple(int(t) for t in X[s]-x0); k=(d,a)
    if k not in cache:
        c=link_chain(d,a); cache[k]=(np.array([6*int(np.array(p[0])@st)+PL[p[1],p[2]] for p in c],dtype=np.int64),np.array(list(c.values())))
    return cache[k]
base=6*site(x0)
def Tmat(links):
    r=[];c=[];v=[]
    for i,l in enumerate(links):
        a,b=chain(l); r.append(np.full(len(a),i)); c.append(a+base); v.append(b)
    r=np.concatenate(r);c=np.concatenate(c);v=np.concatenate(v); u,inv=np.unique(c,return_inverse=True); return sp.csr_matrix((v,(r,inv)),shape=(len(links),len(u))),u
H=np.stack([.5*sum(abs(X[:,j]-x0[j]) for j in range(4) if j!=a) for a in range(4)],1).ravel()
sg=(1,1,-1,-1)
from collections import defaultdict
faces_of=defaultdict(list)
for f in range(nf):
    b=tuple(fa[f][:4]); m=fa[f][4]; t=list(b); t[m]+=1; faces_of[b].append(f); faces_of[tuple(t)].append(f)
def sqrow(k):
    """first-order coefficient (u_j x m_k).n of the squares at link k: dict j -> value, dict plaquette -> value (curvature)"""
    s,a=divmod(k,4); cj=defaultdict(float); cp=defaultdict(float)
    for b in range(4):
        if b==a: continue
        for sh in (0,1):
            s0=s-sh*st[b]; A,Bb=min(a,b),max(a,b); L=(4*s0+A,4*(s0+st[A])+Bb,4*(s0+st[Bb])+A,4*s0+Bb); W=[w[l] for l in L]; F=W[0]+W[1]-W[2]-W[3]
            q=L.index(k); 
            # cut at corner s0: order 0,1,2,3 ; pos_i = sum_{j<i} s_j u_j + s_i u_i/2
            sig=lambda i,j:(sg[j] if j<i else .5*sg[i] if j==i else 0)
            for j in range(4):
                v=2*(sg[q]*sig(q,j)*F-sg[q]*sum(sg[i]*sig(i,j)*W[i] for i in range(4)))
                cj[L[j]]+=v
            cp[6*s0+PL[A,Bb]]+=sg[q]*(sum(sg[j]*W[j] for j in range(q+1,4))-sum(sg[j]*W[j] for j in range(q)))
    return cj,cp
def run(theta):
    tot=np.zeros(8); old=np.zeros(8); parts=np.zeros((3,8)); hs=np.zeros(8)
    blocks=[b for b in faces_of if all(abs(3*b[j]-x0[j])<=RAD for j in range(4))]
    for b in blocks:
        ks=[]
        for o in __import__('itertools').product((-1,0,1),repeat=4):
            s=site([3*b[j]+o[j] for j in range(4)])
            for a in range(4): ks.append(4*s+a)
        ks=np.array(ks); pos={int(k):i for i,k in enumerate(ks)}; C=defaultdict(lambda:np.zeros(len(ks))); P=defaultdict(lambda:np.zeros(len(ks)))
        fs=set(faces_of[b]); JL=np.unique(np.concatenate([FL[f] for f in fs])) if fs else np.array([],int); allj=set(JL.tolist()); rows=[]
        for i,k in enumerate(ks):
            cj,cp=sqrow(int(k)); rows.append((cj,cp)); allj|=set(int(t) for t in cj)
        allj=np.array(sorted(allj)); at={int(l):i for i,l in enumerate(allj)}; Cs=np.zeros((len(ks),len(allj))); Cm=np.zeros_like(Cs)
        for i,(cj,cp) in enumerate(rows):
            for l,v in cj.items(): Cs[i,at[int(l)]]+=v
        for f in fs:
            if lam[f]==0: continue
            jj=np.array([at[int(l)] for l in FL[f]]); own=[(e,pos[int(l)]) for e,l in enumerate(FL[f]) if int(l) in pos]
            for e,i in own: Cm[i,jj]+=-lam[f]*K[e]
        T,u=Tmat(allj); up={int(p):i for i,p in enumerate(u)}
        extra=[(i,p,v) for i,(cj,cp) in enumerate(rows) for p,v in cp.items()]
        Cv=np.zeros((len(ks),len(u))); far=np.zeros(len(ks))
        for i,p,v in extra:
            if int(p) in up: Cv[i,up[int(p)]]+=v
            else: far[i]+=abs(v)
        D1=(T.T@Cs.T).T+Cv; D2=(T.T@Cm.T).T; hh=H[allj]
        c=np.array([cls((tuple(int(t) for t in X[k//4]),int(k%4))) for k in ks])
        for q in range(8):
            z=c==q; parts[0,q]+=abs(D1[z]).sum()+far[z].sum(); parts[1,q]+=abs(D2[z]).sum(); tot[q]+=abs(D1[z]+D2[z]).sum()+far[z].sum(); hs[q]+=(abs(Cs[z]+Cm[z])@hh).sum()+abs(Cv[z]).sum()
    # violation of the mean conditions by the carried response
    e1=e2=e3=0
    for f in range(nf):
        wf=w[FL[f]]; 
        if not wf.any(): continue
        z=wf@K; e2+=abs(z)@H[FL[f]]; e3+=abs(wf)@(abs(K)@H[FL[f]])
        if max(abs(3*fa[f][j]-x0[j]) for j in range(4))<=RAD+2: T,u=Tmat(FL[f]); e1+=abs(T.T@z).sum()
    print(nm,'links in range',len(blocks),'blocks; totals times theta at 1/%g'%(1/theta)); 
    print('  squares (chains) %.3f  means (chains) %.3f  together with signs %.3f  | signs, but sup of heights %.3f'%(parts[0].sum()*theta,parts[1].sum()*theta,tot.sum()*theta,hs.sum()*theta),'by class',np.round(tot*theta,3))
    print('  violation: chains %.4f, signs with heights %.4f, absolute values %.4f'%(e1*theta,e2*theta,e3*theta),flush=True)
t=time.time(); run(1/2000); print('%.0fs'%(time.time()-t))
