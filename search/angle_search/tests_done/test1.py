# how much of the first-order plaquette loss disappears when the closing rule around cubes is used (fixed state C, x, Y, Q)
import sys; sys.path.insert(0,'/home/claude/r136'); from cubes import *
import time
inv=int(sys.argv[1]); st=pickle.load(open(sys.argv[2],'rb')); its=int(sys.argv[3]); rr=.012; MB.RHO=.01
d=1/inv; x,Y,Q,H,w=[st[k] for k in 'xYQHw']; f=1-d*d/2-rr
H=sym(H); ev,V=la.eigh(H); D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); C=w@D@w; C=sym(C); C=(C+C.T)/2; C/=np.trace(C); r,ri=sq(C); Yf=np.vstack([Y,Qt(Q)])
def Aq(q):
    u=U[q]; B_=EU[q]@Yf; B_[:,u]+=(f*sum(x[c]*CSU[q][c] for c in range(ns))+x[kr[q]]*JU[q])/2; A=np.zeros((n,n)); A[u]=B_; return A-A.T
sqof={frozenset(map(int,SQI[k])):k for k in range(P)}
def act(g,k): p,s=GX[g][:2]; return sqof[frozenset(int(p[i]) for i in SQI[k])]
def sig(g,k):
    p,s=GX[g][:2]; j=act(g,k); i=SQI[k,0]; return CU[j,p[i]]*s[i]*CU[k,i]
GP=[[act(g,k) for k in range(P)] for g in range(len(GX))]
frm={}                                                             # square -> (class, g, sign)
for q,k in enumerate(reps):
    for g in range(len(GX)): frm.setdefault(GP[g][k],(q,g,sig(g,k)))
cu={frozenset(k for k,_ in f_):i for i,(_,_,f_) in enumerate(CUBES)}
def cact(g,i): return cu[frozenset(GP[g][k] for k,_ in CUBES[i][2])]
crep=[]; cfr={}; ccnt=[]
for i in range(len(CUBES)):
    if i in cfr: continue
    c=len(crep); crep.append(i); orb=set()
    for g in range(len(GX)):
        j=cact(g,i); orb.add(j); k=CUBES[i][2][0][0]; t=DF[j,GP[g][k]]*sig(g,k)*DF[i,k]; cfr.setdefault(j,(c,g,t))
    ccnt.append(len(orb))
def mv(M,g,t=1.): p,s=GX[g][:2]; o=np.zeros_like(M); o[np.ix_(p,p)]=M*(t*s[:,None]*s[None,:]); return o
stab=[]
for i in crep:
    L=[]
    for g in range(len(GX)):
        if cact(g,i)==i: k=CUBES[i][2][0][0]; L.append((g,DF[i,GP[g][k]]*sig(g,k)*DF[i,k]))
    stab.append(L)
def ps(M,c): return sum(mv(M,g,t) for g,t in stab[c])/len(stab[c])
# cost of one use of a cube: third links, deviations d (units of the angle squared)
def third(i):
    y,(a,b,c),f_=CUBES[i]; tot=0
    for (u_,v_,e) in ((a,b,c),(a,c,b),(b,c,a)):
        # face spanned by u_,v_ at y and at y+e: the connecting third link sits at the inner corner or at the outer corner of the face
        inner=[t if min(abs(y[t]-1),abs(y[t]-2))<=min(abs(y[t]+1-1),abs(y[t]+1-2)) and t==0 or (t and abs(y[t])<=abs(y[t]+1)) else None for t in (u_,v_)]
        cs=[y,sh(y,u_),sh(y,v_),sh(sh(y,u_),v_)]; dd_=[dl[AT[q_,e]] for q_ in cs]; tot+=min(dd_)+max(dd_)
    return tot
cc=[third(i) for i in crep]; print('cube classes',len(crep),'sizes',ccnt,'cost',cc,flush=True)
Ah=[r@Aq(q)@r for q in range(R_)]
nuc=lambda M:np.sqrt(np.maximum(la.eigvalsh(M.T@M),0)).sum()
base=[nuc(a) for a in Ah]; T0=sum(c*b for c,b in zip(cnt,base)); print('plaquette loss now',round(d*T0,4),[round(c*b*d,4) for c,b in zip(cnt,base)],flush=True)
fac=[[(k,s)+frm[k] for k,s in CUBES[i][2]] for i in crep]
inc=[[(DF[i,k],)+cfr[i] for i in range(len(CUBES)) if DF[i,k]] for k in reps]
wt=[c*z*1.01*d for c,z in zip(ccnt,cc)]
def fullA(Bh): return [Ah[q]+sum(s*mv(Bh[c],g,t) for s,c,g,t in inc[q]) for q in range(R_)]
def smooth(M,eps): e,V=la.eigh(M.T@M,driver='evd'); s=np.sqrt(np.maximum(e,0)+eps*eps); return s.sum(),M@((V/s)@V.T),np.sqrt(np.maximum(e,0)).sum()
Bh=[np.zeros((n,n)) for _ in crep]; Z=[b.copy() for b in Bh]; tk=1; eps=float(sys.argv[4])*max(base)/n; t0=time.time(); best=9
for it in range(its):
    A_=fullA(Z); G=[smooth(a,eps) for a in A_]; val=sum(c*g[2] for c,g in zip(cnt,G)); gr=[]; pen=0
    for c in range(len(crep)):
        gg=sum(s*mv(G[q][1],g,t) for k,s,q,g,t in fac[c])*1.0
        if wt[c]: h=smooth(Z[c],eps); pen+=wt[c]*h[2]; gg=gg+wt[c]/ccnt[c]*h[1]
        gr.append(ps(gg,c))
    L=13/eps; new=[Z[c]-gr[c]/L for c in range(len(crep))]; t1=(1+(1+4*tk*tk)**.5)/2; Z=[b+(tk-1)/t1*(b-a) for a,b in zip(Bh,new)]; Bh=new; tk=t1; best=min(best,d*(val+pen))
    if it%10==0 or it==its-1: print(it,'loss with cubes',round(d*val,4),'cost of the cubes',round(d*pen,4),'sum',round(d*(val+pen),4),round(time.time()-t0),flush=True)
print('BEST',best); pickle.dump([ri@b@ri for b in Bh],open('/home/claude/r136/B_%d.pkl'%inv,'wb'))
