"""own evaluation of the constants of sections 4 and 5 (numpy), written from my own derivation"""
import numpy as np, itertools as it, sys
from math import sqrt, asin
def words():
    out=[]
    for z in it.product((-1,0,1),repeat=4):
        P=list(it.permutations([a for a in range(4) if z[a]]))
        for l in P:
            for r in P:
                w=[]; x=np.zeros(4,int)
                steps=[(a,z[a]) for a in l]+[(0,1)]*3+[(a,-z[a]) for a in r[::-1]]
                for a,s in steps:
                    y=x.copy(); y[a]+=s
                    k=(tuple(np.minimum(x,y)),a)
                    if w and w[-1]==(k,-s): w.pop()
                    else: w.append((k,s))
                    x=y
                out.append((1/(81*len(P)**2),w))
    return out
W=words(); EP=sum(p*len(w) for p,w in W); EP2=sum(p*len(w)**2 for p,w in W)
m={};n={}
for p,w in W:
    for k,_ in w: m[k]=m.get(k,0)+p; n[k]=n.get(k,0)+p*len(w)
# block links, 8 faces
S=list(it.product((-1,0,1),repeat=4)); sites=[s for s in S if any(s)]; ix={s:i for i,s in enumerate(sites)}
L=[(s,a) for s in S for a in range(4) if s[a]<1]
def mv(s,a,k=1): s=list(s); s[a]+=k; return tuple(s)
NB=np.zeros((8,216)); MB=np.zeros((8,216))
for f in range(8):
    ax,side=divmod(f,2)
    for i,(s,b) in enumerate(L):
        t=list(s); t[0],t[ax]=t[ax],t[0]
        c={0:ax,ax:0}.get(b,b) if ax else b
        if side: t[0]+=3
        NB[f,i]=n.get((tuple(t),c),0); MB[f,i]=m.get((tuple(t),c),0)
nb=NB.sum(0); mb=MB.sum(0)
cr=[k for k in m if k[1]==0 and k[0][0]==1]; assert len(cr)==27
mc=max(m[k] for k in cr); nc=max(n[k] for k in cr); Nc=sqrt(sum(n[k]**2 for k in cr))
B=np.zeros((216,80)); PO=np.zeros((216,80)); far=np.zeros(216,int)
for i,(s,a) in enumerate(L):
    e=mv(s,a); far[i]=max(sum(map(abs,s)),sum(map(abs,e)))
    for v,sg in ((s,-1),(e,1)):
        if v in ix: B[i,ix[v]]=sg; PO[i,ix[v]]=1
G=np.linalg.inv(B.T@B); K=np.abs(G@B.T); lam0=np.linalg.eigvalsh(B.T@B)[0]
shell=np.array([sum(map(abs,s)) for s in sites])
# deviations for the multiplier sums
T3=list(it.product((-1,0,1),repeat=3))
dev=lambda x,a: .5*sum(abs(x[j]-(1.5 if j==0 else 0)) for j in range(4) if j!=a)
SA=SB=SP=0
for t in T3:
    for j in (1,2,3):
        if t[j-1]<1:
            A=(1,)+t; C=mv(A,j); SA+=dev(A,0)+dev(C,0); SB+=dev(A,j)+dev(mv(A,0),j); SP+=dev(A,0)*dev(C,0)
hs=0
for p,w in W:
    d=0
    for k,_ in w:
        if k[1]==0 and k[0][0]==1: d+=dev(*k)/2; break
        d+=dev(*k)
    hs+=p*d*d
SET={'R134':dict(inv=36,mub=None,m=12769/1080000,s=1/400,Xa=1/1000,X=1/1100,bg=43,ci=1/100,cc=1/1000,b0=1e6),
'T72':dict(inv=72,room=1.12,m=0,s=.0925,Xa=1/340,X=1/410,bg=480,ci=1/8,cc=1/15,b0=1e5),
'T60':dict(inv=60,room=1.10,m=0,s=.0813,Xa=1/360,X=1/435,bg=180,ci=1/10,cc=1/20,b0=1e5),
'T48':dict(inv=48,room=1.10,m=0,s=.0588,Xa=1/400,X=1/480,bg=93,ci=1/20,cc=1/40,b0=1e5)}
def run(q,verbose=True):
    d=1/q['inv']; D=1.01*d; e=hs*D*D; qq=2*e/(2-3*e); Lam=2*e+2*e*qq+qq*qq/2
    lem=54*d+SB*d*D+SP/2*d*D*D; mus=lem/(1-Lam); allow=(54*d+72*d*d)/(1-7225/72*d*d) if q.get('room') is None else mus*q['room']
    X=q['Xa']; al=1-Lam-EP*X; D1=4*((SA+SB)*D+54*d); muW=(lem+D1*X)/al; M1=(216+D1+mus*EP)/al
    lift=q['X']+EP2*X*q['X']/al
    ga=(24+mus*nb+M1*mb)*X*(1+X*X); gc=(24+mus*nc+M1*mc)*X*(1+X*X)
    Ce=2*((250/249)*(2*far-1)+1)/sqrt(3.998)+1; Eb=(250/249)*d*(far-1)/2
    KE=(K*Eb)@PO; rad=max(abs(np.linalg.eigvals(KE))); Om=np.linalg.solve(np.eye(80)-KE,K*Ce); nOm=np.linalg.norm(Om,2)
    si=q['m']+8*q['s']; sc=q['s']; R=PO@Om*X
    A=(2*si+2*ga)[:,None]*R; A=(A+A.T)/2+R.T@((3*ga)[:,None]*R)+np.diag(.7*X*ga); lam=np.linalg.eigvalsh(A)[-1]
    Oj=np.linalg.norm(np.sqrt(shell)[:,None]*Om,2); Ni=sqrt(2)*np.linalg.norm(NB,2)
    pi=sqrt(27)*X/al*Ni; pc=sqrt(27)*X/al*Nc
    qi=si*(1-2*X*X)-lam-6*gc*X*X*Oj**2; qc=sc*(1-2*X*X)-.7*X*gc; cross=(2*sc+2*gc)*sqrt(2)*X*Oj
    k=q['cc']/(1-pc)**2; aa=qi-q['ci']-k*pi*pi; bb=qc-k; off=cross/2+k*pi
    KP=K@PO; inj=max(abs(np.linalg.eigvals(KE+18*X*KP)))
    op=np.linalg.norm(KE,2)+1.1*X*np.linalg.norm(KP,2); nD=1/sqrt(lam0)/(1-op); ap2=(1+sqrt(pi*pi+pc*pc))**2; nm=nb.max()
    J=dict(block=nD**2*4.4+nD*2*sqrt(2)*(4/6)*1.1,face=3*nm*((1+1/al)/al+1/al**2)*ap2,link=27*X*nm/al*ap2,mean=3*(1+1/al)*nm*ap2/(1-2*e))
    KJ=sum(J.values())
    out=dict(Lam=Lam,mus=mus,allow=allow,muW=muW,M1=M1,al=al,lift=lift,liftmax=X,ang=1/q['bg']+4*X,angmax=d,rad=rad,Om=nOm,gmax=ga.max()/X,gc=gc/X,lam=lam,si=si,Ni=Ni,Nc=Nc,Oj=Oj,qi=qi,qc=qc,cross=cross,pi=pi,pc=pc,aa=aa,bb=bb,off=off,det=aa*bb-off*off,inj=inj,op=op,**J,KJ=KJ,
      beta_c=q['b0']*q['cc']*.25,beta_i=q['b0']*q['ci']*.1)
    ok=muW<=allow and lift<=X and out['ang']<=d*(1+1e-12) and aa>0 and bb>0 and out['det']>=0 and inj<1 and op<1
    return ok,out
if __name__=='__main__':
    print('E|P| %.6f EP2 %.6f sums %g %g %g hs %.8f (1057/54=%.8f) lam0 %.8f'%(EP,EP2,SA,SB,SP,hs,1057/54,lam0))
    for t,q in SET.items():
        ok,o=run(q); print('\n==',t,'OK' if ok else 'FAILS'); print('  '.join('%s=%.7g'%kv for kv in o.items()))
        # how far could X go with the same certificate
        lo,hi=q['Xa'],q['Xa']*3
        def test(X):
            r=dict(q,Xa=X); a=1-0
            o_=run(r)[1]; r['X']=X/(1+EP2*X/o_['al']); return run(r)
        for nm_,cond in (('all but the angle',lambda o:o['muW']<=o['allow'] and o['aa']>0 and o['bb']>0 and o['det']>=0),('multiplier',lambda o:o['muW']<=o['allow']),('form',lambda o:o['aa']>0 and o['bb']>0 and o['det']>=0)):
            a,b=q['Xa'],q['Xa']*4
            for _ in range(40):
                c=(a+b)/2
                if cond(test(c)[1]): a=c
                else: b=c
            print('   largest Xa allowed by',nm_,': 1/%.1f'%(1/a))
