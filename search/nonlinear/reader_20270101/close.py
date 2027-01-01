"""second reader: the closing inequality again, formulas from my own derivation, exact rationals rounded to 40 digits (decimal, every operation rounded up).
usage: close.py constants.txt RESPONSES [own coefficient files name=FILE.npz ...] [--beta=..]"""
import sys, itertools as it
from decimal import Decimal as D, getcontext, ROUND_CEILING
getcontext().prec=40; getcontext().rounding=ROUND_CEILING                # only sums, products, quotients, roots of nonnegative numbers occur
beta=D(9**7); opts=[a for a in sys.argv[3:] if a.startswith('--')]; files=dict(a.split('=') for a in sys.argv[3:] if not a.startswith('--'))
for o in opts:
    if o.startswith('--beta='): beta=D(eval(o[7:]))
c={k:D(v)/D(10**12) for k,v in (r.split() for r in open(sys.argv[1]))}
NM='i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2'.split(); B=3000; th=D(1)/B; De=D(101)/D(100*B)
cr=lambda v:(v+1)%3-1
def lcl(x,a): return 4*(cr(x[a])==1)+sum(cr(x[j])!=0 for j in range(4) if j!=a)
def words():
    for z in it.product((-1,0,1),repeat=4):
        P=list(it.permutations([a for a in range(4) if z[a]]))
        for p in P:
            for q in P:
                x=[0]*4; out=[]
                for a,s in [(a,z[a]) for a in p]+[(0,1)]*3+[(a,-z[a]) for a in reversed(q)]:
                    lo=list(x); lo[a]-=s<0; x[a]+=s; l=(tuple(lo),a)
                    if out and out[-1]==(l,-s): out.pop()
                    else: out.append((l,s))
                yield 576//len(P)**2,out                                  # weights over 81*576
W=list(words()); DEN=81*576; cnt={}; pair={}
for w,p in W:
    n=[0]*8
    for (x,a),_ in p: n[lcl(x,a)]+=1
    cnt[tuple(n)]=cnt.get(tuple(n),0)+w
    for i,(e,s) in enumerate(p):
        for (f,t) in p[:i]: pair[e,f]=pair.get((e,f),0)+w*s*t; pair[f,e]=pair.get((f,e),0)-w*s*t
KS=[[D(0)]*8 for _ in range(8)]
for (e,f),v in pair.items(): KS[lcl(*e)][lcl(*f)]+=D(abs(v))/DEN
M8=[D(sum(w*n[i] for n,w in cnt.items()))/DEN for i in range(8)]
EP=lambda v,k:sum(D(w)*sum(a*b for a,b in zip(n,v))**k for n,w in cnt.items())/DEN
EPn=lambda v:sum(D(w)*sum(n)*sum(a*b for a,b in zip(n,v)) for n,w in cnt.items())/DEN
# squares: links of a class, squares at the face x0=1|2
def sq(x,a,b): y=list(x);y[a]+=1; z=list(x);z[b]+=1; return [(x,a),(tuple(y),b),(tuple(z),a),(x,b)]
def scl(x,a,b): return 3*((cr(x[a])==1)+(cr(x[b])==1))+sum(cr(x[j])!=0 for j in range(4) if j not in(a,b))
LK={}
for x in it.product((-1,0,1),repeat=4):
    for a in range(4):
        for b in range(a+1,4): LK[scl(x,a,b)]=sorted(lcl(*l) for l in sq(x,a,b))
facesq=[]
for x in it.product(range(-2,5),repeat=4):
    for a in range(4):
        for b in range(a+1,4):
            k=sum(ax==0 and y[0]==1 and all(abs(t)<=1 for t in y[1:]) for y,ax in sq(x,a,b))
            if k: facesq.append((scl(x,a,b),k))
assert sum(k==1 for _,k in facesq)==54 and sum(k==2 for _,k in facesq)==54
NCR=[sum(t>=4 for t in LK[k]) for k in range(9)]
def load(n):
    o={k:D(0) for k in ('VS','MW','LAM','LAMk')}; v8=lambda:[D(0)]*8; v9=lambda:[D(0)]*9; o.update(A=v8(),W=v8(),E1=v8(),E1s=v8(),E1k=v8(),SW=v9(),SF=v9(),T1={},T2={},TR={})
    if n in files:
        import numpy as np
        d=np.load(files[n]); up=D('1.0000000001')
        for k in ('VS','MW','LAM','LAMk'): o[k]=D(float(d[k]))*up
        for k in ('A','W','E1','E1s','E1k','SW'): o[k]=[D(float(t))*up for t in d[k]]
        o['SF']=[D(float(t))*up for t in d['SFmax']]
        for k in ('T1','T2','TR'): o[k]={(i,j):D(float(d[k][i,j]))*up for i in range(d[k].shape[0]) for j in range(d[k].shape[1]) if d[k][i,j]}
        return o,D(float(d['MU']))*up,D(float(d['TMAX']))*up
    for r in open(sys.argv[2]+'/'+n+'.txt'):
        p=r.split()
        if p[0] in('NAME','END','PARTS','NORM','NORM2','RESIDUAL'): continue
        v=D(int(p[-1])); u={'A':62,'E1k':62,'LAMk':62,'MU':30,'TMAX':30}.get(p[0],32); v=v/D(2**u)
        if p[0]=='TR': v=v/DEN
        if p[0]=='MU': mu=v
        elif p[0]=='TMAX': tm=v
        elif len(p)==2: o[p[0]]=v
        elif len(p)==3: o[p[0]][int(p[1])]=v
        else: o[p[0]][int(p[1]),int(p[2])]=v
    return o,mu,tm
SC=D(1)
for o_ in opts:
    if o_.startswith('--B='): SC=D(3000)/D(o_[4:]); B=D(o_[4:]); th=1/B; De=D(101)/(100*B)
def scaled(n):
    d,m,t=load(n)
    if SC==1: return d,m,t
    p={' '.join(r.split()[:-1]):D(int(r.split()[-1])) for r in open(sys.argv[2]+'/'+n+'.txt') if r.split()[0] in('PARTS','RESIDUAL')}
    one=p['PARTS first']+p['PARTS curvature']+p['PARTS multiplier']+p['PARTS gauge']; two=p['PARTS second']+p['PARTS means']; tot=sum(d['A'])*D(2**62); rest=max(tot-one-two,D(0)); f=(one*SC+two*SC*SC+rest)/tot
    d['A']=[x*f for x in d['A']]; v1=p['PARTS vfirst']/D(2**62); v2=p['PARTS vsecond']/D(2**62); d['VS']+=D('1.01')*(v1*SC+v2*SC*SC)-(v1+v2)*D('1.01'); d['LAMk']*=SC; d['E1k']=[x*SC for x in d['E1k']]
    return d,m*SC,t*SC
DAT={n:scaled(n) for n in NM}; mu=max(d[1] for d in DAT.values()); kap=max(d[2] for d in DAT.values()); DAT={n:d[0] for n,d in DAT.items()}
cl=[c[n] for n in NM[:8]]; cs=[c[n] for n in NM[8:]]; ia=c['INVALPHA']; X=c['X']; s3=D(3).sqrt(); R=D(1)/173; r=D(1)/205
def Lam(M,N):
    """bound of the force on a face for a field with sizes M on links and N on squares"""
    t=D(0)
    for k,m in facesq: t+=(N[k]+th*sum(M[i] for i in LK[k])) if m==1 else (5*De*N[k]+2*th*sum(M[i] for i in LK[k]))
    return t+mu*sum(a*b for a,b in zip(M8,M))
rl=[x.sqrt() for x in cl]; rs=[x.sqrt() for x in cs]
rF=(54+(54*c['LOOSE'])**2).sqrt()+54*(8*X+4*th)*(c['SC']+c['YF'])+Lam(rl,[D(0)]*3+rs[3:6]+[D(0)]*3); cF=rF*rF
p0=D('12')**3; p0=p0.sqrt()*D('-16.5').exp(); eL=p0/(1-p0)/(3*R/20); eS=p0/(1-p0)/(3*r/20)     # my own numbers for the edge densities
def step(v):
    M,N=v[:8],v[8:]
    P=lambda i,j:2*rl[i]*rl[j]/beta+M[i]*M[j]; PN=lambda i,k:2*rl[i]*rs[k]/beta+M[i]*N[k]
    S=[(3*x/beta+m*m).sqrt() for x,m in zip(cl,M)]; L=[(3*s3*x/beta).sqrt()+m for x,m in zip(cl,M)]; LN=[(3*s3*x/beta).sqrt()+m for x,m in zip(cs,N)]
    F0=Lam(M,N); SFc=(3*cF/beta+F0*F0).sqrt(); LFc=(3*s3*cF/beta).sqrt()+F0; PL=lambda i:2*rF*rl[i]/beta+F0*M[i]
    q2=EP(S,2)/2; q3=EP(L,3)/6; y2=ia*q2; yL=ia*EP(L,2)/2; y1=ia*R*EPn(L)/2; La=[x+(y1 if i>3 else 0) for i,x in enumerate(L)]
    mixed=(sum(a*b for a,b in zip(M8,L))+y1)*yL
    main=sum(KS[i][j]*P(i,j) for i in range(8) for j in range(8))/2
    ny=main+kap*q2+q3+mixed+2*kap*ia*(q2+q3+mixed)+kap*y2
    cro=lambda y:[D(0)]*4+[y]*4; Py=lambda y:[D(0)]*3+[5*De*y]*3+[4*y]*3; one=Lam(cro(D(1)),Py(D(1)))
    sm=lambda V,k:sum(V[t] for t in LK[k]); out=[]; f54=lambda g:sum(m*g(k) for k,m in facesq)
    for n in NM:
        o=DAT[n]; T={}
        T['feedback']=sum(a*b for a,b in zip(o['A'],M))+o['VS']*F0
        T['cubic']=sum(q*P(*k) for k,q in o['T1'].items())+sum(q*PN(*k) for k,q in o['T2'].items())
        T['cubic rest']=sum(o['SW'][k]*th*sm(S,k)**2 for k in range(9))/2+mu*sum(q*S[i]*S[j] for (i,j),q in o['TR'].items())/2
        y1p=ia*(sum(a*b for a,b in zip(o['E1'],L))+y1*o['MW'])
        T['H[z,ty\']']=sum(o['E1s'][i]*PL(i) for i in range(8))+SFc*sum(S[i]*(o['E1k'][i]+2*ia*o['E1k'][i]+ia*X*sum(M8)*o['E1'][i]) for i in range(8))+ia*LFc*(yL*o['MW']+sum(q*La[i]*La[j] for (i,j),q in o['TR'].items())/2)
        T['H[ty,w]']=o['LAM']*(main+q3+mixed)+o['LAMk']*q2+{'c':ny,'k':4*ny,'f':(2*kap+5*De)*y2}.get(n[0],0)+sum(a*b for a,b in zip(o['A'],cro(y2)))+o['VS']*Lam(cro(y2),Py(y2))
        T['rest']=one*yL*y1p
        yc=cro(yL); pc=Py(yL)
        T['rest']+=sum(q*(L[i]*yc[j]+yc[i]*L[j]) for (i,j),q in o['T1'].items())+sum(q*(yc[i]*LN[k]+L[i]*pc[k]) for (i,k),q in o['T2'].items())
        T['rest']+=sum(o['SW'][k]*(th*sm(L,k)*NCR[k]*yL+(NCR[k]*yL)**2/2) for k in range(9))+mu*(yL*sum(a*b for a,b in zip(o['E1'],L))+yL*yL*o['MW']/2)
        T['rest']+=y1p*(f54(lambda k:sm(La,k)**2)+mu*EP(La,2))/2+sum(o['SW'][k]*sm(La,k)**3 for k in range(9))/6+y1p*(f54(lambda k:sm(La,k)**3)+mu*EP(La,3))/6+mu*11*max(La)*sum(q*La[i]*La[j] for (i,j),q in o['TR'].items())/6
        T['density']=(c['BLOCKGRAD']*sum(o['W'][:4])+3*(c['INVMEAN']+ia)*(o['MW']+y1p)+X*(sum(o['W'])+27*y1p))/beta
        T['boundary']=(eL*sum(o['W'])+eS*sum(o['SF']))/beta
        out.append((sum(T.values()),T))
    return out
v=[D(0)]*17; first=step(v)
for _ in range(600):
    w=[t[0] for t in step(v)]; d=max(abs(a-b) for a,b in zip(w,v)); v=w
    if max(v)>D('0.01'): print('does not close'); sys.exit(1)
    if d<D('1e-16'): break
u=[x*D('1.005') for x in v]; w=step(u); ok=all(a[0]<=D('0.999')*b for a,b in zip(w,u))
print('root of the force constant %.4f  steps %d  closes with room: %s'%(rF,_,ok))
for n,x,f in zip(NM,u,first): s=173 if n[0] in 'ic' else 205; print('%s %.5f %.5f'%(n,x*s,f[0]*s))
ok2=all(x<=(R/15 if i<8 else r/20) for i,x in enumerate(u)); print('one fifteenth and one twentieth:',ok2)
for n in ('c3','k2'):
    t=w[NM.index(n)][1]; z=first[NM.index(n)][1]; s=173 if n=='c3' else 205; print(n,{k:round(float(x*s),5) for k,x in t.items()},'without feedback',{k:round(float(x*s),5) for k,x in z.items()})
