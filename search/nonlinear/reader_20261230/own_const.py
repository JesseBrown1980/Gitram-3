"""Own recomputation of every constant of DRAFT-2 (combinatorics exact, matrices in floating point). No code shared with check_radius.py"""
from fractions import Fraction as F
from itertools import product, permutations
import numpy as np
import math
H=(-1,0,1)
# words through displaced positions, as lists of (site, axis, sign) ; explicit repeated cancellation
def walk(start,steps):
    x=list(start); out=[]
    for a,s in steps:
        if s>0: out.append((tuple(x),a,1)); x[a]+=1
        else: x[a]-=1; out.append((tuple(x),a,-1))
    return out,tuple(x)
def reduce(w):
    ch=True
    while ch:
        ch=False
        for i in range(len(w)-1):
            if w[i][:2]==w[i+1][:2] and w[i][2]==-w[i+1][2]:
                w=w[:i]+w[i+2:]; ch=True; break
    return w
W=[]
for z in product(H,repeat=4):
    sup=[a for a in range(4) if z[a]]
    P=list(permutations(sup)); wt=F(1,81*len(P)**2)
    for l in P:
        c1=[(a,z[a]) for a in l]
        for r in P:
            c2=[(a,z[a]) for a in r]                     # connector centre->displaced in the target block, to be inverted
            st=c1+[(0,1)]*3+[(a,-s) for a,s in c2[::-1]]
            w,e=walk((0,)*4,st); assert e==(3,0,0,0)
            W.append((wt,reduce(w)))
print('words',len(W),'weight',sum(w for w,_ in W))
E1=sum(w*len(p) for w,p in W); E2=sum(w*len(p)**2 for w,p in W)
print('E|P| =',E1,float(E1),' E|P|^2 =',E2,float(E2))
rep=sum(len({q[:2] for q in p})!=len(p) for _,p in W); print('reduced words passing some link twice:',rep)
print('crossing counts',{sum(1 for x,a,s in p if a==0 and x[0]==1) for _,p in W},'signs',{s for _,p in W for x,a,s in p if a==0 and x[0]==1})
m={};n={}
for w,p in W:
    for x,a,s in p: m[x,a]=m.get((x,a),0)+w; n[x,a]=n.get((x,a),0)+w*len(p)
assert sum(m.values())==E1 and sum(n.values())==E2
# deviations
def dev(x,a):
    mid=(F(3,2),0,0,0); return F(1,2)*sum(abs(x[j]-mid[j]) for j in range(4) if j!=a)
for side in (0,1):
    t=0
    for w,p in W:
        k=[i for i,(x,a,s) in enumerate(p) if a==0 and x[0]==1][0]
        q=p[:k] if side==0 else p[k+1:]
        t+=w*(sum((dev(x,a) for x,a,s in q),F(0))+dev(*p[k][:2])/2)**2
    print('E D^2 half',side,t)
one=two=0; Sac=Sb=Smin=Sprod=F(0); 
# squares on the covering lattice having crossing links
cross={((1,)+t,0) for t in product(H,repeat=3)}
sq=set()
for (x,a) in cross:
    for j in (1,2,3):
        for s in (0,-1):
            y=list(x); y[j]+=s; sq.add((tuple(y),j))
for (y,j) in sq:
    A=(y,0); yy=list(y); yy[j]+=1; C=(tuple(yy),0)
    c=(A in cross)+(C in cross)
    if c==1: one+=1
    else:
        two+=1; Sac+=dev(*A)+dev(*C); B1=(y,j); y2=list(y); y2[0]+=1; B2=(tuple(y2),j)
        Sb+=dev(*B1)+dev(*B2); Smin+=2*min(dev(*B1),dev(*B2)); Sprod+=dev(*A)*dev(*C)
print('squares with one crossing link',one,'with two',two,'sums',Sac,Sb,Smin,Sprod)
# block data: internal links of a block, all eight faces, by brute force translation of the symmetric image
sites=[v for v in product(H,repeat=4) if any(v)]; ix={v:i for i,v in enumerate(sites)}
L=[]
for v in product(H,repeat=4):
    for a in range(4):
        if v[a]<1: L.append((v,a))
lx={l:i for i,l in enumerate(L)}
mb=[F(0)]*216; nb=[F(0)]*216; NB=np.zeros((8,216))
for mu in range(4):
    sw=lambda k: mu if k==0 else (0 if k==mu else k)
    for (x,a),val in m.items():
        if a==0 and x[0]==1: continue
        y=[0]*4
        for k in range(4): y[sw(k)]=x[k]
        b=sw(a)
        side=0
        if x[0]>1: y[mu]-=3; side=1
        i=lx[tuple(y),b]; mb[i]+=val; nb[i]+=n[x,a]; NB[2*mu+side,i]+=float(n[x,a])
mc=[m[l] for l in m if l[1]==0 and l[0][0]==1]; nc=[n[l] for l in n if l[1]==0 and l[0][0]==1]
shell=lambda v:sum(map(abs,v))
def ends(l):
    v,a=l; w=list(v); w[a]+=1; return v,tuple(w)
far=np.array([max(map(shell,ends(l))) for l in L])
for j in range(1,5): print('shell',j,'max m',max(mb[i] for i in range(216) if far[i]==j),'max n',float(max(nb[i] for i in range(216) if far[i]==j)))
print('crossing m',set(mc),'max n',float(max(nc)))
d=1/36; D=1.01*d; e=float(F(1057,54))*D*D; x=1-e; q=2*e/(2*x-e); Lam=2*e+(1-x+e)*q+q*q/2
lem=54*d+99*d*D+24*d*D*D; mu0=lem/(1-Lam); mubar=(54*d+72*d*d)/(1-7225/72*d*d)
D1=4*(198*D+54*d); nu=float(E1); X=1e-3; al=1-Lam-nu*X
M1=(216+D1+mu0*nu)/al; muW=(lem+D1*X)/al
print('Lam',Lam,'mu0',mu0,'mubar',mubar,'muW',muW,'M1',M1,'D1',D1,'alpha',al)
B=np.zeros((216,80))
for i,l in enumerate(L):
    v,w=ends(l)
    if any(v): B[i,ix[v]]+=1
    if any(w): B[i,ix[w]]-=1
ev=np.linalg.eigvalsh(B.T@B); print('lowest eigenvalue B*B',ev[0],ev[1])
K=np.linalg.solve(B.T@B,B.T); aK=abs(K); aB=abs(B)
Eb=d*250/249*(far-1)/2; Ce=2*((250/249)*(2*far-1)+1)/math.sqrt(3.998)+1
KE=aK@(Eb[:,None]*aB); KC=aK*Ce[None,:]; KP=aK@aB
rho=lambda M:max(abs(np.linalg.eigvals(M)))
print('rho KE',rho(KE),'rho KP',rho(KP),'rho(KE)+.018rho(KP)',rho(KE)+.018*rho(KP),' rho(KE+.018KP)',rho(KE+.018*KP),'norms',np.linalg.norm(KE,2),np.linalg.norm(KP,2))
Om=np.linalg.solve(np.eye(80)-KE,KC); print('|Omega|',np.linalg.norm(Om,2))
si=12769/1080000+8/400; sc=1/400
mbf=np.array(mb,float); nbf=np.array(nb,float); mcf=max(map(float,mc)); ncf=max(map(float,nc))
def final(X,ci=.01,cc=.001,verb=False):
    al=1-Lam-nu*X; M1=(216+D1+mu0*nu)/al
    ga=(24+mu0*nbf+M1*mbf)*X*(1+X*X); gc=(24+mu0*ncf+M1*mcf)*X*(1+X*X)
    PO=aB@Om
    M=(2*(si+ga)*X)[:,None]*PO; M=(M+M.T)/2+PO.T@((3*ga*X*X)[:,None]*PO)+np.diag(.7*X*ga)
    lam=np.linalg.eigvalsh(M)[-1]
    jv=np.array([shell(v) for v in sites]); Oj=np.linalg.norm(np.sqrt(jv)[:,None]*Om,2)
    Ni=math.sqrt(2)*np.linalg.norm(NB,2); Nc=math.sqrt(sum(float(t)**2 for t in nc))
    pi,pc=[math.sqrt(27)*X/al*t for t in (Ni,Nc)]
    qi=si*(1-2*X*X)-lam-6*gc*X*X*Oj**2; qc=sc*(1-2*X*X)-.7*X*gc; cr=(2*sc+2*gc)*math.sqrt(2)*X*Oj
    k=cc/(1-pc)**2; aa=qi-ci-k*pi*pi; bb=qc-k; off=cr/2+k*pi
    if verb: print('gradient max',ga.max()/X,gc/X,'lam',lam,'Ni',Ni,'Nc',Nc,'Oj',Oj,'form',aa,bb,off,'det',aa*bb-off*off)
    return aa,bb,off,lam
final(1e-3,verb=True)
al=1-Lam-nu*1e-3
print('lift',1/1100+float(E2)*1e-3/1100/al)
# --- the determinant part
nK=1/math.sqrt(ev[0]); Ni=math.sqrt(2)*np.linalg.norm(NB,2); Nc=math.sqrt(sum(float(t)**2 for t in nc))
nD=nK/(1-np.linalg.norm(KE,2)-np.linalg.norm(KP,2)*1.1e-3); nmax=nbf.max()
pi,pc=[math.sqrt(27)*X/al*t for t in (Ni,Nc)]; ap2=(1+math.hypot(pi,pc))**2
print('block',nD**2*4.4+nD*2*2**.5*(4/6)*1.1,'face',3*nmax*((1+1/al)/al+1/al**2)*ap2,'link',27*X*nmax/al*ap2)
r=1-float(F(2556288,46656))*d*d/2
print('|V| >=',r,' crude extra from 3 log|V_f|:',3*(1+1/al)*nmax*ap2/r)
