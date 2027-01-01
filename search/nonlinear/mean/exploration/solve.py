# exploration (floating point): do the averages close?  All terms of the plan, with quadratic feedback.
import sys, json, math, itertools, os
B=int(sys.argv[1]); D=int(sys.argv[2]); BC=int(sys.argv[3]) if len(sys.argv)>3 else B; SC_=B/BC     # sums at B, rescaled to BC (first order) when exploring
beta=9**7*(float(sys.argv[4]) if len(sys.argv)>4 else 1)
names=['i0','i1','i2','i3','c0','c1','c2','c3','s0','s1','s2','f0','f1','f2','k0','k1','k2']; L8=names[:8]; S9=names[8:]
def load(n):
    r={}
    for t in open('out/%d_%d_%s.txt'%(B,D,n)):
        p=t.split()
        if p[0] in('NAME','END'): continue
        r[tuple(p[:-1])]=int(p[-1])
    return r
U,H=2.0**32,2.0**30
R={n:load(n) for n in names}
cj=json.load(open('/tmp/mean/cs_%d.json'%BC)) if os.path.exists('/tmp/mean/cs_%d.json'%BC) else json.load(open('/tmp/mean/cs_2000.json'))
c=[cj[n] for n in L8]; cp=[cj[n] for n in S9]; X=cj['XA']; al=cj['alpha']; th=1/BC; DU=1.01*th
# composition of squares by class, by enumeration
cr3=lambda v:((v+1)%3)-1
def lc(x,a): return (4 if cr3(x[a])==1 else 0)+sum(cr3(x[j])!=0 for j in range(4) if j!=a)
def scl(x,a,b): return 3*((cr3(x[a])==1)+(cr3(x[b])==1))+sum(cr3(x[j])!=0 for j in range(4) if j not in(a,b))
mv=lambda x,a:tuple(x[j]+(j==a) for j in range(4)); comp={}
for x in itertools.product((-1,0,1),repeat=4):
    for a in range(4):
        for b in range(a+1,4):
            q=tuple(sorted((lc(x,a),lc(mv(x,a),b),lc(mv(x,b),a),lc(x,b)))); k=scl(x,a,b); assert comp.setdefault(k,q)==q
ncr=[sum(t>=4 for t in comp[k]) for k in range(9)]
# squares that contain crossing links of the face (0,axis 0)
cor=[0]*9; fac=[0]*9; corM=[0]*8; corA=[0]*8; facM=[0]*8; facA=[0]*8
for y in itertools.product((-1,0,1),repeat=3):
    x=(1,)+y
    for b in (1,2,3):
        for x1 in (x,tuple(x[j]-(j==b) for j in range(4))):
            k=scl(x1,0,b); ls=[lc(x1,0),lc(mv(x1,0),b),lc(mv(x1,b),0),lc(x1,b)]
            if k>=6:
                cor[k]+=1
                for t in ls: corA[t]+=1
                for t in (ls[1],ls[3]): corM[t]+=1         # partner is one of these; both kept
            elif x1==x:
                fac[k]+=1
                for t in ls: facA[t]+=1
                for t in (ls[1],ls[3]): facM[t]+=1
assert sum(cor)==54 and sum(fac)==54
g=R['i0'];mu=g[('MU',)]/H*SC_
# words by class (one face)
sys.path.insert(0,'/home/claude/mean'); import words as Wd
P2=Wd.P2; KS=Wd.KS; m8=Wd.M8; EL=sum(m8); ML=11
dot=lambda u,v:sum(a*b for a,b in zip(u,v))
KAPN=2*ML*3.0*th*1.03; KAPN+=KAPN**2        # near faces; far faces are weighted separately below
def Htau(M,N):       # bound of |H_U[m, tau v]| / |v|
    t=sum(cor[k]*N[k]*(1+th) for k in range(9))+th*dot(corM,M)+.5*th*dot(corA,M)
    t+=sum(fac[k]*N[k]*(5*DU+th) for k in range(9))+th*2*dot(facM,M)+.5*th*5*DU*dot(facA,M)
    return t+mu*1.1*dot(m8,M)
QS=cj.get('LOOSE',.444); YF=.1
sL=math.sqrt(54+(54*QS)**2)+54*(8*X+4*th)*(math.sqrt(max(c))+YF); sL+=54*5*DU*math.sqrt(max(cp))+3*th*108*math.sqrt(max(c)); cL=sL*sL
if len(sys.argv)>5: cL=float(sys.argv[5])**2; sL=cL**.5
out={}
def bvec(M,N,detail=False):
    P=lambda i,j:2*math.sqrt(c[i]*c[j])/beta+M[i]*M[j]
    Pq=lambda i,k:2*math.sqrt(c[i]*cp[k])/beta+M[i]*N[k]
    S=lambda i,j:3*math.sqrt(c[i]*c[j])/beta+M[i]*M[j]
    LL=[math.sqrt(3*math.sqrt(3)*c[i]/beta)+M[i] for i in range(8)]
    Lm=Htau(M,N); PL=lambda i:2*math.sqrt(cL*c[i])/beta+Lm*M[i]; SLm=lambda i:3*math.sqrt(cL*c[i])/beta+Lm*M[i]
    Ym=.5*sum(KS[i][j]*P(i,j) for i in range(8) for j in range(8)); zz=sum(P2[i][j]*S(i,j) for i in range(8) for j in range(8)); Xm=EL*X
    Yc=.5*zz*((KAPN+Xm)/al+KAPN)+ML*X*zz/(6*al); Yf=zz/(2*al); z3=sum(P2[i][j]*LL[i]*LL[j] for i in range(8) for j in range(8))/(2*al)      # |y| in L^{3/2} times
    Lsq=[sum(LL[t] for t in comp[k]) for k in range(9)]
    yMN=([0]*4+[Yf]*4,[0,0,0]+[5*DU*Yf]*3+[4*Yf]*3)
    def linear(w8,E1,E1s,E1k,SW,SF,T1,T2,TR,sc=1.0):
        """terms linear in |w|"""
        o={}
        o['T1']=sum(v*P(i,j) for (i,j),v in T1.items()); o['T2']=sum(v*Pq(i,k) for (i,k),v in T2.items())
        o['h3']=sum(SW[k]*.5*th*sum(math.sqrt(S(t,t)) for t in comp[k])**2 for k in range(9))
        o['T3']=sum(E1s[i]*PL(i) for i in range(8)); corr=(Xm+.5*ML*X*1.2+EL*X*.6)/al
        o['T3c']=sum((E1k[i]*(1+1/al)+E1[i]*corr)*SLm(i) for i in range(8))
        yp=sum(E1[i]*LL[i] for i in range(8))/al*1.1
        o['T5']=Htau(*yMN)/Yf*z3*yp
        Yh=[0]*4+[z3]*4; PhL=[math.sqrt(3*math.sqrt(3)*cp[k]/beta)+N[k] for k in range(9)]; PhY=[0]*3+[5*DU*z3]*3+[4*z3]*3
        o['T6']=sum(v*(LL[i]*Yh[j]+Yh[i]*LL[j]) for (i,j),v in T1.items())+sum(v*(Yh[i]*PhL[k]+LL[i]*PhY[k]) for (i,k),v in T2.items())
        o['T6r']=sum(SW[k]*(th*Lsq[k]*ncr[k]*z3+(Lsq[k]*1.2)**3/6) for k in range(9))
        o['T6y']=yp*sum((cor[k]+2*fac[k])*.5*(1.2*Lsq[k])**2 for k in range(9))
        o['T3b']=.5*mu*1.3*sum(v*S(i,j) for (i,j),v in TR.items())
        o['T7']=(14*sum(w8[:4])+3.3*sum(E1))/beta
        return o
    b=[]; det={}
    for n in names:
        r=R[n]; g=lambda *k:r.get(k,0)/U
        w8=[g('W',str(i)) for i in range(8)]; E1=[g('E1',str(i)) for i in range(8)]; E1s=[g('E1s',str(i)) for i in range(8)]; E1k=[g('E1k',str(i))/H*SC_ for i in range(8)]
        SW=[g('SW',str(k)) for k in range(9)]; SF=[g('SF',str(k)) for k in range(9)]
        T1={(int(k[1]),int(k[2])):v/U for k,v in r.items() if k[0]=='T1'}; T2={(int(k[1]),int(k[2])):v/U for k,v in r.items() if k[0]=='T2'}; TR={(int(k[1]),int(k[2])):v/U/46656 for k,v in r.items() if k[0]=='TR'}
        o=linear(w8,E1,E1s,E1k,SW,SF,T1,T2,TR)
        A=[g('A',str(i))/H*SC_ for i in range(8)]; An=[g('N',str(k))/H*SC_ for k in range(9)]; VS=g('VS')*SC_; lam=g('LAM')
        o['T4']=lam*Ym; o['T4c']=lam*Yc; o['T4o']=(Yf if n[0]=='c' else 4*Yf if n[0]=='k' else 0); o['T4a']=Yf*(sum(A[4:])+4*sum(An[6:])); o['T4v']=VS*Htau(*yMN)
        lim=1/173; o['T8']=(sum(w8)+sum(SF))*.001/lim/beta          # boundary
        b.append(sum(o.values())); det[n]=o
    return b,det
def Alin(M,N):
    o=[]
    for n in names:
        r=R[n]; g=lambda *k:r.get(k,0)/U/H*SC_
        o.append(sum(g('A',str(i))*M[i] for i in range(8))+sum(g('N',str(k))*N[k] for k in range(9))+g('VS')*H*Htau(M,N))
    return o
v=[0.0]*17; ok=True
for it in range(400):
    b,det=bvec(v[:8],v[8:]); a=Alin(v[:8],v[8:]); nv=[x+y for x,y in zip(a,b)]; e=max(abs(x-y) for x,y in zip(v,nv)); v=nv
    if max(v)>.01: ok=False; break
    if e<1e-12: break
lim=[1/173]*8+[1/205]*9; print('B',BC,'beta/9^7 %.2f'%(beta/9**7),'root c_Lambda %.1f'%sL,'closes' if ok else 'DOES NOT CLOSE','after',it)
if ok:
    b0,_=bvec([0]*8,[0]*9)
    print('  fraction of the bound:',{n:round(x/l,3) for n,x,l in zip(names,v,lim)}); print('  largest',round(max(x/l for x,l in zip(v,lim)),4))
    for n in ('i0','c3','k2'): print('  ',n,'b0*beta %.0f'%(b0[names.index(n)]*beta),{k:round(t*beta) for k,t in det[n].items()})
b0,d0=bvec([0]*8,[0]*9)
print('at zero mean:'); 
for n,x,l in zip(names,b0,lim): print('  ',n,'%.3f'%(x/l),{k:round(t*beta) for k,t in d0[n].items()})
import numpy as np
A=np.array([[ (Alin([float(i==j) for j in range(8)],[float(i-8==j) for j in range(9)])[r]) for i in range(17)] for r in range(17)]); print('radius of A %.3f'%max(abs(np.linalg.eigvals(A)))); print(np.round(A[7],3)); print('Htau',Htau([1]*8,[0]*9),Htau([0]*8,[1]*9))
Ml=np.linalg.solve(np.eye(17)-A,np.array(b0)); print('linear solution / bound',np.round(Ml/np.array(lim),3))
