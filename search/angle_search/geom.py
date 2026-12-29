# geometric data of the two-block window, exact rationals. right velocities, frames of Review 129, open-difference plaquette variables of the second reading
from fractions import Fraction as Fr
from itertools import permutations, product, combinations
import pickle
W={}; exec(compile(open('window130.py').read().split("if __name__")[0],'w','exec'),W)
LK=W['LINKS']; AT=W['AT']; SQ=W['SQUARES']; SITES=W['SITES']; n=len(LK); P=len(SQ); sqi={s:i for i,s in enumerate(SQ)}
def sh(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
d=[Fr(t,4) for t in W['DEV']]
B1,B2=(1,0,0,0),(2,0,0,0)
def letters(b,v): return [(c,1 if v[c]>b[c] else -1) for c in range(4) for _ in range(abs(v[c]-b[c]))]
def step(x,l):
    c,s=l
    if s>0: return sh(x,c),AT[x,c],1
    y=sh(x,c,-1); return y,AT[y,c],-1
g=[Fr(0)]*P
for r,(x,a,b) in enumerate(SQ):
    if a==0 and x[0]==1: g[r]=(d[AT[x,0]]+d[AT[sh(x,b),0]])/2
s=[{} for _ in range(n)]; u=[Fr(0)]*n; v=[Fr(0)]*n
for i,(x,a) in enumerate(LK):
    y=sh(x,a)
    for b in (B1,B2):
        out=abs(y[a]-b[a])>abs(x[a]-b[a]); far=y if out else x; ws=sorted(set(permutations(letters(b,far)))); marks=[(w,j) for w in ws for j,t in enumerate(w) if t[0]==a]; wt=Fr(1,2*len(marks))
        for w,j in marks:
            w=list(w)
            for k in range(j,len(w)-1):
                if w[k+1][0]!=w[k][0]:
                    p=b; c=Fr(0); corner=None
                    for m,l in enumerate(w):
                        if m==k: corner=p
                        p,e,_=step(p,l)
                        if m not in (k,k+1): c+=d[e]
                    al,be=w[k],w[k+1]; mn=list(corner)
                    if al[1]<0: mn[al[0]]-=1
                    if be[1]<0: mn[be[0]]-=1
                    r=sqi[tuple(mn),min(al[0],be[0]),max(al[0],be[0])]; sg=al[1]*be[1]*(1 if al[0]<be[0] else -1); s[i][r]=s[i].get(r,0)+wt*(-sg if out else sg); u[i]+=wt*c; v[i]+=wt*(c+g[r])
                w[k],w[k+1]=w[k+1],w[k]
s=[{r:t for r,t in q.items() if t} for q in s]
assert all(sum(abs(t) for t in q.values())==d[i] for i,q in enumerate(s))
def dist(uu,w):
    pos={}; ix={}; 
    for i,x in enumerate(w): k=pos.get(x,0); pos[x]=k+1; ix[x,k]=i
    pos={}; pe=[]
    for x in uu: k=pos.get(x,0); pos[x]=k+1; pe.append(ix[x,k])
    return sum(pe[i]>pe[j] for i in range(len(pe)) for j in range(i+1,len(pe)))
def qv(x):
    nn=min(abs(x[0]-1),abs(x[0]-2)); t=[c for c in (1,2,3) if x[c]]; key=(nn,len(t))
    if key not in QC:
        L=[]
        for near in (True,False):
            ws=sorted(set(permutations(['0']*(nn+(not near))+[str(i) for i in range(1,len(t)+1)]))); L+=[((('0',)+w if near else w),Fr(1,2*len(ws))) for w in ws]
        QC[key]=sum(p*q*dist(a,b)**2 for a,p in L for b,q in L)
    return QC[key]
QC={}; kv={x:125*qv(x)/498 for x in SITES}
cross=[a==0 and x[0]==1 for x,a in LK]
def dd(x): return min(abs(x[0]-1),abs(x[0]-2))+sum(map(abs,x[1:]))
def E(delta):
    A=Fr(101,100); out=[]
    for i,(x,a) in enumerate(LK):
        y=sh(x,a)
        if cross[i]: k,j=(kv[x]+kv[y])/2,24
        else: k,j=kv[x if dd(x)<dd(y) else y],6
        out.append(v[i]*A*delta**2+A*d[i]*(k+A*A*d[i]**2/j)*delta**3)
    return out
# block rows
def cen(x): return (0,0,0,0) if x[0]<=1 else (3,0,0,0)
r0=Fr(249,250); Pc={}; Dm={}; pp={}
def msd(k):
    P_=list(permutations(range(k))); return Fr(sum(sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))**2 for p in P_),len(P_))
MS=[msd(k) if k else Fr(0) for k in range(5)]
for x in SITES:
    c=cen(x); ws=sorted(set(permutations(letters(c,x)))); nu={}; D1=Fr(0); L=[]
    for w in ws:
        p=c; t=Fr(0)
        for l in w: p,e,sg=step(p,l); nu[e]=nu.get(e,0)+Fr(sg,len(ws)); t+=d[e]
        L.append(t)
    Pc[x]={e:t for e,t in nu.items() if t}; Dm[x]=L; pp[x]=MS[len(letters(c,x))]/(2*(1+r0))
blk=[2 if cross[i] else (0 if cen(x)[0]==0 else 1) for i,(x,a) in enumerate(LK)]
nu=[{} for _ in range(n)]; T=[Fr(0)]*n
for i,(x,a) in enumerate(LK):
    if blk[i]==2: continue
    y=sh(x,a); q={}
    for z in (x,y):
        for e,t in Pc[z].items(): q[e]=q.get(e,0)+t
    nu[i]={e:t for e,t in q.items() if t}; al=[t+d[i]/2 for z in (x,y) for t in Dm[z]]; wt=[Fr(1,2*len(Dm[z])) for z in (x,y) for _ in Dm[z]]
    m1=sum(p*q for p,q in zip(al,wt)); m2=sum(p*p*q for p,q in zip(al,wt)); c=cen(x); db=Fr(sum(1 for j in range(4) if j!=a and x[j]!=c[j]),2)
    T[i]=Fr(101,100)**2*(m2+m1*m1)+pp[x]+pp[y]+(db/(2*r0))**2
if __name__=="__main__":
    print("u max",max(u),"mean",sum(u)/n,"v max",max(v),"mean",sum(v)/n)
    for inv in (40,30): e=E(Fr(1,inv)); print("E/delta^2 at 1/%d"%inv,"max %.6f mean %.6f"%(float(max(e))*inv**2,float(sum(e)/n)*inv**2))
    print("rotation error T: max %.3f mean %.3f"%(float(max(T)),float(sum(T)/432)),"rows",sum(1 for q in nu if q)); print("zero-deviation rows",sum(1 for t in d if t==0))
