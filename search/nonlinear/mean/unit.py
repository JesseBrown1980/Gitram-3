# floating-point tests of the local expansions used in the draft (not evidence): squares and words with random link logs
import numpy as np, itertools, sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import words as Wd
rng=np.random.default_rng(5)
def mul(a,b): return np.array([a[0]*b[0]-a[1:]@b[1:],*(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:]))])
def ex(v): t=np.linalg.norm(v); return np.array([np.cos(t),*(np.sin(t)/t*v if t>1e-300 else v)])
def cj(a): return a*np.array([1,-1,-1,-1])
def prod(*q):
    r=np.array([1.,0,0,0])
    for x in q: r=mul(r,x)
    return r
sn=(1,1,-1,-1)
def link(u,z,s):     # mid-symmetric link, traversed with sign s:  e^{u/2} e^{z} e^{u/2}
    q=prod(ex(u/2),ex(z),ex(u/2)); return q if s>0 else cj(q)
def S(u,z): return 1-prod(*[link(u[i],z[i],sn[i]) for i in range(4)])[0]
def d(f,h): return f
def mixed(f,a,b,h=1e-3):
    g=lambda s,t:f(s*a+t*b); return (g(h,h)-g(h,-h)-g(-h,h)+g(-h,-h))/(4*h*h)
worst=0; ratio=0
for trial in range(300):
    eps=10**rng.uniform(-2.5,-1.3); u=rng.normal(size=(4,3)); u*=eps/np.linalg.norm(u,axis=1)[:,None]*rng.uniform(.2,1,size=(4,1)); m=rng.normal(size=(4,3)); w0=rng.normal(size=4); n=rng.normal(size=3); n/=np.linalg.norm(n); w=w0[:,None]*n
    exact=mixed(lambda z:S(u,z),m,w); cut=rng.integers(4); o=[(i+cut)%4 for i in range(4)]; H=np.linalg.norm(u,axis=1)
    F=sum(sn[i]*w0[i] for i in range(4)); cm=sum(sn[i]*m[i] for i in range(4)); flat=F*(n@cm); first=0
    for q in range(4):
        for l in range(4):
            c=(2 if l<q else 1 if l==q else 0)*F*sn[o[q]]*sn[o[l]]-sum(sn[o[q]]*sn[o[i]]*sn[o[l]]*(2 if l<i else 1 if l==i else 0)*w0[o[i]] for i in range(4)); first+=c*(np.cross(u[o[l]],m[o[q]])@n)
    hol=prod(*[link(u[o[i]],np.zeros(3),sn[o[i]]) for i in range(4)]); h=hol[1:]; th=np.arccos(min(1,hol[0])); cur=0
    for q in range(4): cur+=sn[o[q]]*sum((1 if k>q else -1)*sn[o[k]]*w0[o[k]] for k in range(4) if k!=q)*(h@np.cross(m[o[q]],n))
    pos=[];ac=0
    for i in range(4): pos.append(ac+H[o[i]]); ac+=2*H[o[i]]
    best=1e9
    for b in range(4):
        k=[abs(p-pos[b]) for p in pos]; M=np.linalg.norm(m,axis=1); a1=sum(k[i]*abs(w0[o[i]]) for i in range(4)); a2=sum(k[i]**2/2*abs(w0[o[i]]) for i in range(4)); km=max(k); sw=abs(w0).sum()
        t=sum(M[o[i]]*(abs(F)*k[i]**2/2+a2+k[i]*a1+th*th/2*(abs(F)+sw)+2*th*km*sw) for i in range(4))*(1+3*km); best=min(best,t)
    rem=abs(exact-flat-first-cur); ratio=max(ratio,rem/(best+1e-7)); worst=max(worst,rem/(abs(first)+abs(cur)+1e-12) if abs(first)>1e-4 else 0)
print('square, second derivative: remainder / bound of the second order',round(ratio,3))
# without the curvature term, to see that it is needed with this sign
# cubic part: (1/2) D^3 S [z,z,w] at trivial links
def third(f,z,w,h=2e-2):
    g=lambda s,t:f(s*z+t*w); D=lambda s:(g(s,h)-g(s,-h))/(2*h); return (D(h)-2*D(0)+D(-h))/(h*h)/2
r=0
for trial in range(100):
    z=rng.normal(size=(4,3)); w=rng.normal(size=(4,3)); zero=np.zeros((4,3)); ph=lambda a:sum(sn[i]*a[i] for i in range(4)); val=None
    for cut in range(4):
        o=[(i+cut)%4 for i in range(4)]; X=[sn[i]*z[i] for i in o]; Y=[sn[i]*w[i] for i in o]; cr=np.cross
        c=ph(w)@(cr(X[0],X[1])+cr(X[2],X[3]))+ph(z)@(cr(Y[0],X[1])+cr(X[0],Y[1])+cr(Y[2],X[3])+cr(X[2],Y[3]))
        if val is None: val=third(lambda a:S(zero,a),z*.3,w*.3)/.027
        r=max(r,abs(c-val)/(abs(val)+1))
print('square, cubic part: relative difference for the four cuts',round(r,4))
# words
E={}; W=[(wt,[(E.setdefault(e,len(E)),s) for e,s in p]) for wt,p in Wd.words()]; ne=len(E); G0=np.zeros(ne); Mm=np.zeros(ne); K=np.zeros((ne,ne)); P2=np.zeros((ne,ne))
for wt,p in W:
    for i,s in p: G0[i]+=wt*s; Mm[i]+=wt
for (e,f),v in Wd.ks.items(): K[E[e],E[f]]=v
for wt,p in W:
    idx=[i for i,_ in p]; P2[np.ix_(idx,idx)]+=wt
KK=K-np.outer(G0,G0)
def V(u,z):
    q=[link(u[i],z[i],1) for i in range(ne)]; t=np.zeros(4)
    for wt,p in W: t+=wt*prod(*[q[i] if s>0 else cj(q[i]) for i,s in p])
    return t
for eps in (.004,.0015):
    u=rng.normal(size=(ne,3)); u*=eps/np.linalg.norm(u,axis=1)[:,None]; m=rng.normal(size=(ne,3)); z0=np.zeros((ne,3)); C=V(u,z0); C/=np.linalg.norm(C); h=1e-3; g=lambda z:mul(cj(C),V(u,z))[1:]
    dg=(g(h*m)-g(-h*m))/(2*h); first=G0@m+sum(np.cross(KK[i]@u,m[i]) for i in range(ne)); eta=max(sum(eps for _ in p) for _,p in W); t=2*eta
    print('words eps %g: first derivative minus flat %.2e, minus first order %.2e, bound of the second order %.2e'%(eps,np.linalg.norm(dg-G0@m),np.linalg.norm(dg-first),t*t*(Mm@np.linalg.norm(m,axis=1))))
    n=np.array([0,0,1.]); w0=rng.normal(size=ne); w=w0[:,None]*n; h=3e-3; d2=(g(h*(m+w))-g(h*(m-w))-g(h*(w-m))+g(-h*(m+w)))/(4*h*h); main=-sum(np.cross(m[i],n)*(K[i]@w0) for i in range(ne))
    print('   second derivative %.4f minus main term %.2e, allowed %.2e'%(np.linalg.norm(d2),np.linalg.norm(d2-main),(t+t*t)*(np.linalg.norm(m,axis=1)@P2@abs(w0))))
