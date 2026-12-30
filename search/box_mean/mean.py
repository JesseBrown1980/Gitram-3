# exploration (floating point): Lemma M, means under W^2 in place of suprema, for the label sets of the 2^3 slice
import sys, itertools
from math import factorial, comb
from collections import defaultdict
def bes(b,N=14):
    I=[sum((b/2)**(2*m+k+1)/(factorial(m)*factorial(m+k+1)) for m in range(80)) for k in range(N)]
    return [x/I[0] for x in I]
ends=[(x,x^(1<<d)) for d in range(3) for x in range(8)]
lid=lambda d,x:8*d+x
inc=[[l for l in range(24) if x in ends[l]] for x in range(8)]
pl=[]
for d in range(3):
    for e in range(d+1,3):
        for x in range(8): pl.append((lid(d,x),lid(e,x^(1<<d)),lid(d,x^(1<<e)),lid(e,x)))
nb=[set() for _ in range(24)]
for p in pl:
    for a in p:
        for b in p:
            if a!=b: nb[a].add(b)
def syms():
    S=set()
    for P in itertools.permutations(range(3)):
        for t in range(8):
            for fl in range(8):
                m=[0]*24
                for d in range(3):
                    for x in range(8):
                        y=x^(1<<d) if fl>>d&1 else x; z=0
                        for i in range(3):
                            if y>>i&1: z|=1<<P[i]
                        m[lid(d,x)]=lid(P[d],z^t)
                S.add(tuple(m))
    return list(S)
SY=syms()
def dimv(n):
    row={0:1}
    for k in n:
        w=defaultdict(int)
        for a,c in row.items():
            for b in range(abs(a-k),a+k+1,2): w[b]+=c
        row=w
    return row.get(0,0)
def labelsets(E):
    # parity part: even subgraphs
    tree={};path={0:0};
    while len(path)<8:
        for l,(a,b) in enumerate(ends):
            if (a in path)!=(b in path):
                if a in path: path[b]=path[a]|1<<l
                else: path[a]=path[b]|1<<l
                tree[l]=1
    ch=[l for l in range(24) if l not in tree]
    vec=[1<<l^path[ends[l][0]]^path[ends[l][1]] for l in ch]
    cur=[0]
    for v in vec: cur+= [c^v for c in cur]
    out={}
    for c in cur:
        w=bin(c).count('1')
        if w>E or (E-w)%2: continue
        base=[c>>l&1 for l in range(24)]
        for add in itertools.combinations_with_replacement(range(24),(E-w)//2):
            q=base[:]
            for l in add: q[l]+=2
            q=tuple(q)
            if any(dimv([q[l] for l in inc[x]])==0 for x in range(8)): continue
            out[q]=1
    # orbits
    left=set(out); res=[]
    while left:
        q=next(iter(left)); orb={tuple(q[m[l]] for l in range(24)) for m in SY}   # pulled back
        left-=orb; res.append((q,len(orb)))
    return res
def pairings(v):
    if not v: yield []; return
    a=v[0]
    for i in range(1,len(v)):
        for r in pairings(v[1:i]+v[i+1:]): yield [(a,v[i])]+r
cat=[1,1,2,5,14,42]; df=[1,1,3,15,105,945]
def reduce(q):
    deg=[sum(1 for l in inc[x] if q[l]) for x in range(8)]
    big=[x for x in range(8) if deg[x]>2]; used=set(); bun=[]; closed=[]
    def other(l,x): return ends[l][0] if ends[l][1]==x else ends[l][1]
    for x0 in big:
        for l0 in inc[x0]:
            if q[l0] and l0 not in used:
                l,x,ch=l0,x0,[]
                while 1:
                    used.add(l);ch.append(l);x=other(l,x)
                    if deg[x]>2: break
                    l=[t for t in inc[x] if q[t] and t not in used][0]
                bun.append((q[l0],x0,x,ch))
    for l0 in range(24):
        if q[l0] and l0 not in used:
            l,x,ch=l0,ends[l0][0],[]
            while l is not None:
                used.add(l);ch.append(l);x=other(l,x); t=[t for t in inc[x] if q[t] and t not in used]; l=t[0] if t else None
            closed.append((q[l0],ch))
    return big,bun,closed
def structures(q):
    """list of (coefficient, [loops]) ; loop = list of label-1 chains (indices) ; closed chains apart; and the colour bound"""
    big,bun,closed=reduce(q); num=1.0
    ends_at={x:[] for x in big}; strands=[]   # strand = (bundle, k) with end nodes
    for b,(n,x,y,ch) in enumerate(bun):
        num*=(n+1)/2**n
        for k in range(n):
            ends_at[x].append((b,0,k)); ends_at[y].append((b,1,k))
    for x in big: num*=cat[len(ends_at[x])//2]/df[len(ends_at[x])//2]
    perms=[list(itertools.permutations(range(n))) for n,_,_,_ in bun]
    np=1
    for p in perms: np*=len(p)
    st=defaultdict(float)
    if big:
        allp=[[P for P in pairings(ends_at[x]) if not any(a[0]==b[0] and a[1]==b[1] for a,b in P)] for x in big]
        for pi in itertools.product(*perms):
            for Ps in itertools.product(*allp):
                mate={}
                for P in Ps:
                    for a,b in P: mate[a]=b;mate[b]=a
                seen=set();loops=[]
                for s in mate:
                    if s in seen: continue
                    c=s;lp=[]
                    while c not in seen:
                        seen.add(c); b,sd,k=c
                        k2=pi[b][k] if sd==0 else pi[b].index(k)
                        o=(b,1-sd,k2); seen.add(o)
                        if bun[b][0]==1: lp.append(b)
                        c=mate[o]
                    loops.append(tuple(sorted(lp)))
                st[tuple(sorted(loops))]+=num/np
    # colour bound
    col=1.0;bw=[1,1]
    for x in big: bw[bin(x).count('1')&1]*=dimv([q[l] for l in inc[x]])
    for n,_,_,ch in bun: col*=(n+1)*(1 if len(ch)&1 else n+1)
    col*=min(bw)
    return bun,closed,dict(st),col
def bound(q,R):
    """min over sets A of the mean bound; R[J] = I_(2J+1)/I_1 at 8 beta"""
    bun,closed,st,col=structures(q)
    sup=1.0
    for n,ch in closed: sup*=(n+1)**2
    s0=sup*(min(col,sum(c*4**len(L) for L,c in st.items())) if st else 1)
    cand=[l for n,_,_,ch in bun if n==1 for l in ch]+[l for n,ch in closed for l in ch]
    # all maximal independent sets
    best=s0;bA=()
    def ev(A):
        A=set(A);v=1.0
        for n,ch in closed:
            k=len(A&set(ch)); v*=1+sum((2*J+1)*R[J]**k for J in range(1,n+1))
        if st:
            kb=[len(A&set(ch)) if n==1 else 0 for n,_,_,ch in bun]
            s=0
            for L,c in st.items():
                t=c
                for lp in L: t*=1+3*R[1]**sum(kb[b] for b in lp)
                s+=t
            v*=min(col,s)
        return v
    def rec(i,A):
        nonlocal best,bA
        if i==len(cand):
            v=ev(A)
            if v<best-1e-12: best=v;bA=tuple(A)
            return
        l=cand[i]
        if not any(m in nb[l] for m in A): rec(i+1,A+[l])
        rec(i+1,A)
    rec(0,[])
    return s0,best,bA
if __name__=='__main__':
    E=int(sys.argv[1])
    orb=labelsets(E); print('orbits',len(orb),'sets',sum(n for _,n in orb))
    for b in [float(x) for x in sys.argv[2:]]:
        a=bes(b);R0=bes(8*b);R=[R0[2*J] for J in range(6)]
        T=defaultdict(lambda:[0,0]);cl=defaultdict(lambda:[0,0,0])
        for q,n in orb:
            f=sum(1 for d in range(3) if sum(q[lid(d,x)] for x in range(8) if x>>d&1)&1)
            K=1.0
            for x in q: K*=a[x]**2
            s0,s1,A=bound(q,R); T[f][0]+=n*K*s0;T[f][1]+=n*K*s1
            key=(f,tuple(sorted((x for x in q if x),reverse=True)),round(s0,3),round(s1,3),len(A));cl[key][0]+=n;cl[key][1]+=n*K*s0;cl[key][2]+=n*K*s1
        print('beta',b,'r1 %.4f r2 %.4f'%(R[1],R[2]))
        for f in sorted(T): d=3 if f in(1,2) else 1; print('flux',f,'sup %.4e mean bound %.4e ratio %.3f'%(T[f][0]/d,T[f][1]/d,T[f][1]/T[f][0]))
        if len(sys.argv)<=4:
            for k,v in sorted(cl.items(),key=lambda t:-t[1][2])[:26]: print(k,v[0],'%.2e %.2e'%(v[1],v[2]))
