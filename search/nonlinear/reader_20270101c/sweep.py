# count of squares: sweep each path to the axis product by removing transverse pairs, last-out first. literal simulation with exact lattice check
from geom import *
R=Region(2)
def sweep(w):
    """literal: move the out-letter T forward, letter by letter, to its return, every exchange = one square; returns number of exchanges; checks sites stay in the window"""
    w=list(w); n=0
    while True:
        outs=[]
        seen={}
        for i,(a,s) in enumerate(w):
            if a==0: continue
            if a not in seen: seen[a]=i
        if not seen: break
        a=max(seen,key=seen.get); i=seen[a]; s=w[i][1]
        k=next(q for q in range(i+1,len(w)) if w[q][0]==a); assert w[k][1]==-s
        while i+1<k:
            assert w[i+1][0]!=a
            w[i],w[i+1]=w[i+1],w[i]; n+=1; i+=1
            x=(0,0,0,0)
            for b,t in w:
                x=add(x,b,t); assert x in R.si, (w,x)
        del w[k]; del w[i]
    return n,w
def area(w):
    # lower bound: sum over planes of sum |winding| of closed loop w * axis^-1
    loop=list(w)+[(0,-1)]*3; tot=0
    for a in range(4):
        for b in range(a+1,4):
            wind=defaultdict(int); x=[0,0,0,0]
            for c,s in loop:
                if c==a:
                    lo=min(x[a],x[a]+s)
                    for y in range(-1,x[b]): wind[(lo,y)]+=s     # area under
                x[c]+=s
            tot+=sum(abs(v) for v in wind.values())
    return tot
P=face_paths(R)
n1=Fr(0);a1=Fr(0);mx=0;n2=Fr(0)
retr=Fr(0)
red=Fr(0)
for w,c in P.items():
    n,rest=sweep(w); n1+=c*n; n2+=c*n*n; a=area(w); a1+=c*a; mx=max(mx,n); assert a<=n
    r=reduce_word(w); nr,_=sweep(r) if r else (0,0); red+=c*nr
print("V_f: mean sweep",n1,float(n1),"max",mx,"mean minimal area",a1,float(a1),"rms",float(n2)**.5,"sweep of reduced words",float(red))
# paths through a crossing link
for t in itertools.product((-1,0,1),repeat=3):
    if t!=tuple(sorted(map(abs,t),reverse=True)): continue
    k=sum(map(abs,t)); z=(1,)+t; z2=(-1,)+t
    W=words(z); W2=words(z2); n1=Fr(0);a1=Fr(0);mx=0
    for A in W:
        for B in W2:
            w=list(A)+[(0,1)]+[(a,-s) for a,s in reversed(B)]
            # the return word runs y -> centre': reverse of centre' -> y (rel -1,t)
            n,rest=sweep(tuple(w)); assert [q for q in rest]==[(0,1)]*3,(w,rest)
            n1+=Fr(n,len(W)*len(W2)); a1+=Fr(area(w),len(W)*len(W2)); mx=max(mx,n)
    print("k",k,"mean sweep",n1,"formula",Fr(2*k)+Fr(k*(k-1),4),"mean minimal area",a1,"max",mx)
