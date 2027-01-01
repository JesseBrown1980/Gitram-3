import numpy as np, itertools
from fractions import Fraction as Fr
from paths import P, off
g={}
for w,p in P:
    for l,j,s in w: g[(l,j)]=g.get((l,j),Fr(0))+Fr(p).limit_denominator(46656)*s
print("crossing weights", {v for (l,j),v in g.items() if off(l[j])==1})
for c in (0,3):
    S=[tuple([z[0]+c]+list(z[1:])) for z in itertools.product((-1,0,1),repeat=4)]; ph={(c,0,0,0):Fr(0)}; todo=[(c,0,0,0)]; bad=0
    while todo:
        x=todo.pop()
        for j in range(4):
            for d in (1,-1):
                y=list(x);y[j]+=d;y=tuple(y)
                if y in S:
                    l=x if d==1 else y; v=ph[x]-d*g.get((l,j),Fr(0))
                    if y in ph: bad+=ph[y]!=v
                    else: ph[y]=v; todo.append(y)
    print("block at",c,"mean row on internal links is a gradient:",bad==0,"sites",len(ph))
cr=[((1,)+t) for t in itertools.product((-1,0,1),repeat=3)]; one=two=0; S=set(cr)
for j in (1,2,3):
    for x in itertools.product(range(-3,4),repeat=3):
        x=(1,)+x; y=list(x);y[j]+=1;y=tuple(y); n=(x in S)+(y in S); one+=n==1; two+=n==2
print("squares with one link of a face",one,"with two",two)
