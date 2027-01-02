# whole numbers: which groups does a term see, clusters of 1 or 2 blocks in Z^4. Groups: blocks y, faces (y,i). Terms: block; face with two blocks; coarse square with its 4 faces and 4 blocks.
from itertools import product
R=7
def nb(y,i,s=1): t=list(y); t[i]+=s; return tuple(t)
def check(gam):
    d=lambda y:min(sum(abs(a-b) for a,b in zip(y,g)) for g in gam)
    fro=lambda g:(d(g[1])<=2) if g[0]=='b' else min(d(g[1]),d(nb(g[1],g[2])))<=2
    blocks=lambda g:[g[1]] if g[0]=='b' else [g[1],nb(g[1],g[2])]
    worst=99; farfree=0; rim=set()
    for y in product(range(-R,R),repeat=4):
        if d(y)>8: continue
        T=[[('b',y)]]
        for i in range(4):
            T.append([('f',y,i),('b',y),('b',nb(y,i))])
            for j in range(i+1,4):
                T.append([('b',y),('b',nb(y,i)),('b',nb(y,j)),('b',nb(nb(y,i),j)),('f',y,i),('f',y,j),('f',nb(y,i),j),('f',nb(y,j),i)])
        for t in T:
            f=[fro(g) for g in t]
            if all(f) or not any(f): continue
            worst=min(worst,min(d(b) for g in t for b in blocks(g)))
            farfree=max(farfree,max(max(d(b) for b in blocks(g)) for g,k in zip(t,f) if not k))
            rim|={g for g,k in zip(t,f) if k}
    own=max(d(g[1]) for g in rim)
    nb_=len([g for g in rim if g[0]=='b']); nf=len(rim)-nb_
    return dict(nearest_block_in_a_mixed_term=worst,farthest_block_of_a_free_group_in_mixed_terms=farfree,owner_of_rim_group_at_most=own,rim_blocks=nb_,rim_faces=nf,allowed_blocks=129*len(gam),allowed_faces=4*129*len(gam))
print(check([(0,0,0,0)])); print(check([(0,0,0,0),(1,0,0,0)])); print(check([(0,0,0,0),(2,1,0,0)]))
