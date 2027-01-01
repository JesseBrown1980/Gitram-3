# exploration (floating point): largest link in the slice when every square of the region is at most 1 (flat field)
import numpy as np
from itertools import product, permutations
from scipy.optimize import linprog
import scipy.sparse as sp
AX=range(4)
mv=lambda x,a,k=1: tuple(x[j]+(k if j==a else 0) for j in AX)
def block_links(c): return [(x,a) for x in product(*[(c[j]-1,c[j],c[j]+1) for j in AX]) for a in AX if x[a]<c[a]+1]
def squares(links):
    S=set(links); out=[]
    for (x,a) in links:
        for b in range(a+1,4):
            if (x,b) in S and (mv(x,a),b) in S and (mv(x,b),a) in S: out.append((x,a,b))
    return out
def paths():
    Msg={}
    for z in product((-1,0,1),repeat=4):
        od=list(permutations([a for a in AX if z[a]]))
        for l in od:
            for r in od:
                x=(0,0,0,0);p=[]
                for a,s in [(a,z[a]) for a in l]+[(0,1)]*3+[(a,-z[a]) for a in reversed(r)]:
                    y=mv(x,a,s);e=(min(x,y),a)
                    if p and p[-1]==(e,-s): p.pop()
                    else: p.append((e,s))
                    x=y
                for e,s in p: Msg[e]=Msg.get(e,0)+s/81/len(od)**2
    return Msg
def divergence(c,idx,n):
    rows=[]
    ins=set(block_links(c))
    for x in product(*[(c[j]-1,c[j],c[j]+1) for j in AX]):
        if x==c: continue
        r=np.zeros(n)
        for a in AX:
            if (x,a) in ins: r[idx[x,a]]+=1
            y=mv(x,a,-1)
            if (y,a) in ins: r[idx[y,a]]-=1
        rows.append(r)
    return rows
def solve(links,eq,e):
    idx={l:i for i,l in enumerate(links)}; n=len(links); sq=squares(links)
    D=np.zeros((len(sq),n))
    for i,(x,a,b) in enumerate(sq):
        for (l,s) in (((x,a),1),((mv(x,a),b),1),((mv(x,b),a),-1),((x,b),-1)): D[i,idx[l]]+=s
    c=np.zeros(n); c[idx[e]]=-1
    r=linprog(c,A_ub=sp.vstack([sp.csr_matrix(D),-sp.csr_matrix(D)]),b_ub=np.ones(2*len(sq)),A_eq=sp.csr_matrix(np.array(eq)),b_eq=np.zeros(len(eq)),bounds=(None,None),method='highs')
    return -r.fun, r
if __name__=='__main__':
    c0=(0,0,0,0); L=block_links(c0); idx={l:i for i,l in enumerate(L)}
    eq=divergence(c0,idx,len(L))
    print('one block: internal links, by kind')
    for y,a in [((0,0,0,0),0),((0,1,0,0),0),((0,1,1,0),0),((0,1,1,1),0)]:
        print((y,a),round(solve(L,eq,(y,a))[0],4))
    c1=(3,0,0,0); L2=L+block_links(c1)+[((1,)+t,0) for t in product((-1,0,1),repeat=3)]
    idx={l:i for i,l in enumerate(L2)}; n=len(L2)
    eq=divergence(c0,idx,n)+divergence(c1,idx,n)
    M=paths(); r=np.zeros(n)
    for e,v in M.items(): r[idx[e]]+=v
    eq.append(r)
    print('one window: crossing links, by kind', n, len(squares(L2)))
    for t in [(0,0,0),(1,0,0),(1,1,0),(1,1,1)]:
        print(t, round(solve(L2,eq,((1,)+t,0))[0],4))
