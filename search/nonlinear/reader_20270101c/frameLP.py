# linearised frame bound of links: sharp constants by LP (curl <= 1 only)
from lin import *
def conn(R,c,x):   # mean signed row of shortest paths c->x
    z=tuple(x[i]-c[i] for i in range(4)); r=np.zeros(len(R.links)); W=words(z)
    for w in W:
        for l,s in to_links(R,w,c)[0]: r[l]+=s/len(W)
    return r
def dual(R,f):
    r=linprog(-f,A_ub=sp.csr_matrix(np.vstack([R.C,-R.C])),b_ub=np.ones(2*len(R.sq)),bounds=(None,None),method='highs'); return -r.fun if r.status==0 else r.message
for j in range(4):
    l=[q for q in R1.int if R1.j(q)==j][0]; x,a=R1.links[l]; f=conn(R1,(0,)*4,x)-conn(R1,(0,)*4,add(x,a)); f[l]+=1
    print("internal j",j,dual(R1,f),"text",j/2)
for k in range(4):
    l=[q for q in R2.cross if R2.j(q)==k][0]; x,a=R2.links[l]; f=conn(R2,(0,)*4,x)-conn(R2,(3,0,0,0),add(x,a)); f[l]+=1
    print("crossing k",k,dual(R2,f-m),"to axis only",dual(R2,f-sum(np.eye(459)[R2.li[((i,0,0,0),0)]] for i in range(3))),"text",2*k+k*(k-1)/4+8)
ax=sum(np.eye(459)[R2.li[((i,0,0,0),0)]] for i in range(3)); print("V_f to axis",dual(R2,m-ax),"text 8")
