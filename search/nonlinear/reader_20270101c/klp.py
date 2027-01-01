# sharp linear constants for the coordinates of the set K of Draft 5: x_l = b_l - (mean over the 27 crossing links) and c_{f,B}
from lin import *
ctr=[R2.si[c] for c in R2.centres]; S=[i for i in range(162) if i not in ctr]; Aeq=np.vstack([R2.D[:,S].T,m])
def mx(f):
    r=linprog(-f,A_ub=sp.csr_matrix(np.vstack([R2.C,-R2.C])),b_ub=np.ones(2*len(R2.sq)),A_eq=sp.csr_matrix(Aeq),b_eq=np.zeros(len(Aeq)),bounds=(None,None),method='highs'); return -r.fun
av=np.zeros(459); av[R2.cross]=1/27
X=[]
for k in range(4):
    l=[q for q in R2.cross if R2.j(q)==k][0]; f=-av.copy(); f[l]+=1; X.append(mx(f)); print("x_l, k",k,X[-1])
cB=m.copy(); cB[R2.cross]=0
for i in R2.int:
    if R2.links[i][0][0]>1: cB[i]=0
c=mx(cB); print("c_fB",c,"c_f",mx(-av))
print("links sum |m| one block",abs(cB).sum())
s=min(1/1700/max(X),1/3200/c); print("linear: K reached for dU+dW <= %.3e = 2/%.0f"%(s,2/s))
