# (A) where Theorem J says something; (B) sec. 7: a good block whose 8 neighbours are bad: curvature of the free internal field
import math, numpy as np
from ineq import build
def first(beta,n):
    d=3
    while .5*math.log(n)+2*math.log(2*d+5)+math.log(41*math.sqrt(beta)+2e7)-(d-4)/25>=0: d+=1
    return d
for b in (float(9**22),1e25,1e30): print("beta %.3g: first distance below the trivial bound: n=1: %d, n=10^4: %d, n=10^8: %d ; cubic torus needs %d blocks per direction"%(b,first(b,1),first(b,1e4),first(b,1e8),2*math.ceil(first(b,1)/4)))
be=float(9**22)
print("ln of the second term at d=4.1e11, n=1: %.4e ; the share of (2d+5)^2: %.1f"%(math.log(17)+2*math.log(8.2e11)-be/6e10,2*math.log(8.2e11)))
print("largest n with sqrt(n)*... <= e^-10^10 : ln n <= %.3e"%(2*(be/6e10-1e10-60)))
links,cross,n,Ci,_,D=build([(0,0,0,0)])
N=np.linalg.svd(D.astype(float))[2][80:].T
M=N.T@(Ci.T@Ci-np.diag(n))@N; w=np.linalg.eigvalsh(M)
print("inside curls minus face squares bent by pi: smallest eigenvalue %.4f, negative ones %d of %d"%(w[0],(w<0).sum(),len(w)))
# exact witness in whole numbers
v=N@np.linalg.eigh(M)[1][:,0]; 
# make an exactly divergence-free integer field: circulations around the 216 squares
c=np.linalg.lstsq(Ci.T.astype(float),v,rcond=None)[0]; ci=np.rint(c/np.abs(c).max()*1000).astype(int); b=Ci.T@ci
print("integer witness: divergence",np.abs(D@b).max(),"; sum curl^2 =",int(((Ci@b)**2).sum()),"< sum n b^2 =",int((n*b*b).sum()))
