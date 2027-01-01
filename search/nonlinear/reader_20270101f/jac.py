# ||M0^{-1}|| for one block and a direct bound of D^2 log J_B ; floating point
import numpy as np
from ineq import build
links,cross,n,Ci,_,D=build([(0,0,0,0)])
B=-D.T.astype(float)            # gradient: link = eta_y - eta_x up to sign
c=40                            # centre (1,1,1,1) in sorted order of 81 sites
B=np.delete(B,c,axis=1)
ker=np.linalg.svd(np.delete(D,c,axis=0).astype(float))[2][80:].T
M0=np.hstack([B,ker]); print("M0",M0.shape); sv=np.linalg.svd(M0,compute_uv=False)
print("||M0^-1|| = %.4f (draft: 4.5)"%(1/sv[-1]))
inv=np.linalg.inv(M0)
# crude bound of |D^2 log det M|: |tr(M^-1 M'')| + |tr(M^-1M'M^-1M')|, M' acts link by link: |M'_l| <= 2|b'_l| (|eta_x|+|eta_y| + |b|), M''_l <= 4|b'_l|^2(..)
nM=1/sv[-1]; R=2*2*np.sqrt(2*8+1)   # row operator norm bound of M' for |b'|_inf = 1: each site has <= 8 links
print("crude bound D^2 log J_B <= %.3g * max|b'|^2"%(648*nM*2*R+ 648*(nM*R)**2))
