import numpy as np
from math import *
from geom import *
O=(0,)*4; L=block_links(O); sites=[s for s in block_sites(O) if s!=O]; B=incidence(L,sites); K=np.linalg.pinv(B)
j=np.array([sum(1 for c in AX if c!=a and x[c]) for x,a in L]); print('sum |K| j/2',(abs(K)*j/2).sum(1).max(),'sum |K|',abs(K).sum(1).max(),'(4.7512, 5.3655)')
print('lowest eigenvalue of B*B',np.linalg.eigvalsh(B.T@B)[0],'(> 1/20); spanning trees of the block: log det',np.linalg.slogdet(B.T@B)[1])
Kr=abs(K); res=[sum(Kr[sites.index(s),i] for s in (x,add(x,a)) if s!=O) for i,(x,a) in enumerate(L)]; print('own bound of the log density of a block per unit weight: 3*sum|b|(|K_x|+|K_y|)*1.05 =',3*1.05*.00054*sum(res),'(allowed 13)')
# typical coarse square: Gaussian, infinite lattice.  coarse curl = mean over the 81 offsets of the sum of curl b over a 3x3 tile
N=48; k=(np.arange(N)+.5)*2*np.pi/N; s2=4*np.sin(k/2)**2; D=np.sin(1.5*k)/np.sin(k/2)   # D(0)=3
D2=D*D; D2o=(D/3)**2
P=s2[:,None,None,None]+s2[None,:,None,None]+s2[None,None,:,None]+s2[None,None,None,:]
num=(s2[:,None]+s2[None,:])
Wt=(D2*D2o)[:,None,None,None]*(D2*D2o)[None,:,None,None]*D2o[None,None,:,None]*D2o[None,None,None,:]
var=(num[:,:,None,None]/P*Wt).mean(); fine=(num[:,:,None,None]/P).mean()
beta=9.**19; rms=sqrt(3*var/beta); print('fine square rms angle',sqrt(3*fine/beta),' variance per colour*beta',fine,'; coarse square: variance*beta per colour',var,' rms angle',rms)
from scipy.stats import chi
for be in (19,19.5,20,21):
    sg=sqrt(var/9.**be); p=chi.sf(3e-9/sg,3); print('beta=9^%s: P(one coarse square > 3e-9) ~ %.2e, expected number per block %.2e'%(be,p,6*p))
