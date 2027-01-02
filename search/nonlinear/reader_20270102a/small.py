import numpy as np
from itertools import product
S=list(product(range(3),repeat=4)); ix={s:i for i,s in enumerate(S)}
L=np.zeros((81,81)); 
for s in S:
    for i in range(4):
        if s[i]<2:
            t=s[:i]+(s[i]+1,)+s[i+1:]; a,b=ix[s],ix[t]; L[a,a]+=1;L[b,b]+=1;L[a,b]-=1;L[b,a]-=1
k=[i for i in range(81) if S[i]!=(1,1,1,1)]
lam=np.linalg.eigvalsh(L[np.ix_(k,k)])[0]
print("lowest eigenvalue of grad^T grad, 0 at the centre:",lam," >= 1/20:",lam>=.05," ||M0^-1|| =",lam**-.5)
print("part IV: block",648*(5*10+25**2),"face",2*3*(2*1325+50**2)+27*(2*14**2+700)+2," mine for the two determinants",2*3*(1.002*1325+1.002**2*625))
b=9**23; M=.074
print("finer cutoff: |Y S| <= 6*|X|*sqrt(2e-7) =",6*27/.99*np.sqrt(2e-7),"; rest/beta",(28*6*1.5/6e-8*np.sqrt(2e-7)+28*312+100)/b,"; constant 4 M^2 *110002*1.01 =",4*M*M*110002*1.01)
print("reserve for the changed weight:",34.5e9-3e-17*b-b/3e11-2*4000100, " log(1+1e10 tau^-4) at tau=e^-1e6:",np.log(1e10)+4e6)
