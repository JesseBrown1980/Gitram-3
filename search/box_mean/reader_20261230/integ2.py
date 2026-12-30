import math
r={}
for f in ('mc4_4.txt','mc4_4b.txt'):
    for l in open(f):
        _,b,x,e=l.split(); r.setdefault(float(b),[]).append((float(x),float(e)))
c={b:(sum(x/e**2 for x,e in v)/sum(1/e**2 for x,e in v),sum(1/e**2 for x,e in v)**-.5) for b,v in r.items()}
B=[0]+sorted(c); c[0]=(0,0); h=.95/16; w=[1]+[4 if i%2 else 2 for i in range(1,16)]+[1]
s=sum(a*c[b][0] for a,b in zip(w,B))*h/3; e=math.sqrt(sum((a*c[b][1])**2 for a,b in zip(w,B)))*h/3
print('log Z(4;4,4,4) at 0.95, both series: %.4f +- %.4f'%(s,e))
# smooth fit f = sum c_k b^k (k = 4..11, weighted) as a second way to integrate
import numpy as np
b=np.array(B[1:]); x=np.array([c[t][0] for t in B[1:]]); er=np.array([c[t][1] for t in B[1:]])
for K in ((4,9),(4,10),(5,10)):
    k=np.arange(*K); A=b[:,None]**k/er[:,None]; q,res,_,_=np.linalg.lstsq(A,x/er,rcond=None); C=np.linalg.inv(A.T@A); g=.95**(k+1)/(k+1)
    print('fit powers',K,'%.4f +- %.4f'%(q@g,np.sqrt(g@C@g)),'chi2 %.1f / %d'%(res[0] if len(res) else -1,len(b)-len(k)))
