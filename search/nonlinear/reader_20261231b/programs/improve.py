# (i) the corner constant by one Cauchy-Schwarz over all rows (as section 5 does for links); (ii) what that allows. Floating point, own formulas.
import numpy as np, math, itertools
from const import main
from geom import *
import cc
def kappas(G,L,sq,di,dc):
    at={tuple(l):i for i,l in enumerate(L)}; cr=np.array([l[4]==0 and l[0]==1 for l in L]); M=G-np.diag(np.where(cr,dc,di))-3e-5*np.eye(459)
    if np.linalg.eigvalsh(M)[0]<=0: return None
    I=np.linalg.inv(M); out=['budgets|%d %d'%(di*1e4,dc*1e4)]
    for l,i in at.items(): out.append('link|%d %d %d %d|%d|%d'%(l+(math.ceil(I[i,i]*1e6),)))
    for s in sq:
        x=tuple(s[:4]);p,q=s[4],s[5]; v=np.zeros(459); v[at[x+(p,)]]=1; v[at[add(x,p)+(q,)]]=1; v[at[add(x,q)+(p,)]]=-1; v[at[x+(q,)]]=-1
        out.append('square|%d %d %d %d|%d %d|%d'%(x+(p,q,math.ceil(v@I@v*1e6))))
    return '\n'.join(out)+'\n'
def lift(R,B):
    X=R; e=1057/54*(1.01/B)**2;x=1-e;q=2*e/(2*x-e);Lb=2*e+(1-x+e)*q+q*q/2
    for _ in range(200): X=R+5321/81*R*R/2/(1-Lb-635/81*X)
    return X*(1+1e-9)
def corner(out,V):
    """sqrt(c) <= sqrt(1+|row|^2) + rest;  rows: the four lifts and omega_c; rest: (8X+4/B)(SC+YF)"""
    X,al,B,delta=V['X'],V['al'],V['B'],V['delta']; comb,nrm,frow,omrow=V['comb'],V['nrm'],V['frow'],V['omrow']; best=0
    SC=math.sqrt(out['c_cr']); 
    for x in [(1,1,p,q) for p in (-1,0,1) for q in (-1,0,1)]:
        O=(0,0,0,0); fs=[(O,0),(O,1),((0,3,0,0),0),((3,0,0,0),1)]
        for c in (x,add(x,0),add(x,1),add(add(x,0),1)):
            row=comb(*([(X/al,frow(f)) for f in fs]+[(2*delta*X,omrow(c))])); best=max(best,math.sqrt(1+nrm(row)**2)+(8*X+4/B)*(SC+out['Yp']))
    return best**2
if __name__=='__main__':
    Z=np.load('G1.npz'); L=[tuple(int(t) for t in v) for v in Z['links']]; sq=[tuple(int(t) for t in v) for v in Z['squares']]
    X=lift(1/170,480.); out,V=cc.run(Xinv=1/X,KJ=374.); print('corner constant at the settings of the draft: draft 2.3501, one Cauchy-Schwarz',corner(out,V))
    res=[]
    for iR,ir in itertools.product((170,175,180,185,190),(177,190,200,205,210,215)):
        for di,dc in ((.06,.03),(.05,.03),(.05,.025),(.045,.025),(.04,.02),(.045,.02),(.05,.02)):
            t=kappas(Z['G'],L,sq,di,dc); open('/tmp/k.txt','w').write(t); X=lift(1/iR,480.)
            for fi,fc in ((.095,.0075),(.08,.0075),(.06,.006),(.05,.005),(.08,.005),(.05,.0075)):
                try: o,V=main(R=1/iR,r=1/ir,Xinv=1/X,fi=fi,fc=fc,di=di,dc=dc,KJ=380.,kfile='/tmp/k.txt')
                except AssertionError: continue
                a,c,b,q=o['twobytwo']
                if a<=0 or c<=0 or q<1 or o['theta_c']>1/72 or o['muW']>o['allow']: continue
                res.append((iR,ir,di,dc,fi,fc))
    print(len(res),'admissible settings')
    best=[]
    import collections
    for s in res:
        iR,ir,di,dc,fi,fc=s; open('/tmp/k.txt','w').write(kappas(Z['G'],L,sq,di,dc)); X=lift(1/iR,480.)
        kl={tuple(l):0 for l in L}; o,V=main(R=1/iR,r=1/ir,Xinv=1/X,fi=fi,fc=fc,di=di,dc=dc,KJ=380.,kfile='/tmp/k.txt')
        kc=max(v for (x,a),v in o['_k'][0].items() if a==0 and x[0]==1); est=8*math.sqrt(kc/9**7)*iR
        best.append((est,s))
    best.sort(); print(best[:12])
