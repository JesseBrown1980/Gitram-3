import numpy as np, math
from improve import *
Z=np.load('G1.npz'); L=[tuple(int(t) for t in v) for v in Z['links']]; sq=[tuple(int(t) for t in v) for v in Z['squares']]
best=[]
for ir in (177,190,200):
  for di,dc in ((.06,.03),(.055,.03),(.05,.03),(.05,.025),(.055,.025),(.045,.025)):
    open('k_tmp.txt','w').write(kappas(Z['G'],L,sq,di,dc))
    for iR in (170,176,182):
      X=lift(1/iR,480.)
      for fi,fc in ((.095,.0075),(.08,.0075),(.07,.006),(.06,.005)):
        o,V=main(R=1/iR,r=1/ir,Xinv=1/X,fi=fi,fc=fc,di=di,dc=dc,KJ=380.,kfile='k_tmp.txt'); a,c,b,q=o['twobytwo']
        if a<=0 or c<=0 or q<1 or o['theta_c']>1/72 or o['muW']>o['allow']: continue
        kc=max(v for (x,t),v in o['_k'][0].items() if t==0 and x[0]==1); best.append((8*math.sqrt(kc/9**7)*iR,iR,ir,di,dc,fi,fc))
best.sort(); seen=0
for s in best[:4]:
    _,iR,ir,di,dc,fi,fc=s; open('k_tmp.txt','w').write(kappas(Z['G'],L,sq,di,dc)); X=lift(1/iR,480.)
    o,V=cc.run(kfile='k_tmp.txt',R=1/iR,r=1/ir,Xinv=1/X,fi=fi,fc=fc,di=di,dc=dc,KJ=380.); cn=corner(o,V)
    print(s,'links need/allowed %.4f'%(o['sd_link']*iR),'corner old %.3f new %.3f face %.3f inside %.3f'%(o['c_corner'],cn,o['c_face'],o['c_inside']),'squares need/allowed %.4f'%(8*math.sqrt(max(cn,o['c_face'],o['c_inside'])/9**7)*ir),flush=True)
