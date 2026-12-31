# the draft's new table and settings with my own formulas; kappas from my own inverse
import numpy as np, math
from improve import kappas, lift, corner
import cc
from const import main
Z=np.load('G96.npz'); L=[tuple(int(t) for t in v) for v in Z['links']]; sq=[tuple(int(t) for t in v) for v in Z['squares']]
t=kappas(Z['G'],L,sq,.06,.03); open('k96.txt','w').write(t)
for f in ('kappa_s72r960_600_300.txt','own_kappa_s72r960_600_300.txt'):
    a=[l.split('|') for l in open('/home/claude/readers31/D/later/set/'+f)]; b={tuple(l.split('|')[1:-1]):int(l.split('|')[-1]) for l in t.strip().split('\n')[1:]}
    r=[int(v[-1])/b[tuple(v[1:-1])] for v in a if v[0] in('link','square')]; print(f,len(r),'file/own',min(r),max(r))
X=lift(1/173,480.); o,V=cc.run(kfile='k96.txt',R=1/173,r=1/174,Xinv=1/X,fi=.1,fc=.008,KJ=369.,room=.96)
for k in ('X','theta_f','theta_c','delta','muW','allow','dmu','gamma_int','gamma_cr','loss2','twobytwo','c_int','c_cr','k_cr','c_corner','c_face','c_inside','sd_link','sd_sq'): print(k,o[k])
print('1/173',1/173,'1/174',1/174,'corner, sharper',corner(o,V))
