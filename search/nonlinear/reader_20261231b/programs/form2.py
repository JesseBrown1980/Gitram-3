import numpy as np, math
from const import main
from improve import lift
X=lift(1/170,480.); o,V=main(Xinv=1/X,KJ=373.9,kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt')
n2=float(sum(v*v for (x,i),v in V['occn'].items() if i==0 and x[0]==1)); al=V['al'];fc=V['fc'];fi=V['fi'];gc=V['gc'];s=V['s']
lc=math.sqrt(27)*X/al*math.sqrt(n2); li=math.sqrt(27)*X/al*V['n8']; k=(fc+V['k_'])/(1-lc)**2
print(.48*(1-2*X*X-2*V['q']*X)-o['loss2']-3*gc*X*X*s*s-fi-V['k_']-k*li*li, .03*(1-2*X*X)-.7*gc*X-k, (.03+gc)*s*X+k*li)
