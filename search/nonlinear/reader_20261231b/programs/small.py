import numpy as np, math
from const import main
o,V=main(Xinv=1/(0.0070859505392581*(1+1e-9)),kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt',KJ=373.9)
print('norm of (|om_x|+|om_y|)/X from |w|',np.linalg.norm(V['Sg'],2),' q',V['q'])
# what the internal loss would be with sigma in place of (3)
print('8 d_i * 2 X *norm', .48*2*V['X']*np.linalg.norm(V['Sg'],2))
# sensitivities: smaller frame angle theta_f for the frames of W (window and block): not used by the draft
import cc
for th in (1/72.,V['thf']):
    o2,_=cc.run(Xinv=1/(0.0070859505392581*(1+1e-9)),KJ=373.9,theta_frames=th); print('frames of W at angle %.6f'%th,{k:round(float(o2[k]),5) for k in ('c_int','c_cr','c_corner','c_face','c_inside','sd_link','sd_sq')})
# rough table of the parts of c_cr
kc=o2['k_cr']; print('k_cr',kc)
