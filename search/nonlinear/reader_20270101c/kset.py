# bounds with the observation: c_fB is of second order, x_l = z_l - c_f
from iter import *
def kb(nu,nw):
    dU,dW=1/nu,1/nw; z,y,h=run(dU,dW,'flat155',verbose=False)
    b=np.where(cr,z-y,z); u=1.001*(J/2)*dU/(1-18*dU*dU); u[cr]=math.asin(7.5*dU)+math.asin(8*dU)
    c=1.0004*sum(p*u[l].sum()*b[[q for q in l if not cr[q] and R.links[q][0][0]<=1]].sum() for p,l in paths)
    print(f"U 1/{nu} W 1/{nw}: z_int {z[~cr].max():.6f} z_cr {z[cr].max():.6f} c_fB {c:.2e} |x| {z[cr].max()+2*c:.6f} (1/1700={1/1700:.6f}); x+4c..{z[cr].max()+4*c:.6f} (1/820={1/820:.6f})")
for a in((60000,60000),(22000,22000),(21500,21500),(20000,24000),(20000,7400)): kb(*a)
