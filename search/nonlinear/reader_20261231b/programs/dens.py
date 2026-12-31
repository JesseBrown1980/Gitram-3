import numpy as np, math
from const import main
from improve import lift
for R,r,name in ((1/170,1/177,'draft'),(1/173,1/174,'new table')):
    X=lift(R,480.); o,V=main(R=R,r=r,Xinv=1/X,kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt',KJ=374.); K=abs(V['K']); al=V['al']; ia=1/al
    KE=K@np.diag(V['Eu'])@V['absB']; KP=K@V['absB']; lam=np.linalg.eigvalsh(V['Bm'].T@V['Bm'])[0]
    inv=1/math.sqrt(lam)/(1-np.linalg.norm(KE,2)-1.1*X*np.linalg.norm(KP,2)); top=V['n_l'].max()
    ncr2=sum(v*v for (x,i),v in V['occn'].items() if i==0 and x[0]==1); lc=math.sqrt(27)*X/al*math.sqrt(float(ncr2)); li=math.sqrt(27)*X/al*V['n8']; gr=(1+math.hypot(li,lc))**2
    e=1057/54*(1.01/72)**2
    parts=(4.4*inv**2+2*inv*math.sqrt(2)*4/6*1.1, 3*top*((1+ia)*ia+ia*ia)*gr, 3*top*(1+ia)*gr/(1-2*e), 27*X*top*ia*gr)
    print(name,'lowest eigenvalue of B*B',lam,'K parts',np.round(parts,2),'sum',round(sum(parts),2),'contraction',o['inj'],'muW',o['muW'],'dmu',o['dmu'])
