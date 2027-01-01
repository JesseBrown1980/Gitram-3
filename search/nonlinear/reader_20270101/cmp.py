import numpy as np, sys
d=np.load(sys.argv[1]); r={}
for row in open(sys.argv[2]):
    p=row.split()
    if p[0] in('NAME','END') : continue
    r[' '.join(p[:-1])]=int(p[-1])
u32,u62=2.**-32,2.**-62
print('theirs / mine')
for n,k in (('Afir','PARTS first'),('Asec','PARTS second'),('Acur','PARTS curvature'),('Amul','PARTS multiplier'),('Amean','PARTS means'),('Ablk','PARTS gauge')): print(n,r[k]*u62,d[n].sum(),r[k]*u62/d[n].sum())
print('RS',r['RESIDUAL']*u32,d['RS'].sum())
A=np.array([r['A %d'%c]*u62 for c in range(8)]); print('A theirs',A.round(6)); print('A mine  ',d['A'].round(6)); print('ratio',(A/d['A']).round(5))
for n,u in (('VS',u32),('MW',u32),('TMAX',2.**-30),('LAM',u32),('LAMk',u62),('MU',2.**-30)): print(n,r[n]*u,float(d[n]),r[n]*u/float(d[n]))
for n,u,m in (('W',u32,8),('E1',u32,8),('E1s',u32,8),('E1k',u62,8),('SW',u32,9),('SF',u32,9)):
    a=np.array([r['%s %d'%(n,c)]*u for c in range(m)]); print(n,'max rel. excess',(a/np.maximum(d[n],1e-30)).round(6))
T=lambda n,i,j,u:r.get('%s %d %d'%(n,i,j),0)*u
for n,sh,u in (('T1',(8,8),u32),('T2',(8,9),u32),('TR',(8,8),u32/46656)):
    a=np.array([[T(n,i,j,u) for j in range(sh[1])] for i in range(sh[0])]); b=d[n]; print(n,'sum',a.sum(),b.sum(),'largest entry difference',abs(a-b).max(),'theirs below mine by',(b-a).max())
print('SF with the worst corner / theirs',d['SFmax'].sum()/ (sum(r['SF %d'%c] for c in range(9))*u32))
