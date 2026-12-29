import sys,os; sys.path.insert(0,'/home/claude/r132'); os.chdir('/home/claude/r132')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import model_b as MB
from model_b import *
# signed flat curl of links in squares, orientation (a<b): h(x,a)+h(x+a,b)-h(x+b,a)-h(x,b)
CU=np.zeros((P,n))
for r in range(P):
    for i in range(4): CU[r,SQI[r,i]]+=SGN[i]
sq_i={s:i for i,s in enumerate(SQ)}
CUBES=[]
for x in SITES:
    for a,b,c in itertools.combinations(range(4),3) if False else [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        f=[(sq_i.get((sh(x,a),b,c)),1),(sq_i.get((x,b,c)),-1),(sq_i.get((sh(x,b),a,c)),-1),(sq_i.get((x,a,c)),1),(sq_i.get((sh(x,c),a,b)),1),(sq_i.get((x,a,b)),-1)]
        if all(k is not None for k,_ in f): CUBES.append((x,(a,b,c),f))
DF=np.zeros((len(CUBES),P))
for k,(_,_,f) in enumerate(CUBES):
    for r,s in f: DF[k,r]+=s
if __name__=='__main__':
    print('squares',P,'cubes',len(CUBES),'d(curl)=0:',abs(DF@CU).max())
    h=np.random.default_rng(1).normal(size=n); F=CU@h; h2=S@F
    for c in (1,-1,.5,-.5): print(c,abs(CU@h2-c*F).max())
