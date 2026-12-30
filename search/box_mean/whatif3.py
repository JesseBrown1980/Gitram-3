import sys; sys.path.insert(0,'/home/claude/r133/int'); sys.path.insert(0,'/home/claude/r137'); A=sys.argv[1:]; sys.argv=['x']
import final_int as f, mean as m
from fractions import Fraction as F
from collections import defaultdict
import glob
st,em=f.read_states(sorted(glob.glob('/home/claude/r133/int/st/*')))
orb={E:m.labelsets(E) for E in (4,6)}
def ratios(b,E):
    a=m.bes(b);R0=m.bes(8*b);R=[R0[2*J] for J in range(6)];T=defaultdict(lambda:[0,0])
    for q,n in orb[E]:
        k=sum(1 for d in range(3) if sum(q[m.lid(d,x)] for x in range(8) if x>>d&1)&1); K=1.0
        for x in q: K*=a[x]**2
        s0,s1,_=m.bound(q,R);T[k][0]+=n*K*s0;T[k][1]+=n*K*s1
    return {k:F(int(v[1]/v[0]*10000)+1,10000) for k,v in T.items()}
for x in A:
    b=F(x); M4,M6=ratios(float(b),4),ratios(float(b),6)
    l=f.low(b)
    for name,g in (('as in Review 132',lambda k,e:1),('E4 and E6 with means',lambda k,e:M6[k] if e==6 else M4[k] if e==4 else 1),('and E8+ x 0.4 (guess)',lambda k,e:M6[k] if e==6 else M4[k] if e==4 else F(4,10))):
        s={k:[(lab,v*g(*k)) for lab,v in t] for k,t in st.items()}
        n=f.upper('/home/claude/r133/int/n%d'%round(100*b),b,s,em)
        print(x,name,'log Z2 <=',n.show(5),'log Z4 >=',l.show(5,False),'e(2) <=',(2*n-l).show(5),flush=True)
