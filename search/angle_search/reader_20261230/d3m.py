# D3M inputs: mean square cost of the suffix against a tree path (from the crossing target: transverse coordinates first, normal step last), and sum of 2k over the 54 inner squares
from itertools import product,permutations,combinations
from fractions import Fraction as Fr
tot=Fr(0)
for z in product((-1,0,1),repeat=4):
    ax=[a for a in range(4) if z[a]]; ps=list(permutations(ax))
    for q in ps:                       # connector centre->offset in order q; the suffix runs it backwards
        back=list(reversed(q)); u=0
        for j in ax:
            if j: u+=abs((3+z[0] if (z[0] and back.index(j)<back.index(0)) else 3)-2)       # height of step j over the plane x0=2
        tr=[a for a in ax if a]; tree=tr                                        # tree order 1,2,3
        u+=sum(1 for a,b in combinations(tr,2) if back.index(a)>back.index(b))
        tot+=Fr(u*u,81*len(ps))
print("E u^2 =",tot,float(tot),"D3M table 496512/46656 =",Fr(496512,46656),"<= (10/3)^2:",tot<=Fr(100,9))
s=0
for v in product((-1,0,1),repeat=3):
    for j in range(3):
        if v[j]<1: s+=2*sum(abs(v[k]) for k in range(j))      # the step along j crosses the earlier tree letters
print("sum 2k =",s)
n2=Fr(2556288,46656); d=Fr(1,36); import math
print("E n^2",n2,float(n2),"<= (15/2)^2",n2<=Fr(225,4)); print("mu bound at 1/36 with exact moments", (54/36+72/1296)/(1-(math.sqrt(n2)+2*math.sqrt(tot))**2/2/1296), "note",(54/36+72/1296)/(1-7225/72/1296))
