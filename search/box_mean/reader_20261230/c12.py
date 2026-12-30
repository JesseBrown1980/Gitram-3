import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import params as p, final
from rat import Q,iv
f=lambda x:x.hi/2**160
for k in (930,950):
    r=p.params(k,1000); b=k/1000; u=f(final.at(Q(k,1000)).u)
    print(k,'c1',f(r['c1']),'c2',f(r['c2']),'needed one state up to 10, one above:',22/b+16*u,(22/b+16*u)**2,'t8',f(r['t8']),'decrease of (E/b+16u)u^E from E=8:',[(E/b+16*u)*u**E for E in (4,6,8,10,12,14)], 'x1',f(r['x1']))
