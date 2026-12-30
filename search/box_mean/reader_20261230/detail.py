import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import cover, final, means, params, json
from rat import Q
k=int(sys.argv[1]); w=cover.Work('/home/claude/readers/r136/work/prog','/home/claude/readers/r136/work/run2')
out,sq=w.sums(k,1000); open('/home/claude/readers/r136/work/run2/out%d'%k,'w').write(out); open('/home/claude/readers/r136/work/run2/sq%d'%k,'w').write(sq)
d={}; b=Q(k,1000); n=final.upper(out,sq,b,w.states,w.top,d); f=lambda x:x.hi/2**160
c=final.at(b); a=c.a
print('log Z2 <=',f(n),'G',f(d['G']),'H',[f(x) for x in d['H']],'z',[f(x) for x in d['z']])
def shell(kk,en,p):
    s=0
    for lab,v in w.states[kk,en]:
        t=v.n/v.d
        for m,q in lab: t*=f(a[m])**(p*q)
        s+=t
    return s/(3 if kk in(1,2) else 1)
for kk in range(4):
    print('flux',kk,'E6 K^2 sup',shell(kk,6,2),'mean',f(means.total(6,kk,b,lambda m:a[m].power(2))),'E8..12 sup',[shell(kk,e,2) for e in (8,10,12)],'E4 K sup',shell(kk,4,1) if (kk,4) in w.states else 0,'mean',f(means.total(4,kk,b,lambda m:a[m])))
S=final.Sums(out); print('Z3',{m:v[0]/2**54 for m,v in S.Z.items()})
for m in final.TW:
    r=[]
    for fl in ((0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)):
        for x,y in ((4,4),(4,6)):
            r.append((fl,x,y,sum(q[3] for q in S.block(m,fl,x,y))/2**54))
    print('BLK',m,json.dumps(r))
