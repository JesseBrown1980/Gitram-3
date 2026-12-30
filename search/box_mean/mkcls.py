import sys; sys.path.insert(0,'/home/claude/r137'); import mean as m
b=float(sys.argv[1]);R0=m.bes(8*b);R=[R0[2*J] for J in range(6)]
out=[]
for E in (4,6):
    for q,n in m.labelsets(E):
        s0,s1,A=m.bound(q,R); d=1
        for x in range(8): d*=m.dimv([q[l] for l in m.inc[x]])
        out.append((q,n,d,s0,s1))
print(len(out))
for q,n,d,s0,s1 in out: print(*q,n,d,'%.6f %.6f'%(s0,s1))
