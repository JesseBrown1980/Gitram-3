import sys
def rd(p): 
    o={}
    for r in open(p):
        t=r.rstrip('\n').rsplit(' ',1)
        if t[0].split()[0] in('NAME','CLASS','END','ROWS'): continue
        o[t[0]]=int(t[1])
    return o
a,b=rd(sys.argv[1]),rd(sys.argv[2])
M=[("NORM","norm",32),("NORM2","norm_repaired",32),("RESIDUAL","remainder",32),("PARTS first","part_first",62),("PARTS gauge","part_flow",62),("PARTS means","part_means",62),("PARTS multiplier","part_multiplier",62),("PARTS curvature","part_curvature",62),("PARTS second","part_second",62),("PARTS block","violation_block",62),("PARTS observed","part_observed",62),("PARTS vfirst","violation_first",62),("PARTS vsecond","violation_second",62),("VS","repair",32),("MW","visits",32),("MU","mu",30),("TMAX","kappa",30),("LAM","lambda",32),("LAMk","lambda_kappa",62)]
M+=[("A %d"%i,"feedback %d"%i,62) for i in range(8)]+[("W %d"%i,"w %d"%i,32) for i in range(8)]+[("E1 %d"%i,"pairs %d"%i,32) for i in range(8)]+[("E1s %d"%i,"pairs_signed %d"%i,32) for i in range(8)]+[("E1k %d"%i,"pairs_kappa %d"%i,62) for i in range(8)]+[("SW %d"%i,"square_w %d"%i,32) for i in range(9)]
lo=9;hi=0
for x,y,s in M:
    p,q=a[x]/2**s,b[y]/2**60
    if p or q:
        r=q/p if p else 9
        if x[:5]=='PARTS' or x in('RESIDUAL','VS','NORM2','MW') or abs(r-1)>.02: print('%-18s %.8f %.8f  second/first %.6f'%(x,p,q,r))
        lo=min(lo,r);hi=max(hi,r)
print('range',lo,hi)
for nm,k,sc in (('T1','cubic_f',32),('T2','cubic_w',32),('TR','triple',0)):
    sa=sum(v for t,v in a.items() if t.split()[0]==nm)/(2**32*(46656 if nm=='TR' else 1)); sb=sum(v for t,v in b.items() if t.split()[0]==k)/2**60; print(nm,sa,sb)
f=sum(b['feedback %d'%i] for i in range(8)); p=sum(b['part_'+t] for t in 'first second curvature flow means multiplier observed'.split())+b['remainder']; print('sum of feedback minus parts, units 2^-60:',f-p,'allowed',2**10)
