# whole numbers: squares whose blocks lie on both sides of the cut, one cluster block at 0, |.|_1 distance in Z^4
def sph(n,d=4):
    # number of points with |y|_1=n
    from functools import lru_cache
    @lru_cache(None)
    def f(n,d):
        if d==0: return int(n==0)
        return f(n,d-1)+2*sum(f(n-j,d-1) for j in range(1,n+1))
    return f(n,d)
for n in (1,2,3,10,20): assert sph(n)*3==8*(n**3+2*n),(n,sph(n))
from itertools import product
def brute(D):
    R=D+3; faces=plaq=0
    for y in product(range(-R,R+1),repeat=4):
        a=sum(map(abs,y))
        if a>R+1: continue
        for i in range(4):
            b=a+(1 if y[i]>=0 else -1)
            if min(a,b)<=D<max(a,b): faces+=1
            for j in range(i+1,4):
                c=a+(1 if y[j]>=0 else -1); e=b+(1 if y[j]>=0 else -1)
                if min(a,b,c,e)<=D<max(a,b,c,e): plaq+=1
    return faces,plaq
pts=[(D,brute(D)) for D in range(3,9)]
# both counts are polynomials of degree 3 in D: interpolate exactly
from fractions import Fraction as F
def interp(ps,x):
    s=F(0)
    for i,(xi,yi) in enumerate(ps):
        t=F(yi)
        for j,(xj,_) in enumerate(ps):
            if j!=i: t*=F(x-xj,xi-xj)
        s+=t
    return s
f=[(D,v[0]) for D,v in pts]; p=[(D,v[1]) for D,v in pts]
assert interp(f[:4],f[5][0])==f[5][1] and interp(p[:4],p[5][0])==p[5][1]
nf=interp(f[:4],1500); npq=interp(p[:4],1500)
print("faces across the cut",nf,"coarse squares across",npq,"fine squares 54 f + 9 p =",54*nf+9*npq, float(54*nf+9*npq))
# sum of u over blocks within distance r balls
print("ball 1,2,3:",[1+sum(sph(k) for k in range(1,R+1)) for R in (1,2,3)])
