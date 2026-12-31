"""other choices of background angle and radius that the SAME tables allow (floating point; confirmed with the exact program afterwards)"""
from const import *
def best(t,bg,ci=None,cc=None):
    q=dict(SET[t],bg=bg); 
    if ci: q.update(ci=ci,cc=cc)
    a,b=1/3000,min((1/q['inv']-1/bg)/4,1/60)
    def ok(X):
        o=run(dict(q,Xa=X))[1]; r=X/(1+EP2*X/o['al']); return run(dict(q,Xa=X,X=r*.99999))[0],r
    if ok(b)[0]: a=b
    else:
        for _ in range(30):
            c=(a+b)/2
            if ok(c)[0]: a=c
            else: b=c
    r=ok(a)[1]; o=run(dict(q,Xa=a,X=r*.9999))[1]; cc=q['cc']; return 1/a,1/r,o['KJ'],64/(.75*cc)/r**2
for t in ('T48','T60','T72'):
    q=SET[t]
    for bg in (93,110,130,150,155,180,250,480,2000):
        if 1/bg<1/q['inv']-1/1000:
            r=best(t,bg); print(t,'background 1/%d: |a| <= 1/%.1f, radius 1/%.1f, D2 log J <= %.1f, eight fluctuations %.2e'%((bg,)+r))
