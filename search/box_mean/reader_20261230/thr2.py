import math
def G(r): return (1+r)**2/(1+r*r)
def rad(v):
    lo,hi=0,.25
    if G(hi)<v: return None
    for _ in range(100):
        m=(lo+hi)/2
        if G(m)>=v: hi=m
        else: lo=m
    return hi
def own(e,ratio):
    r=rad(math.exp(e));n=2
    while n<400:
        if r>ratio**n: return ('fail',n,round(r,5))
        if 121*r<=ratio**n: return ('ok',n,round(r,7))
        q=(n+1)/n
        for _ in range(3):
            r=rad((1+r)**(2*q)/(1+r**(2*q)))
            if r is None: return ('radius',n)
        r=r**q; n+=1
    return ('never',n,r)
for e in (.0359,.0424721,.0425,.043,.0435,.044,.0443,.0444,.0445,.0446,.045): print(e,own(e,.835),own(e,.95),own(e,.97),own(e,.99),own(e,.999))
