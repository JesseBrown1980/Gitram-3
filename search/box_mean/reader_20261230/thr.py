import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import rounds
def ok(e,r):
    try: return rounds.rounds(e,r)
    except Exception as z: return None
for r in (950,960,970,980,990,995,999):
    lo,hi=425,460
    while hi-lo>1:
        m=(lo+hi)//2
        if ok(m,r): lo=m
        else: hi=m
    print(r,'largest e passing',lo,ok(lo,r))
# own float version of the rounds, without the integer code
import math
def G(r): return (1+r)**2/(1+r*r)
def rad(v):
    lo,hi=0,.25
    if G(hi)<v: return None
    for _ in range(200):
        m=(lo+hi)/2
        if G(m)>=v: hi=m
        else: lo=m
    return hi
def own(e,ratio):
    r=rad(math.exp(e));n=2;tr=[r]
    while n<400:
        if r>ratio**n: return ('fail',n,r)
        if 121*r<=ratio**n: return ('ok',n,r)
        q=(n+1)/n
        for _ in range(3):
            r=rad((1+r)**(2*q)/(1+r**(2*q)))
            if r is None: return ('radius',n)
        r=r**q; n+=1
    return ('never',n,r)
for e in (.0359,.0425,.043,.0435,.044,.0445,.045): print(e,own(e,.95),own(e,.99),own(e,.999))
