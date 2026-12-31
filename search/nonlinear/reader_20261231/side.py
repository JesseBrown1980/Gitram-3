"""exact test, at every setting, of the numerical side conditions that only the text of sections 2 to 5 covers (fractions; square roots by isqrt)"""
from fractions import Fraction as F
from math import isqrt, factorial
def upq(x,k=30): return F(isqrt(x.numerator*10**(2*k)//x.denominator)+1,10**k)
S={'R134':(36,F(1,1000),43),'T72':(72,F(1,340),480),'T60':(60,F(1,360),180),'T48':(48,F(1,400),93)}
for n,(inv,X,bg) in S.items():
    d=F(1,inv); f=lambda x:'%.7f'%float(x); r=[]
    # |R| <= c |a||a'|^2 : c = sum_{k>=2} (k-1) 2^k X^(k-2)/(k+1)!  (tail < last term)
    c=sum(F((k-1)*2**k,factorial(k+1))*X**(k-2) for k in range(2,14))+X**11; r.append(('R: series against 7/10',c,F(7,10),c<=F(7,10)))
    c=1/(1-X*X/6); r.append(('|J^-1| = th/sin th against 1+X^2',c,1+X*X,c<=1+X*X))
    c=1-X*X/3; r.append(('(sin th/th)^2 against 1-2X^2',c,1-2*X*X,c>=1-2*X*X))
    q=F(250,249)*d*F(3,2); r.append(('4-|1-q|^2 against 3.998 (frame of a link)',4-q*q,F(3998,1000),4-q*q>=F(3998,1000)))
    k4=F(67,6)*d*d/2; r.append(('mean of block paths: 1-|M|^2 <= var/2 against 1-(249/250)^2',k4,1-F(249,250)**2,k4<=1-F(249,250)**2))
    # |eta| = 2 asin(4X) <= 8X(1+ (4X)^2/6 (1+(4X)^2)) ; chord then arc of a(s); J^-1(+-a)-1 <= sqrt(t^2+(1-t cot t)^2), 1-t cot t <= t^2/3 (1+t^2/5)
    u=4*X; eta=2*u*(1+u*u/6*(1+u*u)); r.append(('|eta| against 8.1 X',eta/X,F(81,10),eta<=F(81,10)*X))
    ch=X+2*F(81,10)*X; t=ch*(1+ch*ch/24*(1+ch*ch)); j=upq(t*t+(t*t/3*(1+t*t/5))**2); r.append(('|J^-1(+-a(s)) - 1|/X against 18',j/X,F(18),j<=18*X))
    j=upq(X*X+(X*X/3*(1+X*X/5))**2); r.append(('|J^-1(+-a) - 1|/X against 11/10',j/X,F(11,10),j<=F(11,10)*X))
    # HS^2 of the first derivative of J^-1(a) in direction w: 1/2 ad w + (1/12){ad a,ad w}+..: relative to HS of 1/2 ad w
    # theta cot theta = 1 - t^2/3 - t^4/45 - 2t^6/945...; coefficients |B_2k|(2)^{2k}/(2k)! ; bound with operator norms, HS <= sqrt(2) op for each 2-dim part is not needed: use HS(ab)<=op*HS
    e1=2*(F(1,12)*2*2*X*2+F(1,720)*4*8*X**3*2*2)  # relative size of the corrections, ad a has norm 2X, HS(ad w)=2 sqrt2 |w|
    r.append(('block, first derivative: (1+corr)^2 against 11/10',(1+e1)**2,F(11,10),(1+e1)**2<=F(11,10)))
    e2=F(12*16,720)*X*X/F(4,6)*F(3,2)*2; r.append(('block, second derivative: 1+corr against 11/10',1+e2,F(11,10),1+e2<=F(11,10)))
    c=F(2,3)*(1+X*X); r.append(('|grad log det J|/|a| against 1',c,F(1),c<=1))
    r.append(('window estimates need delta <= 1/30',d,F(1,30),d<=F(1,30)))
    # return constant 97/100
    R=1/(2*F(97,100)); best=max((min(1-y-(F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-16*d*d, (F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-y*R*R),(1-y-(F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-16*d*d)*((F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-y*R*R)-(4*R*d)**2,y) for y in [F(i,1000) for i in range(50,400)])
    ok=[y for y in [F(i,1000) for i in range(50,400)] if 1-y-(F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-16*d*d>0 and (F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-y*R*R>0 and (1-y-(F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-16*d*d)*((F(849,10000)+(1-1/y)*(F(306,100)*d)**2)-y*R*R)>(4*R*d)**2]
    r.append(('return constant 97/100: number of Young parameters that work',F(len(ok)),F(1),len(ok)>=1))
    r.append(('angle of W: 1/bg+4Xa against delta',F(1,bg)+4*X,d,F(1,bg)+4*X<=d))
    print('==',n)
    for a,b,c,o in r: print('  %-5s %-66s %s  %s'%('ok' if o else 'FAIL',a,f(b),f(c)))
