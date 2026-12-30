import math,sys
for T in (2,4):
    r=[(0,0,0)]+[tuple(float(x) for x in l.split()[1:]) for l in open('mc4_%d.txt'%T)]
    if len(r)<17: print(T,'only',len(r)-1); continue
    h=r[1][0]; w=[1]+[4 if i%2 else 2 for i in range(1,16)]+[1]
    s=sum(a*x[1] for a,x in zip(w,r))*h/3; e=math.sqrt(sum((a*x[2])**2 for a,x in zip(w,r)))*h/3
    t=h*(sum(x[1] for x in r)-r[-1][1]/2)
    print(T,'log Z(%d;4,4,4) at 0.95: Simpson %.4f +- %.4f (trapez %.4f)'%(T,s,e,t))
