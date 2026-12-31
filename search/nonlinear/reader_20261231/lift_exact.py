"""options A and B of the note of 31 December, in exact fractions, with my own formulas"""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from fractions import Fraction as F
nu,nu2=F(635,81),F(5321,81)
S={'R134':(36,1000,1100,43,1034,42),'T48':(48,400,480,93,432,84),'T60':(60,360,435,180,392,149),'T72':(72,340,410,480,372,301)}
for n,(D,H,x,b,xa,bb) in S.items():
    d=F(1,D); A=F(1,H); e=F(1057,54)*(F(101,100)*d)**2; q=2*e/(2-3*e); Lam=2*e*(1+q)+q*q/2; al=1-Lam-nu*A; B=lambda r:r+nu2*r*r/(2*al)
    best=x
    while B(F(1,best-1))<A: best-=1
    wide=b
    while F(1,wide-1)+4*B(F(1,x))<=d: wide-=1
    print(n,'alpha %.6f > 24/25: %s  1-2e-nu A %.6f >= alpha: %s'%(al,al>F(24,25),1-2*e-nu*A,1-2*e-nu*A>=al),' A: B(1/%d)=%.12f < A=%.9f %s, angle %.7f <= %.7f %s, largest radius 1/%d'%(xa,B(F(1,xa)),A,B(F(1,xa))<A,F(1,b)+4*B(F(1,xa)),d,F(1,b)+4*B(F(1,xa))<=d,best),
      ' B: angle at 1/%d, radius 1/%d: %.7f %s, widest 1/%d'%(bb,x,F(1,bb)+4*B(F(1,x)),F(1,bb)+4*B(F(1,x))<=d,wide),' A and B together: %s'%(F(1,bb)+4*B(F(1,xa))<=d))
# own137.py line 264
for B in (43,42,41,30,10,2,1): print('own137 line 264 at background 1/%d: accepts %s, correct test %s'%(B,1000*36*B>=36*(1000+4*B),1000*B>=36*(1000+4*B)))
