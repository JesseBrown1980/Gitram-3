"""lower bound of D^2 log J: upper-bound sum + 3 E|P-C|^2 E(sum|a'|)^2 / r^2 (from -(r'/r)^2) + the concave part of log det J; exact inputs from the programs' outputs, floats here"""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from const import *
for t,q in SET.items():
    o=run(q)[1]; d=1/q['inv']; e=1057/54*(1.01*d)**2; ap2=(1+(o['pi']**2+o['pc']**2)**.5)**2; r=1-2*e
    x=3*4*e*nb.max()*ap2/r**2; l=2/3*(1+q['Xa']**2)*ap2
    print(t,'upper %.2f  extra: length of the mean %.2f, links %.2f  -> |D2 log J| <= %.2f'%(o['KJ'],x,l,o['KJ']+x+l))
