import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import params as p, final, rounds
from rat import Q,iv
from mpmath import mp, besseli, exp, mpf
mp.dps=30
for k in (920,930,945,950,955,960):
    b=mpf(k)/1000
    c0=2*besseli(1,b)/b
    w=exp(b)/c0
    x=p.cut(k,1000); e=p.insertion(k,1000)
    x2=p.cut(2*k,1000); x4=p.cut(4*k,1000,10)
    print(k,'w1^4',mp.nstr(w**4,8),'u',mp.nstr(besseli(2,b)/besseli(1,b),8),'x1',x.show(14),'e',e[0].show(12),e[1].show(12),'x2',x2.show(10),'x4',x4.show(8),'w2^4',mp.nstr((exp(2*b)/(2*besseli(1,2*b)/(2*b)))**4,8),'w4^4',mp.nstr((exp(4*b)/(2*besseli(1,4*b)/(4*b)))**4,8))
for e in (359,424,425,430,440,443,444,445,446,447,450):
    for r in (950,):
        try: print(e,r,rounds.rounds(e,r))
        except Exception as z: print(e,r,'REFUSED',z)
