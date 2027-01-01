"""the three closing maps at the same averages: average141 (first sums), own141 (second sums), and my close.py (first sums, edge 34/40 and sum over four links not in it)"""
import sys, io, contextlib, re
V=[.0139,.0125,.0145,.018,.0242,.0361,.0501,.0642,.0262,.0234,.0248,.0344,.0352,.0375,.0426,.0442,.0466]; r1,s1,m1=sys.argv[1:4]
def cut(path,stop,argv,sub=()):
    s=open(path).read(); s=s[:s.index(stop)]
    for a,b in sub: assert s.count(a)==1,a; s=s.replace(a,b)
    sys.argv=argv; g={'__name__':'x'}; exec(compile(s,path,'exec'),g); return g
a=cut('average141.py','LIMIT = [fr(',['a','constants.txt',r1]); U=a['U']; va=[x for x in a['step']([a['fr'](int(t*10**6),10**6*(173 if i<8 else 205)) for i,t in enumerate(V)])]
o=cut('own141.py','bound = [0] * 17',['o','tables.txt',s1],[('< G >> 50','< G >> 20')]); G=o['G']; im=o['image']([o['q'](int(t*10**6),10**6*(173 if i<8 else 205)) for i,t in enumerate(V)])
m=cut('../own/close.py','v=[D(0)]*17; first=step(v)',['c','constants.txt',m1]); D=m['D']; mi=m['step']([D(str(t))/(173 if i<8 else 205) for i,t in enumerate(V)])
for i,n in enumerate(a['NAMES']):
    s=173 if i<8 else 205; print(n,'average141 %.6f own141 %.6f close.py %.6f'%(va[i]/U*s,im[i][0]/G*s,float(mi[i][0])*s))
