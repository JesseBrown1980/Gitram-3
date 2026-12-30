"""test 2: suprema class by class against states.c"""
import sys,subprocess; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import means
from fractions import Fraction as Fr
from rat import Q
for E in (4,6):
    t={}
    for f,lab,size,form in means.sets(E):
        v=means.value(form,[Q(1)]*7); k=(f,tuple(sorted((a,lab.count(a)) for a in set(lab))))
        t[k]=t.get(k,0)+size*Fr(v.n,v.d)
    s={}
    for l in subprocess.run(['../run/states',str(E)],capture_output=True,text=True).stdout.split('\n'):
        if l[:1]=='R':
            _,e,f,lab,a,b,x,y,d=l.split(); s[int(f),tuple(tuple(int(z) for z in w.split('^')) for w in lab.strip(',').split(','))]=Fr(int(y),int(d))
    print(E,t==s,len(t)); 
    for k in t: print('  ',k,t[k],s.get(k))
