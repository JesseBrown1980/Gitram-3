"""the 15 damages of the replay test to the C programs, box 2: does the row change, and would the comparison of the two chains (rule of compare()) notice?  plus damages of my own"""
import re,subprocess,sys,os
src=open('test_ym4_review141.template').read()
ns={}; i=src.index('SAME = ('); j=src.index('def need'); exec(src[i:j],ns); i=src.index('SUMS = ('); j=src.index('def main'); exec(src[i:j],ns); SAME,SUMS=ns['SAME'],list(ns['SUMS'])
OWN=[("sums141.c","c3","TR[c][d]+=(Y)P->wt*sum*P->c[c]*P->c[d];","TR[c][d]+=(Y)P->wt*sum*P->c[c]*P->c[d]/2;","triple 2 2"),
 ("sums141.c","c3","C1[cu<cv?cu:cv][cu<cv?cv:cu]+=bf;","C1[cu<cv?cu:cv][cu<cv?cv:cu]+=bf/2;","cubic_f 2 3"),
 ("response141.c","c3","T2[v_][cp]+=Wb[boT[i]];","","T2 2 4"),
 ("response141.c","c3","E1s[c]+=Ys+updiv(y0,DEN);","E1s[c]+=updiv(y0,DEN);","E1s 2"),
 ("response141.c","c3","SW[cp]+=Wb[0]+Wb[1]+Wb[2]+Wb[3];","SW[cp]+=Wb[0];","SW 4"),
 ("response141.c","c3","*1001*2*B*B)<<HS","*1001*B*B)<<HS","PARTS first")]
def sh(*a,out=None): return subprocess.run(['nice','-n','19',*a],capture_output=True,text=True)
def vals(t): return {r.rsplit(' ',1)[0]:int(r.rsplit(' ',1)[1]) for r in t.split('\n') if r and r.split()[0] not in('NAME','CLASS','END','ROWS')}
good={}
for k in('k2','c3'):
    good['response141.c',k]=sh('./response141','3000','2',k,k+'.w').stdout; good['sums141.c',k]=sh('./sums141','3000',k,k+'.w','tables.txt').stdout
def notice(a,b):
    for x,y,s in list(SAME)+[("A %d"%i,"feedback %d"%i,-2) for i in range(8)]:
        p,q=(a[x]<<s,b[y]) if s>=0 else (a[x],b[y]<<-s)
        if max(p,q)>>(58 if s>=0 else 60) and not 100*abs(p-q)<=2*max(p,q): return x
        if not(8*abs(p-q)<=max(p,q) or max(p,q)>>50==0): return x
    return None
for k in('k2','c3'): print('undamaged',k,'chains differ:',notice(vals(good['response141.c',k]),vals(good['sums141.c',k])))
for src_,own in ((SUMS,0),(OWN,1)):
    for prog,k,old,new,key in src_:
        t=open(prog).read(); n=t.count(old)
        if n!=1: print('NOT UNIQUE',n,prog,old); continue
        open('d.c','w').write(t.replace(old,new)); c=sh('gcc','-O2','-std=gnu11','-o','d','d.c')
        if c.returncode: print('compile',c.stderr[-200:]); continue
        r=sh('./d','3000','2',k) if prog[0]=='r' else sh('./d','3000',k,k+'.w','tables.txt')
        if r.returncode: print(prog,k,repr(old[:45]),'stops:',r.stderr.strip()); continue
        d=vals(r.stdout); g=vals(good[prog,k]); ch=key is None or d.get(key)!=g.get(key); o=vals(good['sums141.c' if prog[0]=='r' else 'response141.c',k]); who=notice(d,o) if prog[0]=='r' else notice(o,d)
        ps=''
        if prog[0]=='r': ps='sum test of average141 '+('ok' if sum(d['A %d'%i] for i in range(8))==sum(d['PARTS '+t_] for t_ in 'first second curvature multiplier means gauge observed'.split())+(d['RESIDUAL']<<30) else 'REFUSES')
        print('own   ' if own else 'replay',prog,k,repr(old[:45]),'| row changes' if ch else '| ROW UNCHANGED','| chains: '+(('noticed at '+who) if who else 'NOT NOTICED'),'|',ps,flush=True)
