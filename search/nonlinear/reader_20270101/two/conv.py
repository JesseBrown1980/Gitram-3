"""box 4: my replayed outputs of the draft's response.c brought to the layout of response141.c (folder 1) and, as a stand-in, of sums141.c (folder 2); then closing programs and damages"""
import os,subprocess,sys,re,shutil
from pathlib import Path
K="i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split(); F=Path('d4'); shutil.rmtree(F,ignore_errors=True); (F/'1').mkdir(parents=True); (F/'2').mkdir()
up=lambda v,a,b: v<<(b-a) if b>=a else -((-v)>>(a-b))
for n in K:
    rows=[r.rstrip('\n') for r in open('../src/responses/%s.txt'%n)]; d={r.rsplit(' ',1)[0]:int(r.rsplit(' ',1)[1]) for r in rows[1:-1]}
    obs=sum(d['A %d'%i] for i in range(8))-sum(d['PARTS '+t] for t in 'first second curvature multiplier means gauge'.split())-(d['RESIDUAL']<<30)
    out=[rows[0]]
    for k,v in d.items():
        if k.startswith('SF'): continue
        out.append('%s %d'%(k,v))
        if k=='PARTS gauge': out.append('PARTS observed %d'%obs)
    out.append('END %d'%(len(out)-1)); (F/'1'/(n+'.txt')).write_text('\n'.join(out)+'\n')
    o=['CLASS %s BACKGROUND 3000 BOX 4 PATHS 10473'%n]; d['PARTS observed']=obs; p=lambda k,v:o.append('%s %d'%(k,v))
    for a,b,u in (("NORM","norm",32),("NORM2","norm_repaired",32),("RESIDUAL","remainder",32),("PARTS first","part_first",62),("PARTS second","part_second",62),("PARTS curvature","part_curvature",62),("PARTS gauge","part_flow",62),("PARTS means","part_means",62),("PARTS multiplier","part_multiplier",62),("PARTS observed","part_observed",62),("MU","mu",30),("TMAX","kappa",30),("VS","repair",32),("MW","visits",32),("LAM","lambda",32),("LAMk","lambda_kappa",62)): p(b,up(d[a],u,60))
    for a,b,u,m in (("A","feedback",62,8),("W","w",32,8),("E1","pairs",32,8),("E1s","pairs_signed",32,8),("E1k","pairs_kappa",62,8),("SW","square_w",32,9)):
        for i in range(m): p('%s %d'%(b,i),up(d['%s %d'%(a,i)],u,60))
    for c in range(8):
        for e in range(c,8): p('cubic_f %d %d'%(c,e),up(d.get('T1 %d %d'%(c,e),0),32,60))
        for e in range(9): p('cubic_w %d %d'%(c,e),up(d.get('T2 %d %d'%(c,e),0),32,60))
        for e in range(8): p('triple %d %d'%(c,e),-((-d.get('TR %d %d'%(c,e),0)<<28)//46656))
    o.append('ROWS %d'%(len(o)-1)); (F/'2'/(n+'.txt')).write_text('\n'.join(o)+'\n')
s=open('own141.py').read(); assert s.count('< G >> 50')==1; open('own_fixed.py','w').write(s.replace('< G >> 50','< G >> 30'))
def py(*a): r=subprocess.run([sys.executable,'-I','-B',*map(str,a)],capture_output=True,text=True); return r.returncode,r.stdout,r.stderr.strip().split('\n')[-1]
c,o,w=py('average141.py','constants.txt',F/'1'); print(o,w); c,o2,w=py('own_fixed.py','tables.txt',F/'2'); print('own141 with the tolerance repaired, on the sums of the FIRST chain:\n',o2,w)
src=open('test_ym4_review141.template').read(); ns={'Path':Path,'sys':sys}; i=src.index('def need'); exec(src[i:src.index('def digest')],ns); i=src.index('def edited'); exec(src[i:src.index('SUMS = (')],ns)
def both(ch): return ('average141.py','constants.txt',F/'1') if ch==1 else ('own_fixed.py','tables.txt',F/'2')
for ch,kind,change,key,fac,end in ns['DATA']:
    p=F/str(ch)/(kind+'.txt'); g=p.read_bytes(); change(p,key,fac); c,_,w=py(*both(ch)); p.write_bytes(g); print('replay data ',ch,kind,key,fac,'refused as meant' if c and w.endswith(end) else 'PROBLEM: '+str(c)+' '+w)
for name,old,new,end in ns['CODE']:
    name2='own_fixed.py' if name=='own141.py' else name; t=ns['edited'](F,'damaged.py',Path(name2),old,new); c,_,w=py(t,*(both(1)[1:] if name[0]=='a' else both(2)[1:])); print('replay code ',name,old[:28],'refused as meant' if c and w.endswith(end) else 'PROBLEM: '+str(c)+' '+w)
for old,new in (("c3 ","c3 1\nc3 "),("LOOSE ","LOSE "),("BLOCKGRAD ","BLOCKGRAD 0\nX 1\nY ")):
    c,_,w=py('average141.py',ns['edited'](F,'damaged',Path('constants.txt'),old,new),F/'1'); print('replay const',old,'refused' if c else 'ACCEPTED',w)
# my own damages
def own(ch,name,fn,kinds=K,const=None):
    g={n:(F/str(ch)/(n+'.txt')).read_text() for n in kinds}
    for n in kinds: (F/str(ch)/(n+'.txt')).write_text(fn(g[n]))
    a=list(both(ch))
    if const: (F/'cc').write_text(const(Path(a[1]).read_text())); a[1]=F/'cc'
    c,_,w=py(*a); print('own damage, chain',ch,name,': refused, '+w if c else ': ACCEPTED')
    for n in kinds: (F/str(ch)/(n+'.txt')).write_text(g[n])
def sc(key,p,q=1): return lambda t:'\n'.join(r if r.split(' ')[0]!=key else r.rsplit(' ',1)[0]+' '+str(int(r.rsplit(' ',1)[1])*p//q) for r in t.split('\n'))
def drop(key):
    def f(t):
        r=t.split('\n'); k=[x for x in r if not x.startswith(key+' ')]; m=len(r)-len(k); return '\n'.join(('END %d'%(int(x.split()[1])-m)) if x.startswith('END') else ('ROWS %d'%(int(x.split()[1])-m)) if x.startswith('ROWS') else x for x in k)
    return f
ident=lambda t:t
own(1,'rows T1 of c3 left out, count corrected',drop('T1'),['c3']); own(1,'T1, T2, TR zero everywhere',lambda t:sc('T1',0)(sc('T2',0)(sc('TR',0)(t)))); own(1,'W, E1, SW zero',lambda t:sc('W',0)(sc('E1',0)(sc('SW',0)(t)))); own(1,'LAM zero',sc('LAM',0)); own(1,'TMAX zero in all',sc('TMAX',0)); own(1,'MU one percent in all',sc('MU',1,100)); own(1,'VS zero',sc('VS',0)); own(1,'A and PARTS and RESIDUAL all zero',lambda t:sc('A',0)(sc('PARTS',0)(sc('RESIDUAL',0)(t)))); own(1,'constants of links and squares halved',ident,const=lambda t:re.sub(r'(?m)^([icfks]\d) (\d+)$',lambda m:m[1]+' '+str(int(m[2])//2),t)); own(1,'head 1/30000 everywhere',lambda t:t.replace('B 3000','B 30000'))
own(2,'cubic_f left out of c3, count corrected',drop('cubic_f'),['c3']); own(2,'cubic_f, cubic_w, triple zero',lambda t:sc('cubic_f',0)(sc('cubic_w',0)(sc('triple',0)(t)))); own(2,'kappa zero',sc('kappa',0)); own(2,'mu one percent in all',sc('mu',1,100)); own(2,'head 1/30000 everywhere',lambda t:t.replace('BACKGROUND 3000','BACKGROUND 30000')); own(2,'constants of links halved',ident,const=lambda t:re.sub(r'(?m)^(CONST [ic]\d) (\d+)$',lambda m:m[1]+' '+str(int(m[2])//2),t))
