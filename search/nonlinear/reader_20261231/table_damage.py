"""damages of tables, angle, room and surplus.  Every damage goes through the generated programs themselves (window133/recon135 text),
but only through the test that it can touch (window, multiplier, or one class), so that one damage costs a minute instead of ten.
usage: python3 table_damage.py TABLEKEY list-of-names|all"""
import importlib.util, os, subprocess, sys, time
from pathlib import Path
R=Path('/home/claude/readers31/B/work/run'); A=Path('/home/claude/readers31/B/work/gr3/search/angle_search'); T=Path('/home/claude/readers31/B/work/dmg/tmp'); T.mkdir(exist_ok=True)
TB={'48':('s48_room1100',48,1100),'60':('s60_room1100',60,1100),'72':('s72_room1120',72,1120)}
def lines(k): return dict((l.split('|',1) if '|' in l else (l,'')) for l in (R/(TB[k][0]+'.txt')).read_text().splitlines())
def make(inv,mux,sur,tag):
    w,r=T/('w%s.py'%tag),T/('r%s.py'%tag)
    subprocess.run([sys.executable,'make_window.py',str(inv),'1','10000','97',str(w)],cwd=A,env=dict(os.environ,MU='sharp',MUX=str(mux)),check=True)
    subprocess.run([sys.executable,'make_recon.py',str(inv),str(mux),str(sur),str(r)],cwd=A,check=True)
    o=[]
    for f in (w,r):
        sp=importlib.util.spec_from_file_location(f.stem,f); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); o.append(m)
    return o
def one(m,tab,what,sur):
    """first program"""
    try:
        t=m.read_table(tab); M=m.Model(t)
        if what=='window': m.main(tab,True); return 'accepted'
        if what=='multiplier':
            S=m.splitting(M.group,m.ints(t["scale multiplier"]),t["multiplier"]); m.need(m.hermitian(S,M.multiplier(),m.ROOM["plaquette"]),"multiplier splitting"); return 'accepted'
        kind,k=what; r,images,stab=M.orbits[k]; g=[M.group[x] for x in stab]
        S=m.splitting(g,m.ints(t["scale %s %d"%what]),t["%s %d"%what])
        if kind=='plaquette': m.need(m.hermitian(S,M.plaquette(r),m.ROOM["plaquette"]),"plaquette splitting %d"%k)
        else:
            a,b,c,d=M.insertion(r); m.need(m.sector(S,a,b,c,d,1,m.ROOM["pair"]) and m.sector(S,a,b,c,d,-1,m.ROOM["pair"]),"pair splitting %d"%k)
        return 'accepted'
    except Exception as e: return 'refused (%s: %s)'%(type(e).__name__,str(e)[:40])
def two(m,tab,what,sur):
    """second program: the tests that are not touched are answered with yes"""
    try:
        P=m.Proof(tab)
        class Stop(Exception): pass
        h0,p0,n=P.hermitian_ok,P.pair_ok,[0]
        def h(c,f,res):
            k=n[0]//2 if n[0]<30 else 'm'; n[0]+=1
            if what==('plaquette',k) or (what=='multiplier' and k=='m'):
                m.sure(h0(c,f,res),'candidate'); raise Stop
            return True
        def p(c,f):
            k=n[0]//2; n[0]+=1
            if what==('pair',k): m.sure(p0(c,f),'candidate'); raise Stop
            return True
        P.hermitian_ok,P.pair_ok=h,p
        if what=='window' or what=='multiplier':                                     # the forms are not needed when their test is skipped
            P.form=lambda k:None; P.insertion=lambda k:None
        try: P.run(m.ceil(sur*m.U,10**11))
        except Stop: pass
        return 'accepted'
    except Exception as e: return 'refused (%s: %s)'%(type(e).__name__,str(e)[:40])
def num(t,key,i,f):
    v=t[key].split(); v[i]=str(f(int(v[i]))); t[key]=' '.join(v)
def D(k):
    tab,inv,mux=TB[k]; sur=int(lines(k)['surplus']); o=lines({'48':'60','60':'72','72':'60'}[k])
    def ch(key,pos,new):
        def f(t): s=t[key]; assert s[pos]!=new; t[key]=s[:pos]+new+s[pos+1:]
        return f
    X=[('undamaged','window',{},None),
     ('surplus + 0.003','window',{'sur':sur+3*10**8},lambda t:t.__setitem__('surplus',str(sur+3*10**8))),
     ('angle: denominator - 1','window',{'inv':inv-1},None),
     ('angle: denominator - 2','window',{'inv':inv-2},None),
     ('room + 0.02, multiplier splitting','multiplier',{'mux':mux+20},None),
     ('room + 0.02, window','window',{'mux':mux+20},None),
     ('room + 0.05, window','window',{'mux':mux+50},None),
     ('reference share 1/50 -> 3/50','window',{},lambda t:t.__setitem__('reference','60 1000')),
     ('one link share - 20000','window',{},lambda t:num(t,'links',6,lambda v:v-20000)),
     ('one link share + 60000','window',{},lambda t:num(t,'links',7,lambda v:v+60000)),
     ('one square share + 1','window',{},lambda t:num(t,'squares',5,lambda v:v+1)),
     ('one square share moved by 30000 without its partner','window',{},lambda t:num(t,'squares',9,lambda v:v-30000)),
     ('multiplier y0 of the mean condition: largest number with the other sign','window',{},lambda t:num(t,'multipliers',max(range(len(t['multipliers'].split())),key=lambda i:abs(int(t['multipliers'].split()[i]))),lambda v:-v)),
     ('one amplitude x 4','window',{},lambda t:num(t,'amplitudes',4,lambda v:4*v)),
     ('one lending number + 40000','window',{},lambda t:num(t,'lending',0,lambda v:v+40000)),
     ('scale of plaquette splitting 0: first number halved','window',{},lambda t:num(t,'scale plaquette 0',0,lambda v:v//2)),
     ('the same, its own test',('plaquette',0),{},lambda t:num(t,'scale plaquette 0',max(range(459),key=lambda i:int(t['scale plaquette 0'].split()[i])),lambda v:v//2)),
     ('pair splitting 3 taken from class 4',('pair',3),{},lambda t:(t.__setitem__('pair 3',t['pair 4']),t.__setitem__('scale pair 3',t['scale pair 4']))),
     ('multiplier splitting of the other table','multiplier',{},lambda t:(t.__setitem__('multiplier',o['multiplier']),t.__setitem__('scale multiplier',o['scale multiplier']))),
     ('line "curls" missing','window',{},lambda t:t.pop('curls')),
     ('whole table of the other angle, window','window',{},lambda t:(t.clear(),t.update(o))),
     ('surplus negative (-1)','window',{'sur':-1},lambda t:t.__setitem__('surplus','-1')),
     ('FORGED: all curl amplitudes -10^9, surplus 0.5 claimed','window',{'sur':5*10**10},lambda t:(t.__setitem__('curls',' '.join(['-1000000000']*15)),t.__setitem__('surplus',str(5*10**10)))),
     ('FORGED: mean amplitude negative, surplus + 0.003','window',{'sur':sur+3*10**8},lambda t:(t.__setitem__('mean amplitude','-'+t['mean amplitude']),t.__setitem__('surplus',str(sur+3*10**8)))),
     ('FORGED: reference 20 / -1000 (share -1/50)','window',{},lambda t:t.__setitem__('reference','20 -1000')),
     ('FORGED: angle 1/%d with surplus -5'%(inv-8),'window',{'inv':inv-8,'sur':-5*10**11},lambda t:t.__setitem__('surplus',str(-5*10**11)))]
    return X
if __name__=='__main__':
    k=sys.argv[1]; tab,inv,mux=TB[k]; names=sys.argv[2:]
    for i,(name,what,par,f) in enumerate(D(k)):
        if names!=['all'] and str(i) not in names: continue
        t=lines(k); 
        if f: f(t)
        p=T/('t%s.txt'%k); p.write_text(''.join(a+('|'+b if b or not a.startswith('#') else '')+'\n' for a,b in t.items())); sur=par.get('sur',int(lines(k)['surplus']))
        m=make(par.get('inv',inv),par.get('mux',mux),sur,k); t0=time.time(); out=sys.stdout; sys.stdout=open(os.devnull,'w')
        try: a=one(m[0],str(p),what,sur); t1=time.time(); b=two(m[1],str(p),what,sur)
        finally: sys.stdout=out
        print('%2d %-72s first: %-52s second: %s   (%d s, %d s)'%(i,name,a,b,t1-t0,time.time()-t1),flush=True)
