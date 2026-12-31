"""more damages, same harness; both programs are asked for the SAME surplus here"""
import sys,os,time; sys.path.insert(0,'/home/claude/readers31/B/work/dmg')
import table_damage as T
def run(name,k,what,f,inv=None,mux=None,sur=None):
    tab,i0,m0=T.TB[k]; t=T.lines(k); f(t); sur=int(t['surplus']) if sur is None else sur; t['surplus']=str(sur); p=T.T/'x.txt'; p.write_text(''.join(a+('|'+b if b or not a.startswith('#') else '')+'\n' for a,b in t.items()))
    m=T.make(inv or i0,mux or m0,sur,'x'); o=sys.stdout; sys.stdout=open(os.devnull,'w'); s=time.time()
    try: a=T.one(m[0],str(p),what,sur); b=T.two(m[1],str(p),what,sur)
    finally: sys.stdout=o
    print('%-78s first: %-50s second: %s  (%d s)'%(name,a,b,time.time()-s),flush=True)
big=lambda v:max(range(len(v)),key=lambda i:abs(int(v[i])))
def half(key): 
    def f(t): v=t[key].split(); i=big(v); v[i]=str(int(v[i])//2); t[key]=' '.join(v)
    return f
def digit(key,n):
    """change the leading digit of the n-th number of a splitting by one unit of the leading place"""
    def f(t):
        s=t[key]; d="0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-"; j=3*n; c=d.index(s[j]); t[key]=s[:j]+d[c+8 if c<40 else c-8]+s[j+1:]
    return f
no=lambda t:None
run('table of 1/72: angle 1/71, multiplier splitting','72','multiplier',no,inv=71)
run('table of 1/72: angle 1/71, pair splitting 0','72',('pair',0),no,inv=71)
