# the draft's own closing program close145.step, with the sums of every orientation: a bound has to hold for all 16
import sys, importlib.util
spec=importlib.util.spec_from_file_location("c145","copy/close145.py"); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
base=m.read("copy/EXPECTED-TABLES.txt")
O={}
for line in open("orient.txt"):
    t=line.split()
    if t[0]=="NAME": cur=O.setdefault(t[1],{}).setdefault(int(t[2]),{})
    elif t[0]=="WAY": cur["WAY",int(t[1])]=tuple(map(int,t[2:]))
    else: cur[t[0]]=tuple(map(int,t[1:]))
# control: orientation 0 is exactly the draft's table
for k in base:
    for key,v in O[k][0].items():
        assert base[k][key]==v,(k,key)
print("orientation 0 = draft's table, exactly")
def tables():
    out=[]
    for sg in range(16):
        T={k:dict(base[k]) for k in base}
        for k in base: T[k].update(O[k][sg])
        out.append(T)
    return out
TT=tables(); orig=m.step
def step(d,rho,phi,sig):
    rs=[]
    for T in TT:
        m.TABLE=T; rs.append(orig(d,rho,phi,sig))
    mx=lambda i:[max(r[i][k] for r in rs) for k in range(len(rs[0][i]))]
    worst=max(rs,key=lambda r:sum(r[4]))
    return mx(0),mx(1),mx(2),rs[0][3],worst[4],rs[0][5]
m.step=step
m.TABLE=base
for inv in map(int,sys.argv[1:] or ["2500","10000","60000","300000000"]):
    try: m.solve(inv)
    except ValueError as e: print(inv,"refused:",e)
