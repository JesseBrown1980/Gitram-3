import json, numpy as np, sys
pj=json.load(open("paths.json")); Q=np.array(pj["Q"]); cn=[(np.array(k),v) for k,v in pj["c"]]
M=sys.argv[2] if len(sys.argv)>2 else "9"
def load(k):
    L=open(f"r_{M}_{k}.txt").read().split("\n"); h=L[0].split(); d=dict(G=float(h[5]),D=float(h[7]))
    d["CW"]=np.array(L[1].split()[1:],float); d["W1"]=np.array(L[2].split()[1:],float); d["sg"]=[]
    for s in range(16):
        a=np.array([x.split() for x in L[4+10*s:13+10*s]],float); d["sg"].append((a[:,0],a[:,1:9],a[:,9:17]))
    return d
R=[load(k) for k in range(17)]
# link kinds of each square kind
def quad(k):
    n=k%3
    if k<3: return [n,n,n+1,n+1]
    if k<6: return [4+n,4+n+1,n+1,n+1]
    return [4+n+1]*4
quads=[quad(k) for k in range(9)]
def sums(delta,rho,phi,sig,mode,detail=False):
    # rho[9], phi[3], sig[8] absolute numbers
    # shift
    s=0
    for it in range(50):
        bb=sig.copy(); bb[4:]+=s
        E=0;Kmax=0
        for n,v in cn:
            K=n@bb; E+=v*(1.1*0.5*(K*K-n@(bb*bb))+K**3/6); Kmax=max(Kmax,K)
        s=E
    th=np.zeros(9); el=np.zeros(9)
    for k in range(9):
        b=np.array([bb[j] for j in quads[k]]); e2=(b.sum()**2-(b*b).sum())/2
        el[k]=1.1*e2
        if k>=6: el[k]+=1.1*delta*b.sum()+4*s; th[k]=phi[k-6]+el[k]
        else: th[k]=rho[k]+el[k]
    thc=th[6:].max(); thf=th[3:6].max()
    lin=np.concatenate([rho[:6],phi])
    force=54*thc+108*(bb[4:].max()+bb[:4].max())*thf
    sp=Q@bb/(1-Kmax)
    out=np.zeros(20); det=[]
    for o in range(20):
        r=R[o] if o<17 else R[o-3]   # 0..7 links, 8..16 squares Db, 17..19 Db+F corners
        src=(r["D"] if o>=17 else r["G"])*delta
        p3=(th**3/6)@r["CW"]; p4=el@r["CW"]; p5=force*(r["W1"]@sp)
        best=None
        for sg in (range(16) if mode=="max" else [0]):
            F1,T2,F2=r["sg"][sg]
            p2=th@(T2@bb); p6=1.005*delta*(F1@lin+ (F2@sig).sum())
            if best is None or p2+p6>sum(best): best=(p2,p6)
        out[o]=src+best[0]+best[1]+p3+p4+p5; det.append([src,best[0],p3,p4,p5,best[1]])
    return out,th,s,np.array(det)
def solve(delta,mode):
    x=np.zeros(20)
    for it in range(400):
        y,th,s,det=sums(delta,x[8:17],x[17:20],x[:8],mode)
        if max(y)>20*delta: return None
        if np.abs(y-x).max()<1e-12*delta: break
        x=y
    return x/delta,th/delta,s/delta,det/delta
if __name__=="__main__":
    np.set_printoptions(precision=4,suppress=True,linewidth=160)
    for d in [float(eval(t)) for t in sys.argv[1].split(",")]:
        for mode in ("sg0","max"):
            r=solve(d,mode)
            if r is None: print(1/d,mode,"does not close"); continue
            x,th,s,det=r
            print(f"1/{1/d:.0f} {mode}: links {x[:8]} \n  squares {x[8:17]} phi {x[17:]} \n  theta {th} s {s:.4f}\n  k2 parts(src,way,sine,log,shift,frames) {det[16]}\n  k2+F {det[19]}")
