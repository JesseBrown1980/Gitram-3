# c_l and c_p from my own derivation; every link and square of one block (all faces/corners), window constants from a table
import itertools, math, sys, numpy as np
from collections import defaultdict
from geom import *
import const
KF='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt'
def run(kfile=KF,verbose=True,thP=None,thP2=None,**kw):
    out,V=const.main(kfile=kfile,**kw)
    X,al,Y,DB,fi,fc,delta,B,beta=[V[k] for k in ('X','al','Y','DB','fi','fc','delta','B','beta')]
    omrow,frow,comb,nrm,iscr,cen,face_of=[V[k] for k in ('omrow','frow','comb','nrm','iscr','cen','face_of')]
    kl,ks=out['_k']; thW=V['thW']; O=(0,0,0,0)
    J=1+X*X
    # window positions of a link/square of block 0: faces (axis mu, sign)
    def towin(x,axes,mu,sg):
        """window with axis mu; block 0 is the first block if sg=+1, second if -1"""
        y=list(x); y[0],y[mu]=y[mu],y[0]
        if sg<0: y[0]+=3
        ax=tuple(sorted({0:mu,mu:0}.get(a,a) for a in axes)); return tuple(y),ax
    def wins(x,axes):
        """windows containing the link/square"""
        xs=[x]; 
        for a in axes: xs=xs+[add(u,a) for u in xs]
        cs={cen(u) for u in xs}
        if len(cs)==1:
            c=cen(x); y=tuple(a-b for a,b in zip(x,c)); return [(mu,sg)+towin(y,axes,mu,sg) for mu in AX for sg in (1,-1)]
        if len(cs)==2:
            c=cen(x); d=[a for a in axes if cen(add(x,a))!=c][0]
            y=tuple(a-b for a,b in zip(x,c)); return [(d,1)+towin(y,axes,d,1)]
        return []
    def kL(x,i): return [kl[(y,ax[0])] for _,_,y,ax in wins(x,(i,))]
    def kS(x,ax2): return [ks[(y,ax)] for _,_,y,ax in wins(x,ax2)]
    keff=lambda L:1/sum(1/k for k in L)
    links=[(x,i) for x in itertools.product((-1,0,1),repeat=4) for i in AX]   # crossing: x_i=1
    def lrow(l,withy=True):
        x,i=l; r=[(J,omrow(x)),(J,omrow(add(x,i)))]
        if iscr(l) and withy: r.append((1/al,frow(face_of(l))))
        return comb(*r)
    cache={}
    def cl(l):
        c0=cen(l[0]); l0=(tuple(a-b for a,b in zip(l[0],c0)),l[1])
        if l0 not in cache:
            k=keff(kL(*l0)); cache[l0]=(k,J*J*k+X*X*nrm(lrow(l0))**2, X*nrm(comb((1,omrow(l0[0])),(1,omrow(add(l0[0],l0[1]))))))
        return cache[l0]
    ci=max(cl(l)[1] for l in links if not iscr(l)); cc=max(cl(l)[1] for l in links if iscr(l))
    ki=max(cl(l)[0] for l in links if not iscr(l)); kc=max(cl(l)[0] for l in links if iscr(l))
    Yp=X/al*nrm(frow((O,0)))
    out.update(c_int=ci,c_cr=cc,k_int=ki,k_cr=kc,Yp=Yp,sd_link=8*math.sqrt(max(ci,cc)/beta),R=V['R'])
    # squares
    dev=lambda x,a: .5*((0 if a==0 else abs(x[0]-1.5))+sum(abs(x[j]) for j in (1,2,3) if j!=a))   # window coordinates
    DW=1.01*(thP2 or thW)
    res={'corner':[], 'face':[], 'inside':[]}
    lt=thP or delta
    for x in itertools.product((-1,0,1),repeat=4):
        for a,b in itertools.combinations(AX,2):
            xa,xb,xab=add(x,a),add(x,b),add(add(x,a),b)
            l1,l2,l3,l4=(x,a),(xa,b),(xb,a),(x,b)
            cs={cen(u) for u in (x,xa,xab,xb)}
            typ={1:'inside',2:'face',4:'corner'}[len(cs)]
            corners=[(x,(l1,l2,l3,l4)),(xa,(l1,l4,l2,l3)),(xab,(l2,l1,l3,l4)),(xb,(l3,l2,l4,l1))]
            # structure per corner c: links adjacent to c and links opposite; pairs (adjacent, following)
            info={x:([(l1,l2),(l4,l3)]),xa:([(l1,l4),(l2,l3)]),xab:([(l2,l1),(l3,l4)]),xb:([(l3,l2),(l4,l1)])}
            route={x:[[]],xa:[[l1]],xb:[[l4]],xab:[[l1,l2],[l4,l3]]}
            cands=[]
            for c in (x,xa,xb,xab):
                e1=min(sum(math.sqrt(cl(l)[1]) for l in rr) for rr in route[c])*2/B
                adj=[p[0] for p in info[c]]; opp=[p[1] for p in info[c]]
                # step 2
                if typ=='corner':
                    e2=X/al*nrm(comb(*[(1,frow(face_of(l))) for l in (l1,l2,l3,l4)]))
                elif typ=='face':
                    w=wins(x,(a,b))[0]; d=w[0]; 
                    y,ax=w[2],w[3]
                    # crossing links along axis 0 of the window, sides along the other axis
                    o=[t for t in ax if t!=0][0]
                    A,Cc=(y,0),(add(y,o),0); B1,B2=(y,o),(add(y,0),o)
                    e2=(dev(*A)+dev(*Cc)+2*max(dev(*B1),dev(*B2)))*DB*Yp
                else: e2=0
                # step 3
                def ap(l):
                    return math.sqrt(cl(l)[1]) if not iscr(l) else math.sqrt(cl(l)[1])+Yp
                e3=X*sum(3*ap(l) for l in adj)+X*sum(ap(l) for l in opp)
                e4=2*lt*X*nrm(omrow(c)) if any(t-u for t,u in zip(c,cen(c))) else 0
                if typ=='corner': m=1.;e5=0
                else:
                    ws=wins(x,(a,b)); kk=[ks[(y,ax)] for _,_,y,ax in ws]
                    m=math.sqrt(keff(kk)); num=0;den=0
                    for (mu,sg,y,ax),k in zip(ws,kk):
                        c0=cen(x)
                        def tw(l):
                            yy=tuple(p-q0 for p,q0 in zip(l[0],c0)); u,v=towin(yy,(l[1],),mu,sg); return u,v[0]
                        ew=0
                        for (p,qq) in info[c]:
                            dp,dq=dev(*tw(p)),dev(*tw(qq))
                            ew+=(dp+2*dq)*DW*math.sqrt(cl(p)[0])+dq*DW*math.sqrt(cl(qq)[0])
                        num+=ew*ew/k; den+=1/k
                    e5=math.sqrt(num/den)
                tot=m+e1+e2+e3+e4+e5
                cands.append((tot,(m,e1,e2,e3,e4,e5),c,x,(a,b)))
            best=max(cands) if typ=='corner' else min(cands)
            res[typ].append(best)
    for t in res:
        z=max(res[t]); out['c_'+t]=z[0]**2; out['parts_'+t]=z[1:]
    out['sd_sq']=8*math.sqrt(max(out['c_corner'],out['c_face'],out['c_inside'])/beta); out['r']=V['r']
    return out,V
if __name__=="__main__":
    out,_=run()
    for k in ('k_int','k_cr','c_int','c_cr','Yp','sd_link','R','c_corner','parts_corner','c_face','parts_face','c_inside','parts_inside','sd_sq','r'): print(k,out[k])
