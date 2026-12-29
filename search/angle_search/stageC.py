# fixed rational parameters; the splittings are combined with the best weights (a small linear program), not with equal ones
import sys, model_b as MB; from model_b import *; import cliff; cliff.P3d=P3d; import spin; spin.P3d=P3d
from stageB import fix_partition
import sdp; sdp.P3d=P3d
def run(o,inv,rr,its,eta,pairs_at,every=2,mix=.01):
    ch=Charges(inv,rr); d=ch.d; x,Y,Q=o['x'],o['Y'],o['Q']; Qf=Qt(Q); LY=LAM.T@Y; X0=X_of(x,ch.f)+Qf+LY+LY.T; H=o['H']; w=o['w']; Cb=o['Cb'] if 'Cb' in o else o['C']; Cb=Cb/np.trace(Cb); A_f=[]
    for q in range(R_):
        u=U[q]; B_=EU[q]@np.vstack([Y,Qf]); B_[:,u]+=(ch.f*sum(x[c]*CSU[q][c] for c in range(ns))+x[kr[q]]*JU[q])/2; A_f.append(B_)
    T0=time.time(); rounds=4; out=None
    for rd in range(rounds):
        L2=ch.loss(Cb,x,Y,Qf)[0]; keep=[]; cols=[]; PR=[]; CC=np.zeros((n,n))
        for it in range(its):
            ev,V=la.eigh(H); D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); D=(1-mix)*D+mix/n*np.eye(n); C=w@D@w; C=(C+C.T)/2; r,ri=sq(C); T=np.zeros((n,n)); Ss=[]
            if it%4==0: Mw=ri@(ch.mu*absK(r@PM@r)[0])@ri
            if it%pairs_at==0: now=np.array([ri@sdp.certifiable(q,r,ri)[0]@ri for q in range(R_)]); PR.append(now.astype(np.float32)); Pw=ch.mu*d*sum(c*S for c,S in zip(cnt,now))
            for q in range(R_):
                u=U[q]; k=len(u); r1=r[:,u]; r2=r@A_f[q].T
                if 2*k<n: Qo,Ro=np.linalg.qr(np.hstack([r1,r2])); a,_=absK(Ro[:,:k]@Ro[:,k:].T-Ro[:,k:]@Ro[:,:k].T); G=ri@Qo; S=(G@a)@G.T
                else: K=r1@r2.T; a,_=absK(K-K.T); S=ri@a@ri
                T+=d*cnt[q]*S; Ss.append(S.astype(np.float32))
            Gm=X0-sym(T+Mw+Pw+L2); Gm=(Gm+Gm.T)/2; H=H+eta/(1+it/60)**.5*(w@Gm@w); CC+=C/np.trace(C)
            if it%every==0: keep.append((np.array(Ss),Mw.astype(np.float32),len(PR)-1)); cols.append(Gm.astype(np.float32))
            if it%20==19: print("   ",rd,it+1,"worst case",round(float(np.sum(C*Gm)/np.trace(C)),4),"smallest of this one",round(la.eigvalsh(Gm)[0],4),round(time.time()-T0),flush=True)
        b,wt=combine(cols,150); wt=np.maximum(wt,0); wt/=wt.sum(); print("round",rd,"best combination",round(float(b),5),"uses",int((wt>1e-6).sum()),flush=True)
        ST=sum(a*k[0].astype(float) for a,k in zip(wt,keep) if a>0); SM=sum(a*k[1].astype(float) for a,k in zip(wt,keep) if a>0); SP=sum(a*PR[k[2]].astype(float) for a,k in zip(wt,keep) if a>0)
        tot=X0-sym(d*sum(c*S for c,S in zip(cnt,ST))+SM+ch.mu*d*sum(c*S for c,S in zip(cnt,SP))+L2); m=la.eigvalsh((tot+tot.T)/2)[0]; print("margin with certifiable splittings",round(m,5),flush=True)
        if out is None or m>out['margin']: out=dict(ST=ST,SM=SM,SP=SP*ch.mu*d,Cb=Cb,x=x,Y=Y,Q=Q,margin=m,inv=inv,rr=rr,H=H,w=w)
        Cb=.5*Cb+.5*CC/its; Cb/=np.trace(Cb)
    return out
if __name__=="__main__":
    o=pickle.load(open(sys.argv[1],'rb')); MB.RHO=float(sys.argv[5])
    if 'Cb' not in o: z=fix_partition(o['x']); o['x']=z/1e6; o['Y']=np.rint(o['Y']*1e6)/1e6; o['Q']=projQ(np.rint(o['Q']*1e6/8)*8/1e6)
    b=run(o,int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8])); pickle.dump(b,open(sys.argv[4],'wb')); print('final margin',b['margin'])
