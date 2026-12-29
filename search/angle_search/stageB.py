# fixed rational parameters; average the splittings along the mirror iteration; pair splittings in certifiable form at smoothed checkpoints
import sys, model_b as MB; from model_b import *; import cliff; cliff.P3d=P3d; import spin; spin.P3d=P3d
def rounded(o):
    # shares: exact partition in units 1e-6
    x=np.rint(o['x']*1e6).astype(object); return x
def fix_partition(x):
    """integers over 1e6 satisfying the partition rows exactly"""
    from itertools import product as pr
    z=np.rint(np.asarray(x,float)*1e6).astype(int); A=np.rint(Aeq).astype(int); want=np.r_[np.full(len(PS),10**6),np.zeros(len(PL_),int)]
    rng=np.random.default_rng(0)
    for _ in range(200000):
        d=want-A@z
        if not d.any(): return z
        r=rng.choice(np.flatnonzero(d)); c=rng.choice(np.flatnonzero(A[r])); s=int(np.sign(d[r])); z[c]+=s
    raise SystemExit("partition")
def run(o,inv,rr,its,burn,eta,pairs_at,mix=.01):
    ch=Charges(inv,rr); d=ch.d; x,Y,Q=o['x'],o['Y'],o['Q']; Qf=Qt(Q); LY=LAM.T@Y; X0=X_of(x,ch.f)+Qf+LY+LY.T; H=o['H']; w=o['w']; Cbar=o['C']
    ST=np.zeros((R_,n,n)); SM=np.zeros((n,n)); SP=np.zeros((R_,n,n)); cT=0; cP=0; L2=None; CC=np.zeros((n,n)); Bs=[None]*R_
    A_f=[]
    for q in range(R_):
        u=U[q]; B_=EU[q]@np.vstack([Y,Qf]); B_[:,u]+=(ch.f*sum(x[c]*CSU[q][c] for c in range(ns))+x[kr[q]]*JU[q])/2; A_f.append(B_)
    L2=ch.loss(Cbar,x,Y,Qf)[0]; T0=time.time()
    for it in range(its):
        ev,V=la.eigh(H); D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); D=(1-mix)*D+mix/n*np.eye(n); C=w@D@w; C=(C+C.T)/2; r,ri=sq(C); T=np.zeros((n,n))
        if it%4==0: Mw=ri@(ch.mu*absK(r@PM@r)[0])@ri
        if it%pairs_at==0:
            now=[ri@cliff.solve(q,r,ri,50)[0]@ri for q in range(R_)]; Pw=ch.mu*d*sum(c*S for c,S in zip(cnt,now))
            if it>=burn:
                for q in range(R_): SP[q]+=now[q]
                cP+=1
        for q in range(R_):
            u=U[q]; k=len(u); r1=r[:,u]; r2=r@A_f[q].T
            if 2*k<n: Qo,Ro=np.linalg.qr(np.hstack([r1,r2])); a,_=absK(Ro[:,:k]@Ro[:,k:].T-Ro[:,k:]@Ro[:,:k].T); G=ri@Qo; S=(G@a)@G.T
            else: K=r1@r2.T; a,_=absK(K-K.T); S=ri@a@ri
            T+=d*cnt[q]*S
            if it>=burn: ST[q]+=S
        if it>=burn: SM+=Mw; cT+=1; CC+=C/np.trace(C)
        Gm=X0-sym(T+Mw+Pw+L2); Gm=(Gm+Gm.T)/2; AV=Gm if it==burn or it==0 else AV+Gm; H=H+eta/(1+it/60)**.5*(w@Gm@w)
        if it%20==19: print("   ",it+1,"worst case",round(float(np.sum(C*Gm)/np.trace(C)),4),"average margin",round(la.eigvalsh(AV)[0]/(it+1 if it<burn else it-burn+1),4),round(time.time()-T0),flush=True)
        if it==burn: L2=ch.loss(C*.5/np.trace(C)+.5*Cbar/np.trace(Cbar),x,Y,Qf)[0]; Cw=C*.5/np.trace(C)+.5*Cbar/np.trace(Cbar)
    ST/=cT; SM/=cT; SP/=cP; Cb=CC/cT; L2=ch.loss(Cb,x,Y,Qf)[0]; tot=X0-sym(d*sum(c*S for c,S in zip(cnt,ST))+SM+ch.mu*d*sum(c*S for c,S in zip(cnt,SP))+L2); m=la.eigvalsh((tot+tot.T)/2)[0]; print("margin with certifiable splittings",round(m,5),flush=True)
    return dict(ST=ST,SM=SM,SP=SP*ch.mu*d,Cb=Cb,x=x,Y=Y,Q=Q,margin=m,inv=inv,rr=rr,H=H,w=w)
if __name__=="__main__":
    o=pickle.load(open(sys.argv[1],'rb')); MB.RHO=float(sys.argv[5]); z=fix_partition(o['x']); o['x']=z/1e6; print("partition",np.abs(Aeq@o['x']-np.r_[np.ones(len(PS)),np.zeros(len(PL_))]).max()); o['Y']=np.rint(o['Y']*1e6)/1e6; o['Q']=projQ(np.rint(o['Q']*1e6/8)*8/1e6); b=run(o,int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[6]),int(sys.argv[7]),.06,int(sys.argv[8])); pickle.dump(b,open(sys.argv[4],'wb'))
