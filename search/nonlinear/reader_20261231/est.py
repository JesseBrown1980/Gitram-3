"""single estimates of section 4 at the new constants: largest quotients (value / bound) with pushed fields.  Side 6."""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
import th2; from th2 import *
def ad(a): x,y,z=a.T; o=0*x; return 2*np.stack([np.stack([o,-z,y],-1),np.stack([z,o,-x],-1),np.stack([-y,x,o],-1)],-2)
def Jm(a):
    """(1-exp(-ad a))/ad a per link"""
    A=ad(a.reshape(-1,3)); t=np.eye(3)[None]*np.ones((len(A),1,1)); s=t.copy()
    for k in range(1,14): t=-t@A/(k+1); s=s+t
    return s
ap=lambda M,v:np.einsum('lij,lj->li',M,v.reshape(-1,3)).reshape(-1)
def main():
    L=Lat(6); O=Ops(L); rng=np.random.default_rng(5); nl=norms
    for name in sys.argv[1:]:
        inv,R,ci,cc=SETS[name]; q=dict(K.SET[name]); ok,c=K.run(q); d=1/q['inv']; Xa=q['Xa']
        mus=c['mus']; al=c['al']; M1=c['M1']; nb,mb=K.nb,K.mb
        f=np.load('bg_%d_random.npz'%inv); Ch=Chart(L,O,f['U'],f['C']); Ch.at(np.zeros(O.n)); mu0=Ch.mu.copy(); A0=Ch.A.copy(); TU=L.T(Ch.U)
        # per link n, m of the text: from the block tables
        n_l=np.zeros(L.E); m_l=np.zeros(L.E); lab={(s_,a):i for i,(s_,a) in enumerate(K.L)}
        sh=np.zeros(L.E,int)
        for l in range(L.E):
            x,a=divmod(l,4); o=tuple(L.off[x])
            if L.internal[l]: i=lab[o,a]; n_l[l]=nb[i]; m_l[l]=mb[i]; sh[l]=K.far[i]
            else:
                t=list(o); t[a],t[0]=t[0],t[a]; n_l[l]=K.n[tuple(t),0]; m_l[l]=K.m[tuple(t),0]
        G=24+mus*n_l+M1*m_l; out={}
        def rec(k,v):
            if v>out.get(k,-1): out[k]=v
        H0=lambda v:np.asarray(O.hvp(Ch.U,Ch.C,Ch.z0,jnp.array(mu0),jnp.array(v)))
        targets=[('random',None)]
        pick=lambda cond:rng.choice(np.nonzero(cond)[0])
        for lb,cond in (('shell1',L.internal&(sh==1)),('shell2',L.internal&(sh==2)),('shell4',L.internal&(sh==4)),('crossing',~L.internal)):
            l=pick(cond); e=np.zeros(O.n); e[3*l+rng.integers(3)]=1; targets.append((lb,e))
        e=np.zeros(12*L.nc); e[5]=1; targets.append(('multiplier',e))
        for lb,e in targets:
            t0=time.time(); Ch.at(np.zeros(O.n))
            if e is None: v=rng.normal(size=O.n)
            elif lb=='multiplier': v=H0(Ch.tau@(Ch.Ai@e))
            else: v=H0(Ch.dw(e))
            z=push(Ch,v,R); Ch.at(z); X=nl(L,Ch.a).max(); W=O.up(Ch.U,Ch.ja)
            rec('|a|/Xa',X/Xa); rec('lift |y| / bound',nl(L,Ch.y).max()/(K.EP2*X*R/al)); rec('|A(a)-A(0)| / E|P| X',max(np.linalg.norm((Ch.A-A0)[3*i:3*i+3,3*i:3*i+3],2) for i in range(4*L.nc))/(K.EP*X))
            rec('|mu(W)| / bound',nl(L,Ch.mu).max()/c['muW']); rec('|mu(W)-mu(U)| / M1 X',nl(L,Ch.mu-mu0).max()/(M1*X)); rec('angle of W / delta',L.angles(np.asarray(W)).max()/d)
            gr=nl(L,Ch.r)/(G*X); rec('gradient internal',gr[L.internal].max()); rec('gradient crossing',gr[~L.internal].max())
            # change of slice, for the direction w: random and one aligned with sigma
            TW=L.T(W); ja=Jm(Ch.a); B,row=L.slice_rows(W); 
            # gauge derivative D_W omega: -Ad(W^-1) om_x + om_y  on every link
            Winv=np.swapaxes(Rm(np.asarray(W)).reshape(-1,3,3),1,2); xs=np.arange(L.E)//4; ys=np.stack(L.f,1).reshape(-1)
            def D(om): om=om.reshape(-1,3); return (om[ys]-np.einsum('lij,lj->li',Winv,om[xs])).reshape(-1)
            sit=np.array(sorted(row,key=row.get)); 
            r_,c_,v_=[],[],[]
            for l in range(L.E):
                for s_,M_ in ((xs[l],-Winv[l]),(ys[l],np.eye(3))):
                    if s_ in row:
                        for i in range(3):
                            for j in range(3): r_.append(3*l+i); c_.append(3*row[s_]+j); v_.append(M_[i,j])
            Dm=sp.csr_matrix((v_,(r_,c_)),shape=(O.n,3*len(row))); lu=sla.splu((B@Dm).tocsc())
            H=lambda v:np.asarray(O.hvp(jnp.array(W),Ch.C,Ch.z0,Ch.jmu,jnp.array(v)))
            gv=np.asarray(O.dlag(jnp.array(W),Ch.C,Ch.z0,Ch.jmu))
            w=Ch.P(rng.normal(size=O.n))
            for k in range(3):
                w=w/np.linalg.norm(w); a1=Ch.dw(w); xi=ap(ja,a1); om=-lu.solve(B@xi); Dom=Dm@om; hat=xi+Dom
                if k==0: rec('residual of the two conditions at W (should be 0)',max(abs(B@hat).max(),abs(np.asarray(O.jvpg(jnp.array(W),Ch.C,Ch.z0,jnp.array(hat)))).max()))
                on=np.zeros(L.V); on[sit]=np.linalg.norm(om.reshape(-1,3),axis=1); sig=on[xs]+on[ys]; gam=G*X*(1+X*X); xn=nl(L,xi); wn=nl(L,w)
                rec('T_W xi - T_U w / C X|w|',(np.linalg.norm(np.einsum('lij,lj->li',TW,xi.reshape(-1,3))-np.einsum('lij,lj->li',TU,w.reshape(-1,3)),axis=1)[L.internal]/((2*((250/249)*(2*sh-1)+1)/sqrt_(3.998)+1)*X*wn)[L.internal]).max() if True else 0)
                rec('|omega| / X Omega |w| (norms)',np.linalg.norm(om)/(c['Om']*X*np.linalg.norm(w[np.repeat(L.internal,3)])))
                loss=xi@H(xi)-hat@H(hat); rec('change of slice / step 5',abs(loss)/(gam@(2*xn*sig+3*sig**2)))
                t=Dom.reshape(-1,3)*1.; omv=np.zeros((L.V,3)); omv[sit]=om.reshape(-1,3); plus=omv[ys]+np.einsum('lij,lj->li',Winv,omv[xs])
                br=2*np.cross(xi.reshape(-1,3),plus).reshape(-1); lhs=xi@H(Dom); rhs=.5*gv@br; rec('identity of step 5, relative error',abs(lhs-rhs)/abs(rhs))
                a1n=nl(L,a1); an=nl(L,Ch.a); h=1e-3; Rn=(ap(Jm(Ch.a+h*a1),a1)-ap(Jm(Ch.a-h*a1),a1))/(2*h); rec('|R| / 0.7|a||a1|^2',(nl(L,Rn)/(.7*an*a1n**2+1e-300)).max())
                # push w: gradient of the first-order loss 2 D2L[xi, D om]
                w=Ch.P(Ch.dwT(ap(np.swapaxes(ja,1,2),H(Dom)))*np.sign(loss)*-1) if k<2 else w
        print('==',name,'random background, fields: random and pushed for a gradient component on shells 1, 2, 4, on a crossing link, and for a multiplier')
        for k,v in out.items(): print('   %-52s %.4g'%(k,v))
        sys.stdout.flush()
if __name__=='__main__': main()
