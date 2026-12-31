# estimate (3) and the entrywise bounds of D_W omega on one block, at pushed points of Omega; W from push_random.npz and a point pushed for the frames
import sys, time, math
from num import *
from const import main as cmain
import const, geom
f=Field('random'); L=f.L;O=f.O;Ch=f.Ch;n=O.n
o,V=cmain(Xinv=1/(X0*(1+1e-6)),kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt')
Lk,NC,ix,Om,C,q=V['L'],V['NC'],V['ix'],V['Om'],V['C'],V['q']; Bm=np.kron(V['Bm'],np.eye(3))
def J(a):
    K=np.zeros((3,3)); K[0,1],K[0,2],K[1,0],K[1,2],K[2,0],K[2,1]=-a[2],a[1],a[2],-a[0],-a[1],a[0]; K*=2; out=np.zeros((3,3)); t=np.eye(3)
    for k in range(1,16): out+=t/math.factorial(k); t=-t@K
    return out
def block(c,U,W,a):
    """matrices on block c: w_int -> T_W xi - T_U w, G_W, and the solution omega"""
    TU=RU[0]; TW=L.T(jnp.array(W)); fr=L.frames(jnp.array(W)); n3=216*3
    E=np.zeros((n3,n3)); TT=np.zeros((n3,n3)); Gm=np.zeros((n3,240)); c0=np.array(L.sites[L.centres[c]])
    for k,(x,i) in enumerate(Lk):
        gx=L.id[tuple((c0+np.array(x))%6)]; gy=L.f[i][gx]; l=4*gx+i; R=TW[l]; Ja=J(a.reshape(-1,3)[l])
        E[3*k:3*k+3,3*k:3*k+3]=R@Ja-TU[l]; TT[3*k:3*k+3,3*k:3*k+3]=TU[l]
        y=geom.add(x,i); Ux=Rm(np.asarray(W)[gx,i]).T
        if x in ix: Gm[3*k:3*k+3,3*ix[x]:3*ix[x]+3]=R@Ux@Rm(fr[gx]).T
        if y in ix: Gm[3*k:3*k+3,3*ix[y]:3*ix[y]+3]=-R@Rm(fr[gy]).T
    return E,TT,Gm
RU=[L.T(Ch.U)]
def test(z,name):
    Ch.at(z); W=np.asarray(O.up(Ch.U,Ch.ja)); res=[]
    for c in range(0,16,5):
        E,TT,Gm=block(c,Ch.U,W,Ch.a)
        # b0 = T_U w lies in ker B*: basis via projection
        Pk=np.eye(648)-Bm@np.linalg.solve(Bm.T@Bm,Bm.T)
        S=-np.linalg.solve(Bm.T@Gm,Bm.T@E@TT.T)@Pk            # omega as a function of b0
        nD=np.linalg.norm(Gm@S,2)/(q*X0); eC=max(np.linalg.norm(E[3*k:3*k+3,3*k:3*k+3],2)/(C[k]*X0) for k in range(216))
        # entrywise: |omega_i| <= X sum Om |w|; test with the worst direction for each site: sum_k |S_ik| (operator norms) is an upper bound of the true ratio only; use random+sign ascent
        best=0
        for i in range(0,80,7):
            for u in np.eye(3):
                g=Pk@(S[3*i:3*i+3].T@u)
                for _ in range(3):
                    v=g.reshape(-1,3); v=v/np.maximum(np.linalg.norm(v,axis=1,keepdims=True),1e-30); b=Pk@v.reshape(-1); om=np.linalg.norm(S[3*i:3*i+3]@b); best=max(best,om/(X0*Om[i]@np.linalg.norm(b.reshape(-1,3),axis=1)))
        GB=Gm-Bm; fe=max(np.linalg.norm(GB[3*k:3*k+3,3*p:3*p+3],2)/max(V['Ee'][k],1e-30) for k in range(216) if V['Ee'][k]>0 for p in range(80) if abs(V['Bm'][k,p])>0)
        res.append((nD,eC,best,fe))
    print('%-22s |D_W omega|/(qX|w|) %.4f  |T_W xi-T_U w|/(C X|w|) %.4f  |omega|/(X Om|w|) %.4f  |G_W-B|/bound %.4f'%((name,)+tuple(max(r[i] for r in res) for i in range(4))),flush=True)
Z=np.load('push_random.npz')
for k in Z.files: test(Z[k],k)
# push the frame of one far corner link: maximise the sum of the angles of the letters on the paths to a corner site, orthogonal directions
c0=np.array(L.sites[L.centres[0]])
for tgt,name in (((1,1,1,1),'frame corner'),((1,1,0,0),'frame shell 2')):
    g=np.zeros(n); d=np.array([0,0,1.])
    s0=[i for i in range(4) if tgt[i]]
    for perm in it.permutations(s0):
        x=[0]*4
        for i in perm: g[3*(4*L.id[tuple((c0+np.array(x))%6)]+i)+2]+=1; x[i]+=1
    z=f.lp(g,200); test(z,name)
