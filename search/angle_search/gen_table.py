# write the table for window131.py from the averaged splittings (floating point, untrusted)
import sys, pickle, numpy as np, scipy.linalg as la, time
import os, importlib; w=importlib.import_module(os.environ.get('WIN','window133'))
n=w.N; DIG=w.DIG; ROW=w.ROW
def orbit_numbers(size,group,mat,left=None,height=None):
    """values in the reading order of orbit_matrix"""
    out=[]; rows=size if left is None else height; seen=np.zeros((rows,size),bool); G=[(np.array(p),np.array(s)) for p,s in group]; L=None if left is None else [(np.array(q),np.array(t)) for q,t in left]
    P_=np.array([p for p,_ in G]); S_=np.array([s for _,s in G]); PL=P_ if L is None else np.array([q for q,_ in L]); SL=S_ if L is None else np.array([t for _,t in L])
    for i in range(rows):
        for j in range(i if left is None else 0,size):
            if seen[i,j]: continue
            a=PL[:,i].copy(); b=P_[:,j].copy(); c=SL[:,i]*S_[:,j]; v=(mat[a,b]*c)
            if left is None: sw=a>b; a[sw],b[sw]=b[sw],a[sw]
            seen[a,b]=True; clash=len(set(zip(a.tolist(),b.tolist(),c.tolist())))!=len(set(zip(a.tolist(),b.tolist())))
            if not clash: out.append(v.mean())
    return out
def pack(vals): 
    o=[]
    for v in vals:
        v=int(v)+ROW**3//2; assert 0<=v<ROW**3; o.append(DIG[v//ROW//ROW]+DIG[v//ROW%ROW]+DIG[v%ROW])
    return ''.join(o)
def split_lines(name,S,group,extra,floor):
    """S -> d, r with S'=d r d/2000 >= S (relative inflation 'extra' and absolute floor)"""
    S=(S+S.T)/2; A=np.zeros_like(S)
    for p,s in group: p=np.array(p); s=np.array(s); A[np.ix_(p,p)]+=S*np.outer(s,s)
    S=A/len(group); D=np.diag(S)*(1+extra)+floor; d=np.ceil(np.sqrt(D*w.UNIT)).astype(int); R=S*w.UNIT*100000/np.outer(d,d); R[np.arange(n),np.arange(n)]=100000; vals=np.rint(orbit_numbers(n,group,R))
    return ["scale %s|%s"%(name,' '.join(map(str,d))),"%s|%s"%(name,pack(vals))]
def build(b,path,extra=2e-4,floor=2e-7,surplus=None):
    x,Y,Q=b['x'],b['Y'],b['Q']; keys=[w.key(xx,(a,)) for xx,a in w.LINKS]; order=sorted(set(keys)); sk=sorted({w.key(xx,(a,c)) for xx,a,c in w.SQUARES}); sys.argv=['x']; import model_b as M
    assert [tuple(k) for k in M.SQK]==sk and [tuple(k) for k in M.LKK]==order
    z=np.rint(x*1e6).astype(int); out=["# Candidate for angle 1/%d: parameters and candidate splittings. Untrusted data: the integer program checks everything it uses."%b['inv']]
    out+=["squares|"+' '.join(map(str,z[:15])),"links|"+' '.join(map(str,z[15:]))]; grp=w.symmetries(); C=b['Cb']; C=C/np.trace(C)*1e6
    byk=lambda v:[max(1,int(round(np.sqrt(np.mean([v[i]**2 for i in range(n) if keys[i]==k]))*1000))) for k in order]
    amp=np.sqrt(np.diag(C)); De=M.GR_.T@Y[1:]; dy=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',De,C,De,optimize=True),0)); Qf=M.Qt(Q); qa=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',Qf,C,Qf,optimize=True),0))
    out+=["amplitudes|"+' '.join(map(str,byk(amp))),"edges|"+' '.join(map(str,byk(dy))),"lends|"+' '.join(map(str,byk(qa)))]
    out.append("mean amplitude|%d"%max(1,round(1000*np.sqrt(Y[0]@C@Y[0])))); mean=w.path_data(list(w.paths()),[0]*n,[1]*n)[0]; lam=w.constraint_rows(mean); ra=w.row_action(grp,lam)
    L=np.zeros((161,n)); 
    for k,r in enumerate(lam):
        for l,c in r.items(): L[k,l]=c/(46656 if k==0 else 1)
    ordr=[int(np.argmin(abs(M.LAM-L[k]).max(1))) for k in range(161)]; assert abs(M.LAM[ordr]-L).max()<1e-9; Yo=Y[ordr]
    out.append("multipliers|"+' '.join(str(int(round(v*1e6))) for v in orbit_numbers(n,grp,Yo,ra,161)))
    g384,small=w.block_group(); assert (np.array(w.BLOCK)==M.I0).all(); out.append("lending|"+' '.join(str(int(round(v*1e6/8))) for v in orbit_numbers(len(w.BLOCK),small,Q)))
    out.append("reference|%d 1000"%round(b['rr']*1000)); sa=w.square_action(grp); cl={}; orb=[]
    for r in range(w.P):
        if r in cl: continue
        for q,t in sa: cl[q[r]]=len(orb)
        orb.append((r,[g for g,(q,_) in enumerate(sa) if q[r]==r]))
    cur=[]; SG=np.array(w.SIGN)
    for r,_ in orb: q=list(w.RING[r]); cur.append(max(1,round(1000*np.sqrt(SG@C[np.ix_(q,q)]@SG))))
    out.append("curls|"+' '.join(map(str,cur))); assert [r for r,_ in orb]==list(M.reps),([r for r,_ in orb],M.reps)
    out+=split_lines("multiplier",b['SM'],grp,extra,float(os.environ.get('FLOORM','1e-4')))
    for k,(r,st) in enumerate(orb):
        g=[grp[i] for i in st]; out+=split_lines("plaquette %d"%k,b['ST'][k],g,extra,1e-5); out+=split_lines("pair %d"%k,b['SP'][k],g,extra,6e-7)
    out.append("surplus|%d"%(0 if surplus is None else surplus)); open(path,'w').write('\n'.join(out)+'\n'); return out
def low(m): a=np.zeros((n,n)); [a[i].__setitem__(slice(0,i+1),np.array(r[:i+1],float)) for i,r in enumerate(m)]; return a
def sy(m): a=low(m); return a+a.T-np.diag(np.diag(a))
def an(m): a=low(m); return a-a.T
if __name__=="__main__":
    b=pickle.load(open(sys.argv[1],'rb')); dst=sys.argv[2]; t_=float(os.environ.get('SCALE','1')); b['SM']=b['SM']*t_; b['SP']=b['SP']*t_; sur=None if len(sys.argv)<4 else max(0,int((b['margin']-float(sys.argv[3][5:]))*w.UNIT)) if sys.argv[3].startswith('auto-') else int(sys.argv[3]); build(b,dst,surplus=sur); import os; print("table bytes",os.path.getsize(dst)); t0=time.time(); tab=w.read_table(dst); m=w.Model(tab); print("model built",round(time.time()-t0,1)); import model_b as M; M.RHO=float(os.environ.get('RHO',.1))
    ch=M.Charges(b['inv'],b['rr']); U_=w.UNIT
    for k in (0,9,14):
        r,_,st=m.orbits[k]; a=an(m.plaquette(r))/U_; u=M.U[k]; B_=M.EU[k]@np.vstack([b['Y'],M.Qt(b['Q'])]); B_[:,u]+=(ch.f*sum(b['x'][c]*M.CSU[k][c] for c in range(M.ns))+b['x'][M.kr[k]]*M.JU[k])/2; A=np.zeros((n,n)); A[u]=B_; A=A-A.T; print("class",k,"form agrees to",abs(a-A).max(),"of",abs(A).max(),end=' ')
        S=sy(w.splitting([m.group[g] for g in st],w.ints(tab["scale plaquette %d"%k]),tab["plaquette %d"%k]))/U_; print("smallest eigenvalue S -+ iA %.2e"%la.eigvalsh(S+1j*a)[0],end=' ')
        m1,m2,kz,ny=m.insertion(r); f=ch.mu*ch.d; print("| pair maps agree to",[float(abs(q).max().round(12)) for q in (sy(m1)/U_-f*M.P3d[0][k],sy(m2)/U_-f*M.P3d[1][k],np.array(kz,float)/U_-f*M.P3d[3][k].T/2,np.array(ny,float)/U_-f*M.P3d[2][k])],end=' ')
        S=sy(w.splitting([m.group[g] for g in st],w.ints(tab["scale pair %d"%k]),tab["pair %d"%k]))/U_; Z=np.zeros((n,n)); K2=np.array(kz,float)/U_; Ny=np.array(ny,float)/U_; print("sectors",["%.2e"%la.eigvalsh(np.block([[S-t*sy(m1)/U_,Z,K2.T],[Z,S-t*sy(m2)/U_,Ny.T],[K2,Ny,S+t*sy(m2)/U_]]),subset_by_index=[0,0])[0] for t in (1,-1)],flush=True)
    S=sy(w.splitting(m.group,w.ints(tab["scale multiplier"]),tab["multiplier"]))/U_; print("multiplier: agree",abs(an(m.multiplier())/U_-ch.mu*M.PM).max(),"smallest %.2e"%la.eigvalsh(S+1j*an(m.multiplier())/U_)[0])
    t0=time.time(); pl=[w.splitting([m.group[g] for g in o[2]],w.ints(tab["scale plaquette %d"%k]),tab["plaquette %d"%k]) for k,o in enumerate(m.orbits)]; pr=[w.splitting([m.group[g] for g in o[2]],w.ints(tab["scale pair %d"%k]),tab["pair %d"%k]) for k,o in enumerate(m.orbits)]; g=m.window(pl,w.splitting(m.group,w.ints(tab["scale multiplier"]),tab["multiplier"]),pr); print("window: smallest eigenvalue",la.eigvalsh(sy(g)/U_)[0],"float model",b['margin'],round(time.time()-t0,1))
