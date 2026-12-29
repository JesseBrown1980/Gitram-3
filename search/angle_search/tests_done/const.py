import sys; sys.path.insert(0,'/home/claude/r136'); from cubes import *
st=pickle.load(open('/home/claude/r134/a34_100.pkl','rb')); inv=34; d=1/inv; x,Y,Q,H,w=[st[k] for k in 'xYQHw']; f=1-d*d/2-.012
H=sym(H); ev,V=la.eigh(H); D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); C=w@D@w; C=sym(C); C=(C+C.T)/2; C/=np.trace(C); r,ri=sq(C); Yf=np.vstack([Y,Qt(Q)])
def Aq(q):
    u=U[q]; B_=EU[q]@Yf; B_[:,u]+=(f*sum(x[c]*CSU[q][c] for c in range(ns))+x[kr[q]]*JU[q])/2; A=np.zeros((n,n)); A[u]=B_; return A-A.T
sqof={frozenset(map(int,SQI[k])):k for k in range(P)}; frm={}
for q,k in enumerate(reps):
    for p,s,*_ in GX:
        j=sqof[frozenset(int(p[i]) for i in SQI[k])]
        if j not in frm: frm[j]=(q,p,s,CU[j,p[SQI[k,0]]]*s[SQI[k,0]]*CU[k,SQI[k,0]])
A=[Aq(q) for q in range(R_)]; nuc=lambda M:abs(la.eigvalsh(1j*(r@M@r))).sum()
tot=sum(c*nuc(a) for c,a in zip(cnt,A)); S6={}
for k,(q,p,s,t) in frm.items():
    o=np.zeros((n,n)); o[np.ix_(p,p)]=A[q]*(t*s[:,None]*s[None,:]); S6.setdefault(SQ[k][1:],np.zeros((n,n))); S6[SQ[k][1:]]+=o
print('independent squares',d*tot,'constant field, six planes added',d*sum(nuc(a) for a in S6.values()),{k:round(d*nuc(a),4) for k,a in S6.items()})
