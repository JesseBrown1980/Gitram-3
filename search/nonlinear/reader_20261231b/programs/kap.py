import numpy as np, itertools
a=np.load('G1.npz'); b=np.load('G2.npz'); G1=a['G']; G2=b['G']; L=[tuple(v) for v in a['links']]; L2=[tuple(v) for v in b['links']]
perm=[L2.index(l) for l in L]; G2=G2[np.ix_(perm,perm)]
print('max |G1-G2|',abs(G1-G2).max(),'spectral',np.linalg.norm(G1-G2,2))
at={l:i for i,l in enumerate(L)}; cr=np.array([l[4]==0 and l[0]==1 for l in L])
file={}
for line in open('/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt'):
    t=line.strip().split('|')
    if t[0]=='link': file[tuple(map(int,t[1].split()))+(int(t[2]),)]=int(t[3])/1e6
    if t[0]=='square': file[tuple(map(int,t[1].split()))+tuple(map(int,t[2].split()))]=int(t[3])/1e6
for name,G in (('first',G1),('second',G2)):
    M=G-np.diag(np.where(cr,.03,.06))-3e-5*np.eye(459); print(name,'lowest eigenvalue of G-D',np.linalg.eigvalsh(M)[0],'residual inv',end=' ')
    I=np.linalg.inv(M); print(abs(M@I-np.eye(459)).max())
    k={l:I[i,i] for l,i in at.items()}
    for s in a['squares']:
        x=tuple(s[:4]); p,q=s[4],s[5]; xa=list(x); xa[p]+=1; xb=list(x); xb[q]+=1
        v=np.zeros(459); v[at[x+(p,)]]=1; v[at[tuple(xa)+(q,)]]=1; v[at[tuple(xb)+(p,)]]=-1; v[at[x+(q,)]]=-1
        k[x+(p,q)]=v@I@v
    d=[(file[e]-k[e]) for e in file]; r=[file[e]/k[e] for e in file]
    print(name,'file - own: min %.2e max %.2e ; ratio %.9f .. %.9f'%(min(d),max(d),min(r),max(r)))
I0=np.linalg.inv(G1); print('crossing k with no budget',max(I0[i,i] for i in range(459) if cr[i]),'internal one window',max(I0[i,i] for i in range(459) if not cr[i]),' 1/lowest eigenvalue',1/np.linalg.eigvalsh(G1)[0])
