# settings of the repaired note, own formulas; window constants from my own inverse of G (table with allowance 960/1000)
import numpy as np, math, sys
from improve import kappas, lift
import cc
from geom import *
Z=np.load('G96.npz'); L=[tuple(int(t) for t in v) for v in Z['links']]; sq=[tuple(int(t) for t in v) for v in Z['squares']]
t=kappas(Z['G'],L,sq,.055,.025); open('k140.txt','w').write(t)
b={tuple(l.split('|')[1:-1]):int(l.split('|')[-1]) for l in t.strip().split('\n')[1:]}
D='/home/claude/wt-paper/docs/certificate-atlas/EXPECTED-YM4-R140-'; F={}
for f in ('WINDOW','RECON'):
    F[f]={tuple(v[1:-1]):int(v[-1]) for v in (l.split('|') for l in open(D+f+'-20261231.hbp').read().split('\n')) if v[0] in ('LINK','SQUARE')}
    r=[F[f][k]/b[k] for k in b]; print(f,len(F[f]),'stored/own %.7f .. %.7f'%(min(r),max(r)))
r=[F['RECON'][k]/F['WINDOW'][k] for k in b]; print('second/first program',min(r),max(r))
I=np.linalg.inv(Z['G']); print('largest crossing entry of the inverse of G',max(I[i,i] for i,l in enumerate(L) if l[4]==0 and l[0]==1),'1/lowest eigenvalue',1/np.linalg.eigvalsh(Z['G'])[0])
def corner2(o,V,joint=False):
    X,al,B,delta=V['X'],V['al'],V['B'],V['delta']; comb,nrm,frow,om=V['comb'],V['nrm'],V['frow'],V['omrow']; SC=math.sqrt(o['c_cr']); best=0
    site=max(X*nrm(om(x)) for x in itertools.product((-1,0,1),repeat=4) if any(x)); O=(0,0,0,0); fs=[(O,0),(O,1),((0,3,0,0),0),((3,0,0,0),1)]
    Y4=X/al*nrm(comb(*[(1,frow(f)) for f in fs])); s=Y4+2*delta*site
    return (math.sqrt(1+s*s)+(8*X+4/B)*(SC+o['Yp']))**2, Y4, 2*delta*site
def draftrules(o,V,thf):
    """face and inside by the coarser rules of the note (one window for |xi_hat|, worst view)"""
    kl,ks=o['_k']; X,B,delta=V['X'],V['B'],V['delta']; DB=1.01/B; DW=1.01*thf; SI,SC,YF=math.sqrt(o['c_int']),math.sqrt(o['c_cr']),o['Yp']; nrm,om=V['nrm'],V['omrow']
    dev=lambda x,a: .5*((0 if a==0 else abs(x[0]-1.5))+sum(abs(x[j]) for j in (1,2,3) if j!=a)); wc=lambda x:(0,0,0,0) if x[0]<=1 else (3,0,0,0)
    S={x:(X*nrm(om(x)) if any(x) else 0) for x in itertools.product((-1,0,1),repeat=4)}
    def fl(x,a,b):
        xa,xb,xab=add(x,a),add(x,b),add(add(x,a),b); side={x:[((x,a),(xa,b)),((x,b),(xb,a))],xab:[((xa,b),(x,a)),((xb,a),(x,b))],xa:[((x,a),(x,b)),((xa,b),(xb,a))],xb:[((x,b),(x,a)),((xb,a),(xa,b))]}
        return min(sum((dev(*p)+2*dev(*q))*DW*math.sqrt(kl[p])+dev(*q)*DW*math.sqrt(kl[q]) for p,q in ss)+2*delta*S[tuple(u-v for u,v in zip(c,wc(c)))] for c,ss in side.items())
    face=max(math.sqrt(k)+fl(x,*ab)+X*(4*SC+4*SI+4*YF)+4/B*(SC+YF)+(5*DB+4/B)*YF for (x,ab),k in ks.items() if ab[0]==0 and x[0]==1); best=0
    for x in itertools.product((-1,0,1),repeat=4):
        for a,b_ in itertools.combinations(AX,2):
            if x[a]<1 and x[b_]<1:
                v=[]
                for mu in AX:
                    for s in (0,3):
                        y=list(x); y[0],y[mu]=y[mu],y[0]; y[0]+=s; sw={0:mu,mu:0}; v.append((tuple(y),tuple(sorted(sw.get(q,q) for q in (a,b_)))))
                best=max(best,math.sqrt(1/sum(1/ks[q] for q in v))+max(fl(q[0],*q[1]) for q in v)+(8*X+4/B)*SI)
    return face**2,best**2
def show(B,beta=9.**7,R=1/173,r=1/205):
    X=lift(R,B); kw=dict(kfile='k140.txt',B=B,R=R,r=r,Xinv=1/X,fi=.09,fc=.006,di=.055,dc=.025,KJ=370.,room=.96,beta=beta)
    o,V=cc.run(**kw); o,V=cc.run(thP2=o['theta_f'],**kw); c,Y4,g=corner2(o,V); f,i=draftrules(o,V,o['theta_f']); m=max(c,f,i)
    print('--- B',B,'beta',beta); 
    for k in ('X','theta_f','theta_c','muU','muW','allow','dmu','gamma_int','gamma_cr','loss2','loss3','twobytwo','inj','k_cr','c_int','c_cr'): print('  ',k,o[k])
    print('   corner (rule of the note)',c,'Y4',Y4,'2 delta omega',g,' face, inside (rules of the note)',f,i,' my finer sums',o['c_face'],o['c_inside'])
    print('   links %.6f of %.6f   squares %.6f of %.6f'%(o['sd_link'],R,8*math.sqrt(m/beta),r),' least beta, links and squares: %.0f %.0f'%(64*max(o['c_cr'],o['c_int'])/R**2,64*m/r**2))
show(360.); show(480.,4.5e6)
