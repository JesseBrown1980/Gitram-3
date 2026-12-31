import sys; sys.path.insert(0,'/home/claude/readers31/B/work/dmg')
import table_damage as T, numpy as np, os
def G(inv,mux,tab):
    m=T.make(inv,mux,1,'eig')[0]; t=m.read_table(tab); M=m.Model(t); pl=[];pa=[]
    for k,(r,im,st) in enumerate(M.orbits):
        g=[M.group[x] for x in st]; pl.append(m.splitting(g,m.ints(t["scale plaquette %d"%k]),t["plaquette %d"%k])); pa.append(m.splitting(g,m.ints(t["scale pair %d"%k]),t["pair %d"%k]))
    mm=m.splitting(M.group,m.ints(t["scale multiplier"]),t["multiplier"]); g=M.window(pl,mm,pa); A=np.array([r+[0]*(459-len(r)) for r in g],float)/1e11; A=A+A.T-np.diag(np.diag(A)); return A,M
if __name__=='__main__':
    for inv,mux in ((48,1100),(47,1100),(40,1100),(36,1100),(48,1200)):
        A,M=G(inv,mux,str(T.R/'s48_room1100.txt')); w,v=np.linalg.eigh(A); x=v[:,0]; i=np.argsort(-abs(x))[:3]
        print('table 1/48 at 1/%d, room %d: lowest eigenvalues'%(inv,mux),np.round(w[:4],6),'largest',round(w[-1],3),flush=True)
