# window matrix G at 1/72, room 1.12, from the FIRST program (window96.py), splittings not tested here; saved as float
import sys, importlib.util, numpy as np
sys.dont_write_bytecode=True
R='/home/claude/readers31/D/work/run/'
sys.argv=[R+'window96.py','/home/claude/readers31/D/later/table_s72_room0960.txt','72']
sp=importlib.util.spec_from_file_location('w',R+'window96.py'); w=importlib.util.module_from_spec(sp); sp.loader.exec_module(w)
t=w.read_table('/home/claude/readers31/D/later/table_s72_room0960.txt'); m=w.Model(t); P=[];Q=[]
for k,(r,im,st) in enumerate(m.orbits):
    g=[m.group[i] for i in st]
    P.append(w.splitting(g,w.ints(t['scale plaquette %d'%k]),t['plaquette %d'%k])); Q.append(w.splitting(g,w.ints(t['scale pair %d'%k]),t['pair %d'%k]))
g=m.window(P,w.splitting(m.group,w.ints(t['scale multiplier']),t['multiplier']),Q)
G=np.zeros((459,459))
for i in range(459):
    for j in range(i+1): G[i,j]=G[j,i]=g[i][j]/w.UNIT
np.savez('/home/claude/readers31/D/work/own/G96.npz',G=G,links=np.array([x+(a,) for x,a in w.LINKS]),squares=np.array([x+(a,b) for x,a,b in w.SQUARES]),ring=np.array(w.RING),mu=m.mu[0]/m.mu[1])
print('mu',m.mu[0]/m.mu[1],'min eig',np.linalg.eigvalsh(G)[:3])
