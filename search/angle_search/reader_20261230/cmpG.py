# entrywise comparison of the final window matrix: program window134.py (its own functions) against my matrix
import sys,importlib.util; sys.path.insert(0,"/home/claude/readers/r134/work")
import numpy as np
path,table,mine=sys.argv[1:4]
sp=importlib.util.spec_from_file_location("prog",path); m=importlib.util.module_from_spec(sp); sys.dont_write_bytecode=True; sp.loader.exec_module(m)
t=m.read_table(table); M=m.Model(t); pl=[];pr=[]
for k,(r,im,st) in enumerate(M.orbits):
    g=[M.group[x] for x in st]; pl.append(m.splitting(g,m.ints(t["scale plaquette %d"%k]),t["plaquette %d"%k])); pr.append(m.splitting(g,m.ints(t["scale pair %d"%k]),t["pair %d"%k]))
mu=m.splitting(M.group,m.ints(t["scale multiplier"]),t["multiplier"]); G=M.window(pl,mu,pr)
H=np.zeros((m.N,m.N))
for i in range(m.N):
    for j in range(i+1): H[i,j]=H[j,i]=G[i][j]/m.UNIT
A=np.load(mine); import form
P=np.array([form.LI[l] for l in m.LINKS]); A=A[np.ix_(P,P)]
print("largest entry",abs(A).max(),"largest difference",abs(A-H).max(),"on the diagonal",abs(np.diag(A-H)).max(),"sign of the diagonal difference (mine - program) min",np.diag(A-H).min())
print("smallest eigenvalue: program",np.linalg.eigvalsh(H)[0],"mine",np.linalg.eigvalsh(A)[0])
print("mu",M.mu[0]/M.mu[1],"m",M.m[0]/M.m[1],"face",M.face,"f",M.f,"delta",M.delta,"step",M.step)
