# builds the window matrix G of Review 140 with the merged program (splittings taken as accepted) and saves it in floating point
import sys,numpy as np,time
sys.dont_write_bytecode=True
T='/home/claude/readers0101/F/main/tests/review140/table140.txt'
sys.argv=['w',T,'72','550','250']
src=open('/home/claude/readers0101/F/main/tests/review140/window140.py').read().split('if __name__ == "__main__":')[0]
ns={'__name__':'w'}; exec(compile(src,'w','exec'),ns); t=time.time()
table=ns['read_table'](T); model=ns['Model'](table); ints=ns['ints']; spl=ns['splitting']
pl,pa=[],[]
for k,(r,images,stab) in enumerate(model.orbits):
    g=[model.group[i] for i in stab]
    pl.append(spl(g,ints(table["scale plaquette %d"%k]),table["plaquette %d"%k])); pa.append(spl(g,ints(table["scale pair %d"%k]),table["pair %d"%k]))
m=spl(model.group,ints(table["scale multiplier"]),table["multiplier"])
G=model.window(pl,m,pa); N=ns['N']
A=np.array([[float(G[max(i,j)][min(i,j)])/ns['UNIT'] for j in range(N)] for i in range(N)])
np.save('G.npy',A); np.save('Glinks.npy',np.array([x+(a,) for x,a in ns['LINKS']]))
print(N,"lowest eigenvalue",np.linalg.eigvalsh(A)[0],time.time()-t)
