# the same from the SECOND program (recon72.py); its run() is repeated here without the splitting tests
import sys, importlib.util, numpy as np
sys.dont_write_bytecode=True
R='/home/claude/readers31/D/work/run/'
src=open(R+'recon72.py').read()
a='sure(s.hermitian_ok(c1, s.form(k), 150000), "plaquette candidate %d" % n)'; b='sure(s.pair_ok(c2, s.insertion(k)), "pair candidate %d" % n)'
c='sure(s.hermitian_ok(c3, pf, 150000), "multiplier candidate")'; d='sure(positive(lambda n: [rows[M - 1 - n][M - 1 - m] for m in range(n + 1)], M, 2000000), "window")'
for x in (a,b,c,d): assert src.count(x)==1
src=src.replace(a,'').replace(b,'').replace(c,'').replace(d,'s.rows_out = rows').replace(', both candidates hold','')
sys.argv=['recon72.py',R+'t72.txt','72']; ns={'__name__':'rec'}; exec(compile(src,'recon72','exec'),ns)
p=ns['Proof'](R+'t72.txt'); p.run(0)
G=np.array([[float(v)/1e11 for v in r] for r in p.rows_out]); print('mu',p.mu/1e18,'asym',abs(G-G.T).max(),'min eig',np.linalg.eigvalsh((G+G.T)/2)[:3])
np.savez('/home/claude/readers31/D/work/own/G2.npz',G=(G+G.T)/2,links=np.array([x+(a,) for x,a in ns['EDGE']]))
