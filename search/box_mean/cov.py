import sys; sys.path.insert(0,'/home/claude/r137/rev135')
import cover, rounds
from rat import Q, iv
up={}
for l in open('/home/claude/r137/nodes135.txt'):
    if l.startswith('NODE'):
        k=int(l.split('beta=')[1].split('/')[0]); v=l.split('log_Z(2;4,4,4)<=')[1].split('|')[0]; up[k]=iv(Q(int(v.replace('.','')),10**7))
nodes=tuple(sorted(up)); print(nodes)
for lim in (412,418,425):
    try:
        w,c=cover.cover(up,nodes,930,950,Q(lim,10000)); print('limit',lim,'cells',c,'worst',w.show(6))
    except ValueError as e: print('limit',lim,e)
for e,r in ((425,950),(440,980),(445,990),(446,995),(450,998)):
    try: print(e,r,rounds.rounds(e,r))
    except ValueError as x: print(e,r,x)
