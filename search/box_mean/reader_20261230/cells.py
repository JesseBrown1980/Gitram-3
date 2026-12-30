"""the cell cover from the printed node values: (1) cover.cover of the program, (2) own floating point version with own steps; low() is the program's lower bound"""
import sys,math; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import cover, final
from rat import Q, iv
from scipy.special import iv as I
P={930:2813746,935:2904596,940:2998329,945:3095131,950:3195234}
up={k:iv(Q(v,10**7)) for k,v in P.items()}
w,c=cover.cover(up,cover.NODES,930,950,Q(425,10000)); print('program with printed values: cells',c,'worst',w.show(7))
lc=lambda b: math.log(2*I(1,b)/b); u=lambda b: I(2,b)/I(1,b)
N=sorted(P); x=930; worst=0; cells=0
for a,c in zip(N,N[1:]):
    A,C=a/1000,c/1000; fa,fc=P[a]/1e7+768*lc(A),P[c]/1e7+768*lc(C); sl=(fc-fa)/(C-A)
    for i in range(10):                                  # ten equal cells between two nodes, fixed beforehand
        l=A+(C-A)*i/10; h=l+(C-A)/10
        q=final.low(Q(a*10+(c-a)*i,10000)); lo=q.lo/2**160
        # log Z(2) on the cell: chord minus convex function, maximum at an end or where the derivative vanishes; 200 points plus slope bound
        t=max(fa+sl*(b-A)-768*lc(b) for b in [l+(h-l)*j/200 for j in range(201)])+abs(sl-768*u(l))*(h-l)/200
        v=2*min(t,P[c]/1e7)-lo; worst=max(worst,v); cells+=1
print('own cells',cells,'worst %.7f'%worst,'limit 0.0425')
