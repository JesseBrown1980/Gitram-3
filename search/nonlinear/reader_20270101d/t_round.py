# size of the entries met by positive() of full144.py, in units of F: the comment says a step changes an entry by a rounding error of at most 2
import re
src=open('/home/claude/readers0101/H/draft/search/nonlinear/full/full144.py').read()
a=src.index('# ---------------------------------------------------------------- section 4'); b=src.index('quadratic()\nSQ_IN')
ns={}; exec("from itertools import permutations, product\nAX=(0,1,2,3)\nF=1<<80\n"+src[src.index('def need'):src.index('def q(a')]+src[a:b],ns)
F=1<<80
def positive(m):
    n=len(m); m=[r[:] for r in m]; err=0; piv=None
    for i in range(n): m[i][i]-=4*n*n
    for k in range(n):
        p=m[k][k]
        if p<=0: return False
        piv=p if piv is None else min(piv,p); row=[(j,t) for j,t in enumerate(m[k][k+1:],k+1) if t]
        err=max([err]+[abs(t)//F+2 for j,t in row])
        for i,t in row:
            c=t*F//p; r=m[i]
            for j,s in row:
                if j>=i: r[j]-=c*s//F
    print('n',n,'largest entry in a pivot row /F + 2 =',err,' smallest pivot/F %.4f'%(piv/F),' needed from the diagonal <= n*n*err =%.2e'%(n*n*err),' taken',4*n*n,' in units of F: %.1e'%(n*n*err/F)); return True
ns['positive']=positive; exec("quadratic()",ns)
