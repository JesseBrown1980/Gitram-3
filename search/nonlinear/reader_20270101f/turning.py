# |xi - D eta| for a face square and an inside square at the walls of K, best base point (corner between links 2 and 3); random search + ascent. float
import numpy as np
rng=np.random.default_rng(1)
def q(X):
    a=np.linalg.norm(X); 
    return np.r_[np.cos(a),X*(np.sinc(a/np.pi))]
def mul(p,r): return np.r_[p[0]*r[0]-p[1:]@r[1:],p[0]*r[1:]+r[0]*p[1:]+np.cross(p[1:],r[1:])]
def con(p): return np.r_[p[0],-p[1:]]
def Ad(g,X): return mul(mul(g,np.r_[0,X]),con(g))[1:]
def vel(X,Y,h=1e-6):   # right-trivialised velocity of e^X in direction Y
    return (mul(q(X+h*Y),con(q(X-h*Y)))[1:])/(2*h)
def err(Xs,Ys,sg):
    # product e^{s1X1}e^{s2X2}e^{s3X3}e^{s4X4}; xi read at the corner after link 2
    g=[q(s*X) for s,X in zip(sg,Xs)]; w=[vel(s*X,s*Y) for s,X,Y in zip(sg,Xs,Ys)]
    # carry to the corner between 2 and 3: link3: w3 ; link4: Ad(g3)w4 ; link2: Ad(g2^-1) w2 ; link1: Ad((g1g2)^-1) w1
    xi=w[2]+Ad(g[2],w[3])+Ad(con(g[1]),w[1])+Ad(con(mul(g[0],g[1])),w[0])
    return np.linalg.norm(xi-sum(s*Y for s,Y in zip(sg,Ys)))/sum(np.linalg.norm(Y) for Y in Ys)
scale=1000.
for name,Ls in (("face",(6.3,1.6,6.3,1.6)),("face, other start",(1.6,6.3,1.6,6.3)),("inside",(1.6,)*4)):
    best=0
    for t in range(4000):
        Xs=[l*1e-5*scale*(lambda v:v/np.linalg.norm(v))(rng.normal(size=3)) for l in Ls]; Ys=[rng.normal(size=3)*rng.choice([0,1,1]) +1e-9 for _ in Ls]
        e=err(Xs,Ys,(1,1,-1,-1)); 
        if e>best: best,arg=e,(Xs,Ys)
    X,Y=arg
    st=.3
    for t in range(6000):
        X2=[l*1e-5*scale*(lambda v:v/np.linalg.norm(v))(x/np.linalg.norm(x)+st*rng.normal(size=3)) for l,x in zip(Ls,X)]; Y2=[y+st*rng.normal(size=3)*np.linalg.norm(y) for y in Y]
        e=err(X2,Y2,(1,1,-1,-1))
        if e>best: best,X,Y=e,X2,Y2
        elif t%100==99: st*=.93
    print("%-18s largest |xi-D eta|/sum omega = %.3e ; draft allows 3*6.4e-5 = 1.92e-4 ; bound by hand %.3e"%(name,best/scale,2e-5*max(Ls[1]+Ls[0]/2,Ls[2]+Ls[3]/2)))
