from win import *
import time; t=time.time()
s,c=link_strips(); th,cs=site_strips(); np.savez("strips.npz",s=s,c=c,th=th,cs=cs)
print(time.time()-t, N,P,len(WORDS), "row sums = d", abs(abs(s).sum(1)-dev).max(), "max v", c.max(), 3097/480, "mean v", c.mean(), 18773/9180)
# first order test: h ~ s F, N ~ th F for tiny random fields
rng=np.random.default_rng(0)
A=rng.normal(size=(N,3))*1e-6; U=qexp(A); V,r,Q=frame(U); h=qlog(V); F=Fvec(V)
Im=plaq(V)[:,1:]
print("h - sF", abs(h-s@F).max()/abs(h).max(), "F vs Im plaquette", abs(F-Im).max()/abs(F).max())
Nv=np.zeros((len(SITE),4))
for c0 in ((0,0,0,0),(3,0,0,0)):
    M=base_means.__wrapped__(V,c0) if hasattr(base_means,'__wrapped__') else base_means(V,c0)
    for i,x in enumerate(SITE):
        if cen(x)==c0: Nv[i]=M[i]
print("N - th F", abs(Nv[:,1:]-th@F).max()/abs(Nv[:,1:]).max())
print("paths: weight",sum(w for _,w,_ in WORDS),"E n^2",sum(w*n*n for _,w,n in WORDS),2556288/46656,"E n",sum(w*n for _,w,n in WORDS),20/3,"E D^2/2",sum(w*sum(dev[e] for e,_ in o)**2 for o,w,_ in WORDS)/2,2942/81)
