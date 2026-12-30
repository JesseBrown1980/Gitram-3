import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
import form; from form import *
R="/home/claude/readers/r134/"
which=sys.argv[1]
cfg={"134":(1/36,.1,.97,R+"repo/tests/review134/table134.txt"),"133":(1/34,.01,1.13,R+"repo/tests/review133/table133.txt"),"33":(1/33,.01,1.13,R+"bound/t33.txt"),"131":(1/40,.1,.89,R+"repo/tests/review131/table131.txt")}[which]
T=Table(cfg[3]); mb=None
if which=="33":
    D=1.01/33; e=1057/54*D*D; q=2*e/(2-3*e); mb=(54+99*D+24*D*D)/33/(1-2*e-2*e*q-q*q/2)
al=Allow(cfg[0],float(T.r),cfg[1],cfg[2],mb); t=time.time(); G,G0,flat,dg,low=buildG(T,al,True)
print(which,"r",T.r,"m",al.m,"mu",al.mu,"face",al.face,"lending sum",T.lendsum)
ev=np.linalg.eigvalsh(G); print("own G: smallest eigenvalues",ev[:4],"table surplus",T.surplus,"claimed; time",time.time()-t)
print("sigma max",al.sig.max(),"rho max",al.rhoR.max(),"short max",al.short.max(),"max d*Delta",(dev*al.D).max(),"max E",al.E.max(),"max ee",al.ee.max(),"max ze",al.ze.max())
np.save("G%s.npy"%which,G)
