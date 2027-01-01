import numpy as np, re, importlib.util, sys
# a. my periodic sums (9 blocks) against the draft's exact sums
def tab(path):
    out={};cur=None
    for l in open(path):
        t=l.split()
        if not t: continue
        if t[0]=="NAME": cur=out.setdefault(t[1],{})
        elif t[0] in("WAY","PAIR"): cur[t[0],int(t[1])]=np.array(t[2:],float)/2**32
        elif t[0]!="END": cur[t[0]]=np.array(t[1:],float)/2**32
    return out
T=tab("copy/EXPECTED-TABLES.txt"); names="i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split()
import json; Q=np.array(json.load(open("paths.json"))["Q"])
dev=dict(GROUP=[],DEFECT=[],CURL=[],LINKS=[],WAY=[],TURNW=[],TURNB=[],WORD=[])
for k,nm in enumerate(names):
    L=open(f"r_9_{k}.txt").read().split("\n"); h=L[0].split(); cw=np.array(L[1].split()[1:],float); w1=np.array(L[2].split()[1:],float); a=np.array([x.split() for x in L[4:13]],float)
    t=T[nm]; r=lambda m,d:np.sum(m)/np.sum(d)
    dev["GROUP"].append(float(h[5])/t["GROUP"][0]); dev["CURL"].append(r(cw,t["CURL"])); dev["LINKS"].append(r(w1,t["LINKS"])); dev["TURNW"].append(r(a[:,0],t["TURNW"])); dev["TURNB"].append(r(a[:,9:17],t["TURNB"]))
    dev["WAY"].append(r(a[:,1:9],sum(t["WAY",q] for q in range(9)))); dev["WORD"].append(r(w1@Q,t["WORD"]))
    if k>=14: dev["DEFECT"].append(float(h[7])/t["DEFECT"][0])
for k,v in dev.items(): print("mine/draft %-7s min %.3f max %.3f"%(k,min(v),max(v)))
# b. orientation: total of WAY and TURN, representative against the worst of 16
O=tab.__call__ if 0 else None
W={};cur=None
for l in open("orient.txt"):
    t=l.split()
    if t[0]=="NAME": cur=W.setdefault(t[1],{}).setdefault(int(t[2]),dict(W=0,T=0))
    elif t[0]=="WAY": cur["W"]+=sum(map(int,t[2:]))/2**32
    elif t[0]=="TURNW": cur["T"]+=sum(map(int,t[1:]))/2**32
print("kind: sum of WAY representative -> worst ; TURNW representative -> worst")
for nm in names: print("  ",nm,"%.3f -> %.3f   %.3f -> %.3f"%(W[nm][0]["W"],max(v["W"] for v in W[nm].values()),W[nm][0]["T"],max(v["T"] for v in W[nm].values())))
# c. rows of the grounded block: sum over links of |grad G delta_v|
import itertools
zs=list(itertools.product((-1,0,1),repeat=4)); ix={z:i for i,z in enumerate(zs)}; E=[(ix[z],ix[z[:a]+(z[a]+1,)+z[a+1:]]) for z in zs for a in range(4) if z[a]<1]
B=np.zeros((216,81)); 
for e,(i,j) in enumerate(E): B[e,i]=1;B[e,j]=-1
keep=[i for i in range(81) if i!=40]; G=np.linalg.inv(B[:,keep].T@B[:,keep]); print("largest sum over links of |grad G delta_v| = %.4f (the draft uses 6)"%np.abs(B[:,keep]@G).sum(0).max())
# d. where do the draft's own estimates stop closing, guard of the frames taken away, both readings of the orientation
src=open("copy/close145.py").read().replace('need(1005 * x(216 * d, 216 * d) <= 8 * T','need(True or 1005 * x(216 * d, 216 * d) <= 8 * T')
open("close_noguard.py","w").write(src)
