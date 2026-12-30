"""test 7: int W^2 at 0.95 by sampling, against G; and int W against the program's Z_3"""
import numpy as np
from scipy.special import iv as I
from mine import *
rng=np.random.default_rng(77); b=.95; c0=2*I(1,b)/b; F=6000
for tw in ((0,0,0),(1,0,0),(1,1,0),(1,1,1)):
    sg=twist_signs(tw); lz=0; var=0; steps=16; z1=None
    for j in range(steps):                              # weight W^(g), g = j/8, factor W^(1/8)
        g=j/8; U=haar(rng,(F,24)); U[:F//2]=[1,0,0,0]
        for _ in range(12): sweep(rng,U,max(g*b,1e-9),sg)
        x=[]
        for _ in range(4):
            for _ in range(2): sweep(rng,U,max(g*b,1e-9),sg)
            x.append((plaq(U)*sg).sum(1)*b/8-24*np.log(c0)/8)
        x=np.concatenate(x); m=np.exp(x-x.max()); lz+=np.log(m.mean())+x.max(); var+=m.var()/m.mean()**2/len(x)*1.5
        if j==7: z1=(np.exp(lz),np.exp(lz)*np.sqrt(var))
    print('twist',tw,'int W %.4f +- %.4f'%z1,'int W^2 %.2f +- %.2f'%(np.exp(lz),np.exp(lz)*np.sqrt(var)),flush=True)
