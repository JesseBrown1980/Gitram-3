from mine import *
rng=np.random.default_rng(3)
for tw in ((0,1,1),(1,1,0),(1,0,1),(1,1,1)):
    sg=twist_signs(tw); U=haar(rng,(4000,24))
    print(tw,'minus on',[PLANE[i] for i in range(24) if sg[i]<0])
    for _ in range(30): sweep(rng,U,1.9,sg)
    print(np.round((plaq(U)*sg).mean(0),3))
