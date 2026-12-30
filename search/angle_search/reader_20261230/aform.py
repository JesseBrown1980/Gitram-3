def Aform(p,f=None):
    f=al.f if f is None else f
    M=np.zeros((N,N)); s=S_[:,p]
    for q in range(P):
        if T.sq[q]==0: continue
        R=RING[q]; eta=SG*s[R]
        if not eta.any(): continue
        for i in range(4):
            g=eta[(i-1)%4]-eta[(i+1)%4]
            if g:
                for j in range(4): M[R[i],R[j]]+=f*T.sq[q]*SG[i]*SG[j]*g
    R=RING[p]
    for i in range(4): j=(i+1)%4; M[R[i],R[j]]+=T.sq[p]*SG[i]*SG[j]
    M+=2*np.outer(al.shift@s,T.y[0])
    M+=2*al.T[:,p][:,None]*(T.de+T.q)
    return (M-M.T)/2
AP=np.array([Aform(p) for p in range(P)])
