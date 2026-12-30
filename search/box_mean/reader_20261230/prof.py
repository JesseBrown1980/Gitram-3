import time,sys
sys.argv=['x','0.95','000','1600','1','4','5']
exec(open('t5.py').read().split("k={}; count={}")[0])
t=time.time(); s=sets(8); print('enumeration',time.time()-t,len(s)); s=sorted(s); rng2=np.random.default_rng(0)
t=time.time(); 
ts=[]
for i in rng2.choice(len(s),60,replace=False):
    t1=time.time(); a_=amps(s[i],U,DD); ts.append((time.time()-t1,a_.shape[0],s[i]))
print('per set',(time.time()-t)/60); ts.sort(key=lambda x:-x[0]); print(ts[:4])
