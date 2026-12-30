import glob,re,collections,math,sys
for tw in ('000','111'):
    d=collections.defaultdict(list)
    for f in sorted(glob.glob('t5c_%s_*.txt'%tw)):
        e=collections.defaultdict(list)
        for l in open(f):
            m=re.search(r'flux \((\d), (\d), (\d)\) E (\d) (\d) (\S+) \+- (\S+)',l); g=m.groups(); e[int(g[0])+int(g[1])+int(g[2]),g[3],g[4]].append(float(g[5]))
        for k,v in e.items(): d[k].append(sum(v)/len(v))
    for k,x in sorted(d.items()):
        m=sum(x)/len(x); print(tw,k,'%.4e +- %.1e'%(m,math.sqrt(sum((a-m)**2 for a in x)/max(1,len(x)-1)/len(x))),'runs',len(x))
