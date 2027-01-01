# exact: is the mean row of the paths of a face, restricted to one block, a gradient of a function on the sites of the block?
from geom import *
R=Region(2); P=face_paths(R); m=defaultdict(Fr)
for w,c in P.items():
    for l,s in to_links(R,w)[0]: m[l]+=c*s
phi={(0,0,0,0):Fr(0)}; st=[(0,0,0,0)]
B=[i for i in R.int if R.links[i][0][0]<=1 and add(*R.links[i])[0]<=1]
adj=defaultdict(list)
for i in B:
    x,a=R.links[i]; y=add(x,a); adj[x].append((y,-m[i])); adj[y].append((x,m[i]))   # (grad phi)=phi_x-phi_y=m
while st:
    x=st.pop()
    for y,d in adj[x]:
        if y not in phi: phi[y]=phi[x]+d; st.append(y)
bad=[i for i in B if phi[R.links[i][0]]-phi[add(*R.links[i])]!=m[i]]
print("links of the block",len(B),"links where m is not phi_x-phi_y:",len(bad),"sites",len(phi))
cl=defaultdict(set)
for x,v in phi.items(): cl[(x[0],sum(map(abs,x[1:])))].add(v)
print({k:[str(q) for q in v] for k,v in sorted(cl.items())})
# nonadjacent cancellations: does 'net' of own143 equal the reduced word?
n=0
for w in P:
    r=reduce_word(w); a=sorted(to_links(R,r)[0]); net=defaultdict(int)
    for l,s in to_links(R,w)[0]: net[l]+=s
    n+= a!=sorted((l,s) for l,s in net.items() if s)
print("words where net visits differ from the reduced word:",n)
