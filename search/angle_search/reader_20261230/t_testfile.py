import importlib.util,sys; sys.dont_write_bytecode=True
R="/home/claude/readers/r134/repo/tests/"
def load(p,n): s=importlib.util.spec_from_file_location(n,p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
t=load(R+"test_ym4_review134.py","t134"); t.two_faces(); t.return_constant()
import hashlib,pathlib
for prog,pw,rec,rw in t.PAIRS:
    print(prog, hashlib.sha256((t.BOX/prog).read_bytes()).hexdigest()==pw, rec, hashlib.sha256((t.ATLAS/rec).read_bytes()).hexdigest()==rw)
print("table", hashlib.sha256((t.BOX/t.TABLE[0]).read_bytes()).hexdigest()==t.TABLE[1])
# recon134: does its own guard stop a reference share r <= 1/10 ?
import tempfile
m=load(R+"review134/recon134.py","recon")
txt=open(R+"review134/table134.txt").read()
for ref in ("125 1000","95 1000","50 1000"):
    f=tempfile.NamedTemporaryFile("w",dir="/home/claude/readers/r134/work",suffix=".txt",delete=False); f.write(txt.replace("reference|125 1000","reference|"+ref)); f.close()
    try:
        p=m.Proof(f.name); 
        p.gram={}
        for word,c,_ in p.words:
            for e,u in word:
                for g,v in word: p.gram[e,g]=p.gram.get((e,g),0)+u*v*c
        p.rest(); print("recon134 with r =",ref,": guard passed, return charge =",p.back/10**18)
    except ArithmeticError as e: print("recon134 with r =",ref,": stopped by",e)
    import os; os.unlink(f.name)
w=load(R+"review134/window134.py","win134"); t_=w.read_table(R+"review134/table134.txt"); t_["reference"]="95 1000"
try: w.Model(t_); print("window134 accepts r = 95/1000")
except ValueError as e: print("window134 with r = 95/1000: stopped by",e)
