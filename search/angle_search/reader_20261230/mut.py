# the damage controls of test_ym4_review134.py, run with its own functions, temporary files in my folder
import importlib.util,sys,tempfile,time; sys.dont_write_bytecode=True
from pathlib import Path
p="/home/claude/readers/r134/repo/tests/test_ym4_review134.py"; s=importlib.util.spec_from_file_location("t",p); t=importlib.util.module_from_spec(s); s.loader.exec_module(t)
tab=t.BOX/t.TABLE[0]; W="/home/claude/readers/r134/work"
code,out,err=t.run(t.BOX/"window134.py",tab,True); print("window134 -O identical:",out==(t.ATLAS/t.PAIRS[0][2]).read_bytes(),flush=True)
for name,old,new,exp,fast in t.MUTATIONS:
    src=(t.BOX/name).read_text(); assert src.count(old)==1
    with tempfile.TemporaryDirectory(dir=W) as d:
        b=Path(d)/"bad.py"; b.write_text(src.replace(old,new)); a=time.time(); code,_,err=t.run(b,tab,fast=fast)
    print("rejected" if code and err.decode().rstrip().endswith("Error: "+exp) else "NOT AS EXPECTED",name,exp,"%.0fs"%(time.time()-a),flush=True)
for old,new,exp,fast in t.SPOILS:
    tx=tab.read_text(); assert tx.count(old)==1
    with tempfile.TemporaryDirectory(dir=W) as d:
        b=Path(d)/"bad.txt"; b.write_text(tx.replace(old,new)); code,_,err=t.run(t.BOX/"window134.py",b,fast=fast)
    print("rejected" if code and err.decode().rstrip().endswith("Error: "+exp) else "NOT AS EXPECTED","table",exp,flush=True)
print("END")
