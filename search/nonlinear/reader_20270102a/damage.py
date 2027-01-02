# My own damaged copies of the two gas programs, judged with the draft's own criterion (test_gas.py: run, common, close).
import sys,tempfile
from pathlib import Path
G=Path("/home/claude/readers0102/M/work/copy/draft/gas"); sys.path.insert(0,str(G)); sys.dont_write_bytecode=True
import test_gas as t
ref={n:t.common(t.run(G/n)[1]) for n in t.GOOD}
close=lambda p,q: all(100*abs(s-u)<=3*max(s,u) for s,u in zip(p,q))
B=[("gas147.py","diam = -(-SEP * 1000 // SLOW)","diam = 0 * SLOW","diameters of clusters left out"),
("gas147.py","NEAR = (2 * SEP + 1) ** 4","NEAR = 1","blocks near a block not counted"),
("gas147.py","TAIL = (2 * SLOW * FAST // (SLOW - FAST) + 1) ** 4","TAIL = 1","lattice sum of section 5 left out"),
("gas147.py","cutcost = x(4 * 8 * (CUT + 4) ** 3 * 486 * reach","cutcost = x(0 * reach","squares at the cut left out"),
("gas147.py","pair = x(TIMES ** 2 * differ, exp(10, FAST))","pair = x(TIMES ** 2 * differ, exp(8, FAST))","supports of the two gradients two blocks narrower"),
("gas147.py","differ = 4 * ball[3] * frozen","differ = 2 * ball[3] * frozen","|xi-xi~| <= sqrt2 |xi| instead of 2|xi|"),
("gas147.py",'("bi, bc = single_links()", "bi, bc = q(16, 10 ** 6), q(631, 10 ** 7)"), ','',"links near good blocks instead of the walls of K"),
("own147.py","across = e(120)","across = 0","diameters of clusters left out"),
("own147.py","near = bits(sum(count[:3001]))","near = 0","blocks near a block not counted"),
("own147.py","spread = bits(spread // N + 1)","spread = 0","lattice sum of section 5 left out"),
("own147.py","cut = mul(486 * sum(count[STOP - 1:STOP + 3]) * far","cut = mul(0 * far","squares at the cut left out")]
with tempfile.TemporaryDirectory() as tmp:
    box=Path(tmp)/"gas"; box.mkdir()
    for f in ("decay","full","coverage"): (Path(tmp)/f).symlink_to(G.parent/f)
    for i,(n,a,b,w) in enumerate(B):
        s=(G/n).read_text()
        if s.count(a)!=1: print(n,w,"DOES NOT APPLY",flush=True); continue
        p=box/("%d_%s"%(i,n)); p.write_text(s.replace(a,b)); c,o=t.run(p)
        other=ref["own147.py" if n=="gas147.py" else "gas147.py"]
        print(n,"|",w,"|","refused" if c else ("NOT NOTICED" if close(t.common(o),other) else "a number leaves"),flush=True)
