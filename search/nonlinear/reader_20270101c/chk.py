import sys,io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from last import coarse
for n in (22000,21900,21500): print(n,"%.6f %.6f %.6f %.6f %.8f"%coarse(1/n,1/n),"allowed",1/1700)
