s=open('/home/claude/readers/r136/work/prog/states.c').read()
s=s.replace("I a,b;rho(q,&a,&b);","I a,b;rho(q,&a,&b);printf(\"Q \");for(int l=0;l<24;l++)printf(\"%d\",q[l]);printf(\" %ld %.12f\\n\",o,(double)b/(double)DEN);")
open('states_each.c','w').write(s)
