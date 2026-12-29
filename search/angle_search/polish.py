# stage A: settle the parameters with the corrected charges, then average them; stage B: fixed rational parameters, average the splittings
import sys, model_b as MB; from model_b import *
def stageA(ch,st,its,avg):
    acc=None; cols,st2,data=optimise(ch,its,st,lr=.004,lrY=.15,lrQ=.04,eta=.08,log=40,keep_from=its-avg)
    b,w=combine(cols[::2]); d2=data[::2]; print("stage A: best combination",round(float(b),4),"uniform average",round(la.eigvalsh(sum(c.astype(float) for c in cols)/len(cols))[0],4),flush=True)
    w=.7*np.array(w)+.3/len(d2); x=sum(a*z[0] for a,z in zip(w,d2)); Y=sum(a*z[1].astype(float) for a,z in zip(w,d2)); Q=sum(a*z[2].astype(float) for a,z in zip(w,d2)); C=sum(a*z[3].astype(float) for a,z in zip(w,d2)); return dict(x=x,Y=symY(Y),Q=projQ(Q),C=C,H=st2['H'],w=st2['w'],b=b)
if __name__=="__main__":
    inv=int(sys.argv[1]); rr=float(sys.argv[2]); MB.RHO=float(sys.argv[3]); st=pickle.load(open(sys.argv[4],'rb')); st['H']=st['H']*.8; ch=Charges(inv,rr); o=stageA(ch,st,int(sys.argv[6]),int(sys.argv[7])); pickle.dump(o,open(sys.argv[5],'wb')); print("max |Y|",abs(o['Y']).max(),"|Q|",abs(o['Q']).max(),"shares",np.round(o['x'],4).tolist())
