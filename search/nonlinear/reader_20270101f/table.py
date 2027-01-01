# Own table for the Proposition (section 4) and own constants of section 3 and 5. Rational upper bounds.
from fractions import Fraction as F
import math
def up(x,d=12): return F(math.ceil(x*10**d),10**d)      # rational above a float (floats here are good to 1e-15 rel.)
Lb,Lx=F(16,10**6),F(63,10**6); v=F(1,10**12); cC=F(1,10**10)
# shift: |s| <= 1.01 v + .56 K^2 ; K = 10 Lb + Lx + s
s=F(4,10**8); K=10*Lb+Lx+s+v
assert F(101,100)*v+F(56,100)*K*K<=s
print("K0 = %.4e  s<= %.2e"%(K,F(101,100)*v+F(56,100)*K*K))
th={1:4*Lb,2:2*Lb+2*(Lx+s),4:4*(Lx+s)+cC}
print("angles",{k:"%.4e"%t for k,t in th.items()})
eps=F(1,100); k1=1/(1-K)
loadb,loadx=F(635,81),F(10,27)      # own enumeration: max over links of sum_f E_P |P| 1(l in P)
ef2=(K*k1)**2                        # e_f^2 <= ef2*E_P[(sum)^2]; sum_f 27 e_f^2 <= 27 ef2*(load)|.|^2
# omega_x^2 <= (1+eps)|x|^2 + (1+1/eps)*2*(e^2 + k1^2 v'^2)
def forms(cin,cface_b,wx_k,spp):
    """cost = sum cin*(6-n)... returns coefficients: b const, b times n, x (k=3 worst), v'
       cin: coeff of omega^2 per inside square, cface_b: per face square for int. links,
       wx_k(k): coefficient of omega_x^2, spp: coefficient of |s''_f| per face"""
    b0=6*cin; bn=cface_b-cin
    cx=max(wx_k(k) for k in range(4))
    # s'' <= k1*E_P[(sum_P omega + v')^2] <= k1*[(1+eps)E|P| sum omega^2 + (1+1/eps) v'^2]
    b0+=spp*k1*(1+eps)*loadb; cx2=spp*k1*(1+eps)*loadx
    tot=cx+cx2
    x=tot*(1+eps); extra=tot*(1+1/eps)*2          # times (e_f^2 + k1^2 v'^2) per crossing link
    b0+=extra*27*ef2*loadb; x+=extra*27*ef2*loadx
    vv=extra*27*k1**2+spp*k1*(1+1/eps)
    return b0,bn,x,vv
def toIG(b0,bn,x):
    I=b0*F(100,199)+max(bn,0)*F(5,4)+8*F(51,100)*x; G=F(27,10)*x
    return I,G
sh=lambda s: up(2*math.sinh(s)**2)
rows={}
bend=forms(4*th[1],4*th[2],lambda k:4*(k*th[4]+(6-k)*th[2]),54*th[4]+108*th[2])
bend_c=forms(4*th[1],4*th[2],lambda k:4*(k*th[4]+(6-k)*th[2]),54*th[4])
s1,s2=sh(1/25),sh(1/50)
wei=forms(F(0),4*s2,lambda k:4*(k*s1+(6-k)*s2),54*s1*th[4]+108*s2*th[2])
turn=99*(2*(Lx+s)+Lb)**2
tur=forms(4*turn,4*turn,lambda k:4*(6-k)*turn,F(0))
for nme,f in (("bending",bend),("bending, s'' cancels in face squares",bend_c),("weights",wei),("turning",tur)):
    I,G=toIG(*f[:3]); rows[nme]=(I,G,f[3]); print("%-40s I %.4f  G %.4f   v'^2: %.3g beta"%(nme,I,G,f[3]))
I=F(99,100)*(1-th[2]**2)-sum(rows[r][0] for r in ("bending","weights","turning"))
G=F(99,100)*(1-th[2]**2)-sum(rows[r][1] for r in ("bending","weights","turning"))
den=(F(100,199)+8*F(51,100),F(27,10))
print("left: I %.4f G %.4f ; per link: %.4f and %.4f -> %.4f beta"%(I,G,I/den[0],G/den[1],min(I/den[0],G/den[1])))
print("v' coefficient lost in total: %.3g beta (draft: 1e7 beta); 1/tau^2 >= 1e8 beta"%sum(rows[r][2] for r in ("bending","weights","turning")))
# upper bound
up_=forms(4+4*th[1],4+4*th[2],lambda k:4*(6+k*th[4]+(6-k)*th[2]),54*th[4]+108*th[2])
# careful: xi<=sum omega, all 6 squares
b=up_[0]+3*max(up_[1],0); print("upper bound: internal link %.2f, crossing link %.2f (draft 26.1), v' %.3g beta -> needs <= 30, and v': 1/tau^2+.. <= 75/tau^2"%(b,up_[2],up_[3]))
# how far can the rate go with this table?
for R in (25,24,22,20,18):
    s1,s2=sh(1/R),sh(1/(2*R))
    w=forms(F(0),4*s2,lambda k:4*(k*s1+(6-k)*s2),54*s1*th[4]+108*s2*th[2]); Iw,Gw=toIG(*w[:3])
    print("rate 1/%d: left per link %.4f"%(R,(F(99,100)-rows["bending"][0]-Iw-rows["turning"][0])/den[0]))
print("walls: per block with four faces: b,x: %.4e beta ; v: %.0f"%(F(1,10)*(216*Lb**2+108*Lx**2), 4*100**2/4))
print("2*300^2*sqrt: %.3f sqrt(beta) + %.3e ; with 1/(2e7): %.3f"%(2*300**2*math.sqrt(F(1,10)*(216*Lb**2+108*Lx**2)),2*300**2*100,2*300**2*math.sqrt(1/2e7)))
print("12 sqrt2 = %.4f"%(12*math.sqrt(2)))
