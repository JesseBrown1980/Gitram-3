#![forbid(unsafe_code)]
#![deny(clippy::float_arithmetic)]
// Bounded exact arithmetic controls for external formula intake, not proofs.
fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 { (a,b)=(b,a%b); }
    a
}
fn reduce(n:u128,d:u128)->(u128,u128) { let g=gcd(n,d); (n/g,d/g) }
// Integer weights <= 1000; caller rescales if using rational weights.
pub fn rectangular(mut w:[u128;3])->Option<(u128,u128)> {
    if w.iter().any(|&x|x>1000) {return None;}
    w.sort_unstable_by(|a,b|b.cmp(a));
    let [x,y,z]=w;
    if z==0 {return Some((x+y,1));}
    let h=((x+y)*z).saturating_sub(x*y);
    let d=4*x*y*z;
    Some(reduce((x+y)*d+h*h,d))
}
fn rad(mut n:u128)->u128 {
    let mut r=1;
    let mut p=2;
    while p<=n/p {
        if n%p==0 {r*=p;while n%p==0 {n/=p;}}
        p+=1;
    }
    r*n
}
// epsilon=1/2: compare c^2 / rad(abc)^3 using only integers.
pub fn abc_half(limit:u128)->Option<(u128,(u128,u128),Vec<[u128;3]>)> {
    if !(2..=243).contains(&limit) {return None;}
    let (mut n,mut d)=(0,1);
    let mut count=0;
    let mut winners=Vec::new();
    for c in 2..=limit {for a in 1..c {
        let b=c-a;
        if gcd(a,b)!=1 {continue;}
        count+=1;
        let (x,y)=(c*c,rad(a*b*c).pow(3));
        match (x*d).cmp(&(n*y)) {
            std::cmp::Ordering::Greater=>{(n,d)=(x,y);winners.clear();winners.push([a,b,c]);}
            std::cmp::Ordering::Equal=>winners.push([a,b,c]),
            std::cmp::Ordering::Less=>{}
        }
    }}
    Some((count,reduce(n,d),winners))
}
pub fn word_counts(n:usize)->Option<Vec<u128>> {
    if n>243 {return None;}
    let mut d=vec![1_u128,0,1];
    for k in 3..=n {d.push(d[k-2].checked_add(d[k-3])?);}
    d.truncate(n+1);
    Some(d)
}
#[derive(Clone,Copy,PartialEq,Eq,Debug)]
pub struct ProofIdentity {
    pub source:[u8;32],pub statement:[u8;32],pub closure:[u8;32],
    pub toolchain:[u8;32],pub policy:[u8;32],
}
#[derive(Clone,Copy,Debug)]
pub struct Checks {
    pub identity:ProofIdentity,
    pub statement_match:bool,pub axioms_allowed:bool,pub default_kernel:bool,pub independent_kernel:bool,
    pub complete_closure:bool,
}
// Metadata gate only. Caller must authenticate each check and verifier identity.
pub fn admit_verified(expected:ProofIdentity, r:Checks)->bool {
    r.identity==expected && r.statement_match && r.axioms_allowed &&
    r.default_kernel && r.independent_kernel && r.complete_closure
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn exact_controls() {
        assert_eq!(rectangular([1,1,1]),Some((9,4)));
        assert_eq!(rectangular([2,2,1]),Some((4,1)));
        assert_eq!(rectangular([2,3,2]),Some((16,3)));
        assert_eq!(rectangular([2,2,3]),rectangular([3,2,2]));
        assert_eq!(rectangular([0,1,2]),Some((3,1)));
        assert_eq!(rectangular([1001,1,1]),None);
        assert_eq!(abc_half(243),Some((18055,(2048,3375),vec![[3,125,128],[125,3,128]])));
        assert_eq!(word_counts(27).unwrap()[27],816);
        assert_eq!(word_counts(4),Some(vec![1,0,1,1,1]));
    }
    #[test] fn proof_hold_controls() {
        let i=ProofIdentity{source:[1;32],statement:[2;32],closure:[3;32],toolchain:[4;32],policy:[5;32]};
        let r=Checks{identity:i,statement_match:true,axioms_allowed:true,default_kernel:true,independent_kernel:true,complete_closure:true};
        assert!(admit_verified(i,r));
        assert!(!admit_verified(i,Checks{statement_match:false,..r}));
        assert!(!admit_verified(i,Checks{complete_closure:false,..r}));
        assert!(!admit_verified(i,Checks{independent_kernel:false,..r}));
        assert!(!admit_verified(i,Checks{axioms_allowed:false,..r}));
        assert!(!admit_verified(i,Checks{identity:ProofIdentity{statement:[9;32],..i},..r}));
    }
}
