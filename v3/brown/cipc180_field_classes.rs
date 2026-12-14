//! CIPC180: distinguish numerical Wilson values inside shared translation templates.
//! Read authenticated CIPC170 FIELD-BALLS.hbp. All arithmetic integer-only.
//! Outward rounding from 2^80 to 2^56 keeps quaternion products inside i128.
#![forbid(unsafe_code)]
use std::{collections::BTreeMap, env, fs};
const S: i128 = 1<<56;
const DOWN: i128 = 1<<24;
type I = (i128,i128);
type Q = [I;4];
type Site = [usize;4];
type Class = (Site,usize,usize);
fn ceil(n:i128,d:i128)->i128 { -(-n).div_euclid(d) }
fn neg((l,h):I)->I {(-h,-l)}
fn sum(a:[I;4])->I {(a.iter().map(|x|x.0).sum(),a.iter().map(|x|x.1).sum())}
fn mul(a:I,b:I)->I {
    let v=[a.0*b.0,a.0*b.1,a.1*b.0,a.1*b.1];
    (v.iter().min().unwrap().div_euclid(S),ceil(*v.iter().max().unwrap(),S))
}
fn qm([w,x,y,z]:Q,[v,i,j,k]:Q)->Q {
    [sum([mul(w,v),neg(mul(x,i)),neg(mul(y,j)),neg(mul(z,k))]),
     sum([mul(w,i),mul(x,v),mul(y,k),neg(mul(z,j))]),
     sum([mul(w,j),mul(y,v),mul(z,i),neg(mul(x,k))]),
     sum([mul(w,k),mul(z,v),mul(x,j),neg(mul(y,i))])]
}
fn conj([w,x,y,z]:Q)->Q {[w,neg(x),neg(y),neg(z)]}
fn idx(s:Site,m:usize)->usize {4*s.into_iter().fold(0,|n,x|6*n+x%6)+m}
fn step(mut s:Site,m:usize)->Site {s[m]+=1;s}
fn identity()->Q {[(S,S),(0,0),(0,0),(0,0)]}
fn separation(a:I,b:I)->i128 {(a.0-b.1).max(b.0-a.1)}
fn read(path:&str)->Vec<Q> {
    let s=fs::read_to_string(path).unwrap();
    let mut lines=s.lines();
    assert_eq!(lines.next().unwrap().parse::<i128>().unwrap(),1<<80);
    let mut links=Vec::new();
    for (i,line) in lines.enumerate() {
        let v:Vec<i128>=line.split_whitespace().map(|x|x.parse().unwrap()).collect();
        assert_eq!(v.len(),6);assert_eq!(v[0],i as i128);
        let r=v[5];assert!((0..=1<<80).contains(&r));
        let a=std::array::from_fn(|j| {
            let n=v[j+1];assert!((-(1<<81)..=1<<81).contains(&n));
            ((n-r).div_euclid(DOWN),ceil(n+r,DOWN))
        });
        assert!(a.iter().all(|x|x.0>=-S-2 && x.1<=S+2));
        links.push(a);
    }
    assert_eq!(links.len(),5184);links
}
fn main() {
    let args:Vec<_>=env::args().collect();assert_eq!(args.len(),2,"FIELD-BALLS.hbp");
    let links=read(&args[1]);
    let mut classes:BTreeMap<Class,Vec<I>>=BTreeMap::new();
    for a in 0..6 {for b in 0..6 {for c in 0..6 {for d in 0..6 {
        let s=[a,b,c,d];
        for i in 0..4 {for j in i+1..4 {
            let ids=[idx(s,i),idx(step(s,i),j),idx(step(s,j),i),idx(s,j)];
            let q=ids.iter().enumerate().fold(identity(),|p,(k,&l)|qm(p,if k<2 {links[l]}else{conj(links[l])}));
            classes.entry((s.map(|x|x%3),i,j)).or_default().push(q[0]);
        }}
    }}}}
    assert_eq!(classes.len(),486);
    let mut count=0;let mut rejected=0;let mut least=i128::MAX;let mut min_trace=i128::MAX;
    for entries in classes.values() {
        assert_eq!(entries.len(),16);
        for (i,&a) in entries.iter().enumerate() {
            min_trace=min_trace.min(a.0);
            for &b in &entries[i+1..] {
                let gap=separation(a,b);count+=1;rejected+=usize::from(gap>0);least=least.min(gap);
            }
        }
    }
    assert_eq!((count,rejected,least,min_trace),(58320,58320,317246,72017621025954686));
    println!("GR3_CIPC180|links=5184|plaquettes=7776|classes=486|pairs={count}|separated={rejected}|least_gap_2p56={least}|min_trace_2p56={min_trace}|scope=wilson_scalar_translation_nonidentity|PASS|json=0");
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn products_and_overlap() {
        let x=[(0,0),(S,S),(0,0),(0,0)];
        let y=[(0,0),(0,0),(S,S),(0,0)];
        assert_eq!(qm(x,conj(x)),identity());
        assert_ne!(qm(x,y),qm(y,x));
        assert!(separation((1,3),(3,5))<=0);
        assert_eq!(separation((1,3),(4,5)),1);
        assert_eq!(mul((-1,-1),(1,1)),(-1,0));
    }
}
