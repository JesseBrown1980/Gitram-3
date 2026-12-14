//! CIPC181 — source-field parameterized plaquette derivatives.
//! Native residue verification of the local exact-integer pilot, not chart transfer.
//! Field centers are unscaled integers with common denominator 2^80.
#![forbid(unsafe_code)]
use std::{env, fs};

type Q=[i128;4];
type Site=[usize;4];
const PRIMES:[i128;3]=[2147483647,2147483629,2147483587];
const E:[Q;3]=[[0,1,0,0],[0,0,1,0],[0,0,0,1]];
fn qm([w,x,y,z]:Q,[v,i,j,k]:Q,p:i128)->Q {
    [w*v-x*i-y*j-z*k,w*i+x*v+y*k-z*j,w*j-x*k+y*v+z*i,w*k+x*j-y*i+z*v].map(|a|a.rem_euclid(p))
}
fn conj([w,x,y,z]:Q,p:i128)->Q {[w,-x,-y,-z].map(|v|v.rem_euclid(p))}
fn scalar(a:Q,b:Q,p:i128)->i128 {(a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]).rem_euclid(p)}
// Independent left-associated ordered product. No bank or pair cache.
fn reference(q:[Q;4],p:i128)->i128 {qm(qm(qm(q[0],q[1],p),q[2],p),q[3],p)[0]}
fn idx(s:Site,m:usize)->usize {4*s.into_iter().fold(0,|n,x|6*n+x%6)+m}
fn step(mut s:Site,m:usize)->Site {s[m]+=1;s}
struct Half {base:Q, first:[Q;6], mixed:[[Q;3];3]}
fn half(x:Q,y:Q,dx:[Q;3],dy:[Q;3],p:i128)->Half {
    Half {base:qm(x,y,p),first:std::array::from_fn(|i|if i<3 {qm(dx[i],y,p)}else{qm(x,dy[i-3],p)}),
        mixed:std::array::from_fn(|i|std::array::from_fn(|j|qm(dx[i],dy[j],p)))}
}
fn read(path:&str)->Vec<Q> {
    let s=fs::read_to_string(path).unwrap();let mut lines=s.lines();
    assert_eq!(lines.next().unwrap().parse::<i128>().unwrap(),1<<80);
    let mut links=Vec::new();
    for (i,line) in lines.enumerate(){
        let v:Vec<i128>=line.split_whitespace().map(|x|x.parse().unwrap()).collect();
        assert_eq!(v.len(),6);assert_eq!(v[0],i as i128);assert!(v[5]>=0);
        links.push([v[1],v[2],v[3],v[4]]);
    }
    assert_eq!(links.len(),5184);links
}
fn replay(raw:&[Q],p:i128) {
    let u:Vec<Q>=raw.iter().map(|q|q.map(|x|x.rem_euclid(p))).collect();
    let c:Vec<Q>=u.iter().map(|&q|conj(q,p)).collect();
    let d:Vec<[Q;3]>=u.iter().map(|&q|E.map(|e|qm(q,e,p))).collect();
    let cd:Vec<[Q;3]>=d.iter().map(|a|a.map(|q|conj(q,p))).collect();
    let (mut plaquettes,mut gradients,mut hessians,mut zeros)=(0,0,0,0);
    for a in 0..6 {for b in 0..6 {for c0 in 0..6 {for d0 in 0..6 {
        let s=[a,b,c0,d0];
        for i in 0..4 {for j in i+1..4 {
            let [a,b,c0,d0]=[idx(s,i),idx(step(s,i),j),idx(step(s,j),i),idx(s,j)];
            let base=[u[a],u[b],c[c0],c[d0]];
            let ds=[d[a],d[b],cd[c0],cd[d0]];
            let l=half(base[0],base[1],ds[0],ds[1],p);
            let r=half(base[2],base[3],ds[2],ds[3],p);
            let w=scalar(l.base,r.base,p);assert_eq!(w,reference(base,p));
            for k in 0..12 {
                let g=if k<6 {-scalar(l.first[k],r.base,p)}else{-scalar(l.base,r.first[k-6],p)};
                let mut q=base;q[k/3]=ds[k/3][k%3];
                assert_eq!(g.rem_euclid(p),(-reference(q,p)).rem_euclid(p));gradients+=1;
                for m in k..12 {
                    let h=if k==m {w}else if k/3==m/3 {zeros+=1;0}
                        else if m<6 {-scalar(l.mixed[k][m-3],r.base,p)}
                        else if k>=6 {-scalar(l.base,r.mixed[k-6][m-9],p)}
                        else {-scalar(l.first[k],r.first[m-6],p)};
                    let expected=if k==m {
                        let mut q=base;q[k/3]=q[k/3].map(|x|(-x).rem_euclid(p));-reference(q,p)
                    }else if k/3==m/3 {0}else{
                        let mut q=base;q[k/3]=ds[k/3][k%3];q[m/3]=ds[m/3][m%3];-reference(q,p)
                    };
                    assert_eq!(h.rem_euclid(p),expected.rem_euclid(p));hessians+=1;
                }
            }
            plaquettes+=1;
        }}
    }}}}
    assert_eq!((plaquettes,gradients,hessians,zeros),(7776,93312,606528,93312));
    println!("GR3_CIPC181_RESIDUE|prime={p}|plaquettes={plaquettes}|gradients={gradients}|hessians={hessians}|same_link_zeros={zeros}|scope=ambient_center_residues|PASS|json=0");
}
fn main(){
    let args:Vec<_>=env::args().collect();assert_eq!(args.len(),2,"FIELD-BALLS.hbp");
    let raw=read(&args[1]);for p in PRIMES {replay(&raw,p);}
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn orientation_and_sign(){
        let p=PRIMES[0];assert_eq!(qm(E[0],E[1],p),E[2]);
        assert_eq!(qm(E[1],E[0],p),conj(E[2],p));
        assert_eq!(qm(E[0],E[0],p),[p-1,0,0,0]);
        let q=[2,3,5,7];assert_eq!(conj(qm(q,E[0],p),p),qm(conj(E[0],p),conj(q,p),p));
    }
}
