// Appended to the unmodified, SHA-pinned CIPC147 source in the build directory.
// The original PERMS, AXES and transform functions are used directly.
type Interval = (i128, i128);
type Hessian = [[Interval; 6]; 6];

fn read_coupled() -> Hessian {
    let text = std::fs::read_to_string(std::env::var("CIPC177_COUPLED").unwrap()).unwrap();
    let mut h = [[(0,0);6];6];
    let mut seen = [[false;6];6];
    for line in text.lines().filter(|s| s.starts_with("CIPC177_COUPLED_H|")) {
        let f: Vec<_> = line.split('|').collect();
        assert_eq!(f.len(),5);
        let i: usize = f[1].strip_prefix("i=").unwrap().parse().unwrap();
        let j: usize = f[2].strip_prefix("j=").unwrap().parse().unwrap();
        let (lo,hi) = f[3].strip_prefix("interval_2p40=").unwrap().split_once(',').unwrap();
        let x: Interval = (lo.parse().unwrap(),hi.parse().unwrap());
        assert!(i<=j && j<6 && !seen[i][j] && x.0<=x.1);
        h[i][j]=x; h[j][i]=x;
        seen[i][j]=true; seen[j][i]=true;
    }
    assert!(seen.iter().flatten().all(|&x| x));
    h
}

fn signed(x: Interval, s: i32) -> Interval {
    match s {1=>x, -1=>(-x.1,-x.0), _=>panic!("invalid sign")}
}
fn magnitude(x: Interval) -> i128 {x.0.abs().max(x.1.abs())}
fn physical_floor(h: &Hessian) -> i128 {
    h.iter().enumerate().map(|(i,r)| {
        let off: i128 = r.iter().enumerate().filter(|(j,_)| *j!=i).map(|(_, &x)| magnitude(x)).sum();
        (r[i].0-off).div_euclid(if i<3 {2} else {6})
    }).min().unwrap()
}
fn cross_square(h: &Hessian) -> i128 {
    h[..3].iter().flat_map(|r| &r[3..]).map(|&x| magnitude(x).pow(2)).sum()
}
fn view(p: [usize;3], m: usize) -> [[i32;3];3] {
    // Q is recovered from the original transformation on the unit axes.
    let cols=AXES.map(|v| transform(v,p,m));
    std::array::from_fn(|i| std::array::from_fn(|j| cols[j][i]))
}
#[test]
fn cipc179_original_brown_signed_transport() {
    let h=read_coupled();
    let mut views=Vec::new();
    for p in PERMS {for m in 0..8 {views.push(view(p,m));}}
    let mut checks=0;
    let mut wrong=0;
    let mut unique=BTreeSet::new();
    let floor=physical_floor(&h);
    let cross=cross_square(&h);
    assert_eq!(floor,6214490015238);
    assert_eq!(cross,6770605246740812805769);
    for a in &views {for b in &views {
        let q: [[i32;6];6]=std::array::from_fn(|i| std::array::from_fn(|j| match (i<3,j<3) {
            (true,true)=>a[i][j],(false,false)=>b[i-3][j-3],_=>0
        }));
        let mut perm=[0;6]; let mut signs=[0;6];
        for (i,row) in q.iter().enumerate() {
            let ids: Vec<_>=row.iter().enumerate().filter(|(_,x)| **x!=0).collect();
            assert_eq!(ids.len(),1);
            (perm[i],signs[i])=(ids[0].0,*ids[0].1);
        }
        assert_eq!(perm.iter().copied().collect::<BTreeSet<_>>().len(),6);
        let t: Hessian=std::array::from_fn(|i| std::array::from_fn(|j| signed(h[perm[i]][perm[j]],signs[i]*signs[j])));
        assert_eq!(physical_floor(&t),floor);
        assert_eq!(cross_square(&t),cross);
        // Exact inverse registration by the transpose of Q.
        let mut back=[[(0,0);6];6];
        for i in 0..6 {for j in 0..6 {
            back[perm[i]][perm[j]]=signed(t[i][j],signs[i]*signs[j]);
        }}
        for i in 0..6 {for j in i..6 {
            assert_eq!(back[i][j],h[i][j]);
            checks+=1;
            if t[i][j]!=h[i][j] {wrong+=1;}
        }}
        unique.insert(t);
    }}
    assert_eq!((checks,wrong,unique.len()),(48384,40320,1152));
    println!("GR3_CIPC179|groups=338,339|view_pairs=2304|interval_checks={checks}|unregistered_mismatches={wrong}|unique_views={}|floor_2p40={floor}|cross_square={cross}|scope=coordinate_transport_of_frozen_intervals|PASS|json=0",unique.len());
}
