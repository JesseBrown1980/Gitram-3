//! Independent CIPC166 receipt census, not a recomputation of the matrices.
#![forbid(unsafe_code)]
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

const FIELD: &str = "efbe90f6397096ee0d04aa4845eb44f1209d917e27325d617c1c8f85d09f5fb2";
const RULE: &str = "d81d13cb6c66a555dddd091ac7cbc034cf84b07512cfd9b0701786bfa043f545";
const PATTERNS: [&str; 5] = ["1,1", "1,-1", "1,0", "0,1", "0,0"];
const PILOT: [&str; 5] = [
    "a6701608bb5b48f38a6e81328005278b5e87135ba9fb3fc1f6600324047e7389",
    "1e31e903ff4a54a9b595ceda5f81b04baf79ef274ae88f30a687b2ce165e8e2a",
    "096fd2afe1550e4bc9269d314bbab3e81b232618513f09ea5807605af1d38dc1",
    "44444dc67c9c5e942ea8c65377e689ed845c2b7e102e9c981816b423c67afa58",
    "90b69ca5b6e88f2f2c79687450317ff1493379d53aa57eeb7ee07c41057c1562",
];
fn fields<'a>(row: &'a str, tag: &str, names: &[&str]) -> Result<BTreeMap<&'a str, &'a str>, &'static str> {
    let mut parts = row.split('|');
    if parts.next() != Some(tag) || parts.next_back() != Some("PASS") { return Err("tag/status"); }
    let mut map = BTreeMap::new();
    for part in parts {
        let (k,v) = part.split_once('=').ok_or("field")?;
        if !names.contains(&k) || map.insert(k,v).is_some() { return Err("field identity"); }
    }
    if map.len()!=names.len() { return Err("field coverage"); }
    Ok(map)
}
fn census(rows: &str) -> Result<u64, &'static str> {
    let mut pieces = BTreeMap::new();
    let mut squares = BTreeSet::new();
    let mut cells = BTreeSet::new();
    let mut least = u64::MAX;
    for line in rows.lines() {
        let tag = line.split('|').next().ok_or("tag")?;
        let keys: &[&str] = match tag {
            "CIPC166_PIECE" => &["base","plane","pattern","n","sha256","slack"],
            "CIPC166_SQUARE" => &["base","plane","patterns","six_share_enclosures"],
            "CIPC166_CELL" => &["base","field_sha256","rule_sha256","pieces"],
            _ => return Err("unknown row"),
        };
        let v = fields(line,tag,keys)?;
        let base: usize = v["base"].parse().map_err(|_|"base")?;
        if base >= 16 { return Err("base range"); }
        if tag == "CIPC166_CELL" {
            if v["field_sha256"] != FIELD || v["rule_sha256"] != RULE || v["pieces"] != "30" || !cells.insert(base) {
                return Err("cell identity");
            }
            continue;
        }
        let plane: usize = v["plane"].parse().map_err(|_|"plane")?;
        if plane >= 6 { return Err("plane range"); }
        if tag == "CIPC166_SQUARE" {
            if v["patterns"] != "5" || v["six_share_enclosures"] != "PASS" || !squares.insert((base,plane)) {
                return Err("square identity");
            }
            continue;
        }
        let pattern = PATTERNS.iter().position(|p| *p == v["pattern"]).ok_or("pattern")?;
        let digest = v["sha256"];
        let slack: u64 = v["slack"].parse().map_err(|_|"slack")?;
        if v["n"] != "2880" || digest.len()!=64 || !digest.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c)) || slack < (1_u64<<61) {
            return Err("native certificate");
        }
        if pieces.insert((base,plane,pattern),digest).is_some() { return Err("duplicate piece"); }
        least=least.min(slack);
    }
    if pieces.len()!=480 || squares.len()!=96 || cells.len()!=16 { return Err("incomplete"); }
    for (i, expected) in PILOT.iter().enumerate() {
        if pieces.get(&(9,0,i)) != Some(expected) { return Err("pilot digest"); }
    }
    Ok(least)
}
fn main() {
    let path = std::env::args_os().nth(1).expect("rows path");
    let rows = std::fs::read_to_string(Path::new(&path)).expect("rows");
    let least = census(&rows).expect("CIPC166 census");
    println!("GR3_CIPC166_RECOVERY|cells=16|squares=96|pieces=480|pilot=5|least_slack={least}|scope=receipt_census|json=0");
}
#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> String {
        let mut s=String::new();
        for b in 0..16 {
            for p in 0..6 {
                for (i,pat) in PATTERNS.iter().enumerate() {
                    let h = if b==9 && p==0 { PILOT[i] } else { FIELD };
                    s.push_str(&format!("CIPC166_PIECE|base={b}|plane={p}|pattern={pat}|n=2880|sha256={h}|slack=2305843009213693952|PASS\n"));
                }
                s.push_str(&format!("CIPC166_SQUARE|base={b}|plane={p}|patterns=5|six_share_enclosures=PASS|PASS\n"));
            }
            s.push_str(&format!("CIPC166_CELL|base={b}|field_sha256={FIELD}|rule_sha256={RULE}|pieces=30|PASS\n"));
        }
        s
    }
    #[test]
    fn exact_coverage_and_controls() {
        let rows=fixture();
        assert_eq!(census(&rows),Ok(1_u64<<61));
        let first=rows.lines().next().unwrap();
        assert!(census(&format!("{rows}{first}\n")).is_err());
        assert!(census(rows.split_once('\n').unwrap().1).is_err());
        assert!(census(&rows.replacen("n=2880","n=2879",1)).is_err());
        assert!(census(&rows.replacen(PILOT[0],FIELD,1)).is_err());
        assert!(census(&rows.replacen(RULE,FIELD,1)).is_err());
        assert!(census(&rows.replacen("2305843009213693952","2305843009213693951",1)).is_err());
    }
}
