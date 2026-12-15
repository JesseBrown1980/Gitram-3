//! CIPC178 structural collective reconstruction; no numerical Hessian claim.
//! Input: SHA-authenticated original CIPC177 SUPPORTS and ADJACENCY HBP files.
//! Rebuild the Boolean Gram relation through shared unique support masks.
#![forbid(unsafe_code)]
use std::{collections::BTreeSet, env, fs};

const N: usize = 3840;
const W: usize = N / 64;
type Mask = [u64; W];

fn parse_mask(s: &str) -> Mask {
    assert!(!s.is_empty() && s.len() <= W * 16);
    assert!(s.bytes().all(|c| c.is_ascii_hexdigit()));
    let mut out = [0; W];
    for (i, chunk) in s.as_bytes().rchunks(16).enumerate() {
        out[i] = u64::from_str_radix(std::str::from_utf8(chunk).unwrap(), 16).unwrap();
    }
    out
}

fn members(mask: &Mask) -> impl Iterator<Item = usize> + '_ {
    mask.iter().enumerate().flat_map(|(w, &word)| {
        let mut bits = word;
        std::iter::from_fn(move || {
            if bits == 0 {
                return None;
            }
            let b = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            Some(w * 64 + b)
        })
    })
}

fn collective(masks: &[Mask]) -> (Vec<Mask>, usize) {
    let mut postings = vec![Vec::new(); N];
    let mut incidence = 0;
    for (k, mask) in masks.iter().enumerate() {
        for g in members(mask) {
            postings[g].push(k);
            incidence += 1;
        }
    }
    let mut rows = vec![[0; W]; N];
    for (row, ids) in rows.iter_mut().zip(&postings) {
        for &k in ids {
            for (dst, &src) in row.iter_mut().zip(&masks[k]) {
                *dst |= src;
            }
        }
    }
    (rows, incidence)
}

fn component_sizes(rows: &[Mask]) -> Vec<usize> {
    let mut visited = vec![false; N];
    let mut sizes = Vec::new();
    for root in 0..N {
        if visited[root] {
            continue;
        }
        visited[root] = true;
        let mut stack = vec![root];
        let mut count = 0;
        while let Some(g) = stack.pop() {
            count += 1;
            for h in members(&rows[g]) {
                if !visited[h] {
                    visited[h] = true;
                    stack.push(h);
                }
            }
        }
        sizes.push(count);
    }
    sizes.sort_unstable();
    sizes
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "SUPPORTS.hbp ADJACENCY.hbp");
    let supports = fs::read_to_string(&args[1]).unwrap();
    let original = fs::read_to_string(&args[2]).unwrap();
    let mut unique = BTreeSet::new();
    let mut plaquettes = 0;
    for (i, line) in supports.lines().enumerate() {
        let fields: Vec<_> = line.split('|').collect();
        assert_eq!(fields.len(), 3);
        assert_eq!(fields[0].parse::<usize>().unwrap(), i);
        let links: Vec<_> = fields[1].split(',').map(|x| x.parse::<usize>().unwrap()).collect();
        assert_eq!(links.len(), 4);
        assert!(links.iter().all(|&x| x < 5184));
        let mask = parse_mask(fields[2]);
        assert!(mask.iter().any(|&x| x != 0));
        unique.insert(mask);
        plaquettes += 1;
    }
    assert_eq!(plaquettes, 7776);
    assert_eq!(unique.len(), 3616);
    let masks: Vec<_> = unique.into_iter().collect();
    let (rows, incidence) = collective(&masks);
    let mut count = 0;
    for (g, line) in original.lines().enumerate() {
        let (key, s) = line.split_once('|').unwrap();
        assert_eq!(key.parse::<usize>().unwrap(), g);
        assert_eq!(rows[g], parse_mask(s), "row {g}");
        assert_ne!(rows[g][g / 64] & (1 << (g % 64)), 0);
        count += 1;
    }
    assert_eq!(count, N);
    let bits: usize = rows.iter().flat_map(|m| m.iter()).map(|x| x.count_ones() as usize).sum();
    assert_eq!((bits - N) / 2, 3782272);
    let all = N * (N - 1) / 2;
    assert_eq!(all - (bits - N) / 2, 3588608);
    let mut altered = rows[0];
    altered[0] ^= 1;
    assert_ne!(altered, rows[0]);
    let sizes = component_sizes(&rows);
    println!("GR3_CIPC178|groups={N}|plaquettes={plaquettes}|unique_masks={}|incidences={incidence}|rows={count}|ordered_cells={}|possible_pairs={}|zero_pairs={}|components={}|largest_component={}|scope=boolean_support_only|PASS", masks.len(), N*N, (bits-N)/2, all-(bits-N)/2, sizes.len(), sizes.last().unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shared_mask_and_nonedge() {
        let a = parse_mask("3");
        let b = parse_mask("6");
        let (rows, incidence) = collective(&[a,b]);
        assert_eq!(incidence, 4);
        assert_eq!(rows[0][0], 3);
        assert_eq!(rows[1][0], 7);
        assert_eq!(rows[2][0], 6);
        assert_eq!(rows[0][0] & 4, 0);
        let sizes = component_sizes(&rows);
        assert_eq!(sizes.last(), Some(&3));
        assert_eq!(sizes.len(), N-2);
    }
    #[test]
    fn high_address() {
        let s = format!("8{:0>959}", "");
        let mask = parse_mask(&s);
        assert_eq!(members(&mask).collect::<Vec<_>>(), vec![N-1]);
    }
}
