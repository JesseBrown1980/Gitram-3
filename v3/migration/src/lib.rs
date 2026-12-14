//! Checkpoint-first DAG admission. Receipts supplied here must already be
//! independently authenticated by the caller. No network or dispatch side effects.
#![forbid(unsafe_code)]
use gitram_fabric::{admit, Admission, Receipt, WorkKey};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub struct Task {
    pub key: WorkKey,
    pub dependencies: Vec<WorkKey>,
    pub lane: usize,
    pub cost: u64,
}
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Fault { Invalid, Duplicate, MissingDependency, Cycle, InvalidCheckpoint, InvalidLease, Budget }
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Plan {
    pub reused: Vec<WorkKey>,
    pub ready: Vec<WorkKey>,
    pub blocked: Vec<WorkKey>,
    pub admitted: Vec<WorkKey>,
}

pub fn plan(tasks: &[Task], verified: &[Receipt], leased: &[WorkKey], occupied: [u32; 5],
            unmanaged: u32, cursor: usize, mode: Admission) -> Result<Plan, Fault> {
    let mut graph = BTreeMap::new();
    for task in tasks {
        if task.lane >= 5 || task.cost == 0 { return Err(Fault::Invalid); }
        if graph.insert(task.key, task).is_some() { return Err(Fault::Duplicate); }
        if task.dependencies.iter().copied().collect::<BTreeSet<_>>().len() != task.dependencies.len() {
            return Err(Fault::Duplicate);
        }
    }
    for task in tasks {
        if task.dependencies.iter().any(|d| !graph.contains_key(d)) {
            return Err(Fault::MissingDependency);
        }
    }
    let mut visited = BTreeSet::new();
    while visited.len() < tasks.len() {
        let next: Vec<_> = graph.iter().filter(|(k,t)| !visited.contains(*k) &&
            t.dependencies.iter().all(|d| visited.contains(d))).map(|(k,_)| *k).collect();
        if next.is_empty() { return Err(Fault::Cycle); }
        visited.extend(next);
    }
    let mut complete = BTreeSet::new();
    for receipt in verified {
        if !graph.contains_key(&receipt.key) || !complete.insert(receipt.key) {
            return Err(Fault::InvalidCheckpoint);
        }
    }
    for key in &complete {
        if graph[key].dependencies.iter().any(|d| !complete.contains(d)) {
            return Err(Fault::InvalidCheckpoint);
        }
    }
    let mut inflight = BTreeSet::new();
    let mut lease_counts = [0_u32;5];
    for key in leased {
        let t = graph.get(key).ok_or(Fault::InvalidLease)?;
        if complete.contains(key) || !inflight.insert(*key) ||
            t.dependencies.iter().any(|d| !complete.contains(d)) {
            return Err(Fault::InvalidLease);
        }
        lease_counts[t.lane] = lease_counts[t.lane].checked_add(1).ok_or(Fault::Budget)?;
    }
    if lease_counts.iter().zip(occupied).any(|(&a,b)| a>b) { return Err(Fault::Budget); }
    let mut lanes: [Vec<&Task>;5] = std::array::from_fn(|_| Vec::new());
    let mut blocked = Vec::new();
    for t in graph.values() {
        if complete.contains(&t.key) || inflight.contains(&t.key) { continue; }
        if t.dependencies.iter().all(|d| complete.contains(d)) {
            lanes[t.lane].push(t);
        } else { blocked.push(t.key); }
    }
    let mut demand = [0_u32;5];
    for (i, lane) in lanes.iter_mut().enumerate() {
        lane.sort_by_key(|t| (std::cmp::Reverse(t.cost), t.key));
        demand[i] = u32::try_from(lane.len()).map_err(|_| Fault::Budget)?;
    }
    let grants = admit(occupied, demand, unmanaged, cursor, mode).map_err(|_| Fault::Budget)?;
    let ready = lanes.iter().flatten().map(|t| t.key).collect();
    let admitted = lanes.iter().zip(grants).flat_map(|(lane,g)| lane.iter().take(g as usize).map(|t| t.key)).collect();
    Ok(Plan { reused: complete.into_iter().collect(), ready, blocked, admitted })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn key(unit:u64) -> WorkKey {
        WorkKey {namespace:[1;32],source:[2;32],input:[3;32],contract:[4;32],toolchain:[5;32],algorithm:[6;32],unit}
    }
    fn task(unit:u64, deps:&[u64], lane:usize) -> Task {
        Task {key:key(unit),dependencies:deps.iter().map(|&d|key(d)).collect(),lane,cost:1}
    }
    fn receipt(unit:u64) -> Receipt { Receipt {key:key(unit),output:[7;32]} }
    #[test]
    fn resume_and_seal() {
        let tasks = [task(0,&[],0),task(1,&[],0),task(2,&[0,1],4)];
        let p = plan(&tasks,&[receipt(0)],&[key(1)],[1,0,0,0,0],0,0,Admission::Elastic).unwrap();
        assert_eq!(p.reused,vec![key(0)]);
        assert!(p.admitted.is_empty());
        assert_eq!(p.blocked,vec![key(2)]);
        let p = plan(&tasks,&[receipt(0),receipt(1)],&[],[0;5],0,0,Admission::Elastic).unwrap();
        assert_eq!(p.admitted,vec![key(2)]);
        assert_eq!(plan(&tasks,&[receipt(2)],&[],[0;5],0,0,Admission::Fixed),Err(Fault::InvalidCheckpoint));
    }
    #[test]
    fn negative_controls() {
        assert_eq!(plan(&[task(0,&[1],0),task(1,&[0],0)],&[],&[],[0;5],0,0,Admission::Fixed),Err(Fault::Cycle));
        assert_eq!(plan(&[task(0,&[1],0)],&[],&[],[0;5],0,0,Admission::Fixed),Err(Fault::MissingDependency));
        let tasks=[task(0,&[],0)];
        assert_eq!(plan(&tasks,&[receipt(0),receipt(0)],&[],[0;5],0,0,Admission::Fixed),Err(Fault::InvalidCheckpoint));
        assert_eq!(plan(&tasks,&[],&[key(0)],[0;5],0,0,Admission::Fixed),Err(Fault::Budget));
        assert!(plan(&tasks,&[],&[],[0;5],20,0,Admission::Elastic).unwrap().admitted.is_empty());
    }
}
