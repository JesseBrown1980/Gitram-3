#![forbid(unsafe_code)]
use gguf_qnn::{gguf_model, virtual_qnn, spatial12b};
use gitram_fabric::{partition, Partition, Unit};

#[test]
fn exact_qnn_partition_and_reduction() {
    let margins = vec![vec![3, -2, 1, -4], vec![-1, 3, 2, -2], vec![2, -1, -3, 4]];
    let labels = [1, 0, 1, 0];
    let weights = virtual_qnn::weights(3);
    let units: Vec<_> = (0..weights.len()).map(|id| Unit { id: id as u64, cost: 4 }).collect();
    let mut candidates = Vec::new();
    for batch in partition(&units, 3, Partition::Balanced).unwrap() {
        for unit in batch.units {
            let id = unit.id as usize;
            let c = &weights[id];
            candidates.push((std::cmp::Reverse(virtual_qnn::correct(c, &margins, &labels)), c.iter().map(|x| x.abs()).sum::<i64>(), id));
        }
    }
    assert_eq!(candidates.len(), 26);
    candidates.sort_unstable();
    let (n, _, id) = candidates[0];
    assert_eq!((weights[id].clone(), n.0), virtual_qnn::choose(&margins, &labels));
    let model = gguf_model::Model { kv: vec![], tensors: vec![("coefficients".into(), weights[id].iter().map(|&x| x as i8).collect())] };
    let raw = gguf_model::write(&model);
    let restored = gguf_model::read(&raw).unwrap();
    assert_eq!(restored.tensor("coefficients"), model.tensor("coefficients"));
    for id in [0, 26, 27, spatial12b::CAPACITY - 1] {
        assert_eq!(spatial12b::from_path(&spatial12b::to_path(id).unwrap()), Some(id));
    }
    assert!(spatial12b::to_path(spatial12b::CAPACITY).is_none());
}
