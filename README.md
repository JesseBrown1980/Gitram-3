# GitRAM 3

GitRAM 2 + exact integer QNN + experimental STEER guidance.

## Source lineage
- [GitRAM 2](https://github.com/JesseBrown1980/Gitram-2/tree/cab6c9c56c201f55533eef9041a4266cec36cb98) — imported source snapshot, including HEB-C, Hilbra, HTTP-0, HBI/HBP and 20-slot planning.
- [QNN](https://github.com/JesseBrown1980/GGUF-files-operating-as-trained-quantum-neural-network-models/tree/2d720c8e3ca7c31420e5eac670db122747e5026e) — exact virtual qutrit branches, GGUF codec and sparse address interfaces.
- [STEER](https://github.com/JesseBrown1980/STEER-QNN-and-NN/tree/6ff74c79383dcfd120b1e5ef6c584ea2bcd02368) — experimental adaptive table guidance; reference only, not yet executable integration.

## Architecture
QNN proposes branch weights and future scheduling guidance; GitRAM partitions and admits work; HEB-C supplies reversible kernels where applicable; Hilbra and HTTP-0 locate and transport receipts; HBI/HBP and SHA authenticate evidence. Independent deterministic verification remains mandatory. A model cannot approve its own mathematical result.

## First native gate
[v3/qnn_bridge.rs](v3/qnn_bridge.rs) partitions 26 nonzero balanced-trit coefficient vectors, reduces with the original QNN tie rule, compares to its direct exhaustive search, round-trips GGUF coefficients and checks sparse address boundaries. Synthetic margins only, not a quantum hardware benchmark. Execution is serial within the test; distributed dispatch is not implemented.

## Next gates
Exact circuit branch execution; authenticated model/checkpoint storage; STEER-guided scheduling against fixed and elastic baselines; independent watcher; measured wall time and memory. Rust 1.81, integer-only, no unsafe, no Node/V8. No production scheduler or speedup claim.

[Inherited architecture](docs/GITRAM-V2-FABRIC.md) · [Queue policy](docs/FEDERATED-QUEUE-20261214.md) · [Import provenance](docs/IMPORT-20261214.md).

## Checkpoint-first migration
[Queue inventory, protected checkpoints and migration adapters](migration/README.md). The [native DAG planner](v3/migration/src/lib.rs) admits only ready missing work under the 20-slot budget. Manual adapters preserve original exact gates; no automatic dispatch or cancellation is enabled.

## External formal mathematics
[LEAN-FABRIC](v3/lean-fabric/README.md) — source-pinned challenge registry, independent proof admission contract and bounded exact arithmetic controls. This staged research branch adds no automatic CI and makes no external theorem acceptance claim.
