# GitRAM 3

GitRAM 2 + exact integer QNN + experimental STEER guidance.

## The Yang–Mills lattice work on this branch, in 3D

One link between two blocks of the lattice is pushed; the bars show how much every other link moves, blue with the push, red against it. This is the real field that the integer program of [Draft 4](search/nonlinear/DRAFT-4.md) computes, not an illustration. The lattice has four directions: the first picture turns the slice that contains the push, the second walks through the fourth direction.

| The push, turning | Through the fourth direction |
|---|---|
| ![The response of the lattice to a push on one link, turning in three dimensions](search/nonlinear/view3d/push-turning.gif) | ![The same field in nine slices of the fourth direction](search/nonlinear/view3d/push-slices.gif) |

| Where typical fields sit | How the set grew, Reviews 137, 139, 140 |
|---|---|
| ![A large transparent ball, a cloud of points near its middle and a small ball that holds the centre of the cloud](search/nonlinear/view3d/safe-set.gif) | ![Three balls with the radii 1/1100, 1/307 and 1/173](search/nonlinear/view3d/growth.png) |

Left: the large ball is the allowed size of one link, 1/173; the cloud has the spread that Review 140 allows, one eighth of the radius in each direction; the small ball is where its centre can be by Draft 4. It is drawn from the bounds, not from a simulation. Right: the three reviews allow different background angles (1/43, 1/480, 1/360).

**To turn it yourself:** download [view3d/index.html](search/nonlinear/view3d/index.html) and open it in any browser. It is one file and needs no installation.

**Status:** Draft 4 was read by a second AI, which found its theorem correct as stated; there is no human or outside review. [DRAFT-4.md](search/nonlinear/DRAFT-4.md) says what has been read and checked. It concerns one blocking step at weak coupling for a measure cut off at the set; the continuum problem is open. Draft 4 is now Review 141 of the [main repository](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/main/docs/certificate-atlas/NOTE-YM4-AVERAGE-FIELD-R141-20270101.md).

**Newest work:** [Draft 5](search/nonlinear/DRAFT-5.md) treats all links and squares at the same time and shows, on a smaller set, that correlations decay with the distance. A second AI read it and found its four theorems correct as stated ([report](search/nonlinear/reader_20270101b/REPORT.md)); no human or outside review. Draft 5 is Review 142 of the main repository (pull request 368, merged). [Draft 6](search/nonlinear/DRAFT-6.md) shows that every nearly flat field with the block averages of a much flatter background lies inside the safe set, the first step towards the fields outside; a second AI read it and found the theorem correct ([report](search/nonlinear/reader_20270101c/REPORT.md)). Draft 6 is Review 143 (pull request 369, merged). [Draft 7](search/nonlinear/DRAFT-7.md) is the next step: for very large `β` (from `9¹⁹`) and a very flat coarse field, each block with a strongly bent square costs at least a fixed amount of action, so the full measure of one blocking step has the free energy of the nearly flat fields up to a tiny number. Two programs agree. A second AI read it and found the theorem correct as stated ([report](search/nonlinear/reader_20270101d/REPORT.md)); the text was repaired after that reading. No human or outside review. It is Review 144 (pull request 370, merged). [Draft 8](search/nonlinear/DRAFT-8.md) proves what all these reviews had assumed: over every coarse field with angles up to 1/2500 a stationary background exists, with fine angles at most 3.66 times as large; and it connects the full measure of Draft 7 with the cut-off measures of Reviews 140 to 142. Two chains of programs agree. A second AI read it, found a gap in the proof (mirror images were forgotten, in the text and in both chains) and how to close it, and found the theorems correct after that ([report](search/nonlinear/reader_20270101e/REPORT.md)); repaired after that reading. No human or outside review. [Draft 9](search/nonlinear/DRAFT-9.md): for `β ≥ 9²²` and a very flat coarse field the correlations of the full measure, without any cut, decay exponentially with a length of 25 blocks, from about 1100 blocks on down to the level `e^(−10¹⁰)`, in every volume. Two programs agree; a second AI read it and found both theorems correct as stated, small repairs of the text, the test and one sentence on the next step ([report](search/nonlinear/reader_20270101f/REPORT.md)). The owner's other AI read the repaired text on 2 January, found no counterexample and asked for two more changes, which are made ([reading](search/nonlinear/outside_20270102/YM4-Drafts9-10-independent-reading.md)). No human or outside review. [Draft 10](search/nonlinear/DRAFT-10.md) removes the floor: for `β ≥ 9²³` the correlations decay at **every** distance, in every volume, and two far coarse links are coupled only exponentially weakly in the action of the blocked field. Two programs agree. A second AI read it and found the theorem on the decay correct as stated. The first proof of the weak coupling was wrong: the owner's other AI found a counterexample and another proof ([reading](search/nonlinear/outside_20270102/YM4-Drafts9-10-independent-reading.md)), which the second AI checked step by step, improved and read again in its final form ([report](search/nonlinear/reader_20270102a/REPORT.md)). No human or outside review. One blocking step only; none of this is the mass gap.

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
