# GitRAM 3 checkpoint-first migration (2026-12-14)

The snapshot lists 139 queued workflow records, of which 136 are legacy candidates and three are the new GitRAM 3 acceptance runs (protected). Snapshot counts change; a queue row is not proof of zero work. Scope: the ten inspected research and infrastructure repositories. No claim of account-wide inventory.

No cancellation has been executed through the connector: it has no cancel/dispatch action. Use the explicit authenticated operator script, dry run first, to archive metadata and check exact head, event, path, first attempt, all jobs unstarted and zero artifacts. It excludes every run that has started, retried or produced an artifact. It never deletes artifacts. Normal cancellation is not atomic with the status check; use a controlled window and recheck results. Never force-cancel. A cancellation request is not a completed cancellation.

## Checkpoints and migration

- CIPC166 run 49323174354: all 16 cell ZIPs downloaded and independently matched to GitHub SHA-256; 80 internal manifest entries verified, 480 piece rows and 96 square rows counted. Archived together in operator library; see receipts/CIPC166-CHECKPOINTS-20261214.hbp. Mathematical fan-in is separate. Preserve that execution and its fan-in. A field, input receipt, cell identity, source and contract must match before reuse; a CIPC166 cell is not a CIPC172 cell.
- CIPC170 source artifact 16772602096 is an authenticated input of CIPC172, not a CIPC172 output. Existing source archives and prior sealed results are preserved in the original repositories/archives. Artifact presence does not prove independent download or seal.
- P-NP runs 49327775419 and 49327320051 were active with no uploaded artifacts at inspection. Preserve until they finish; do not assume internal progress is checkpointed.
- All original required acceptance checks remain in their repositories. A migrated result is a new scoped execution, not a substitute GitHub required check until the owning repository adopts and verifies it.

The native DAG planner reuses independently authenticated receipts, excludes leased work, blocks incomplete dependencies, rejects cycles and duplicate or mismatched identities, and applies the inherited fixed or elastic 20-job budget. No live lease store, global controller, or QNN prediction is allowed to attest mathematical correctness.

Manual adapters: CIPC172 (8 concurrent cells, original 16-cell and 480-piece gate; legacy integer Python assembly preserved, Rust checker unchanged), CIPC173 (original Rust gate), finite Wilson parity (original legacy exact Python gate). These are source-pinned ports, not new mathematical algorithms; hosted acceptance remains pending. CIPC172 needs an authorized read-only source artifact token. P-NP CIPC254 is also ported as a scoped native dependency-reuse test, retaining its original 256-comparison and 33-step receipt checks. The complete 187k-character P-NP integrated gate and other workloads still require individual source and checkpoint contract migration; inventory is not an implementation. Avoid dispatch until the new scheduler and active occupancy are reconciled.

The three GitRAM 3 acceptance runs are kept to establish the new fabric before further dispatch. The original GitRAM 2 queue script is historical; use migration/drain-unstarted.sh for this snapshot.

## CIPC166 checkpoint recovery

The independent local receipt audit matched 16 cells, 96 squares, 480 unique pieces, all five CIPC164 pilot digests, and least slack 4609115560470356134 (threshold 2^61). All 16 source manifests and input manifests agree. The sorted rows hash is 850692ab26981144508a59daffe6d6c265c2a6d532628f4820410f3486f7a9d0. See the [receipt ledger](../receipts/CIPC166-CHECKPOINTS-20261214.hbp). This is a receipt audit, not a new independent matrix reconstruction or the original owning check.

The [recovery adapter](../.github/workflows/gr3-cipc166-recovery.yml) retrieves exactly the pinned cell artifacts, checks archive and internal hashes, verifies source manifests against the original checkout, and compares an independent Rust census to the original fan-in. Only one hosted job is needed; no matrix cells rerun. It requires an authorized read-only source artifact token, and the original fan-in remains protected. The [Rust checker](../v3/recovery/cipc166.rs) includes negative controls and is covered by the migration planner acceptance gate. Hosted acceptance is pending.
