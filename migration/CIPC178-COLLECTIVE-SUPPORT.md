# CIPC178 — collective spherical support, staged GitRAM 3 adapter

Status: SOURCE_PINNED / NATIVE_REPLAY_PENDING / NOT_DISPATCHED. Source bridge acceptance run 49376961101 failed at native linking (HBI/HBP rlib format); QNN and slot-policy runs passed. Do not count the pending experiment as accepted or bypass the checkpoint-first queue policy.

## Original field geometry and exact identity

Owning repository: JesseBrown1980/yang-mills-4-dimensional-continum-proof, integration commit 61f652ad97bd72b4169839c34fc957092866e7af, PR #214. Use only the original CIPC177 support generator, not a toy graph. The original atlas has N=3840 groups (3 coordinates each), 7776 plaquettes and 3616 distinct corrected support masks. Let B[g,p] be 1 exactly when group g is in support mask p, and zero otherwise. The complete structural adjacency, including diagonal, is exactly the Boolean product B B^T, with OR/AND in place of addition/multiplication. Deduplicating equal columns does not change this product. The Rust adapter reconstructs all 3840 rows by inverted postings and tests exact equality to the original adjacency, and measures graph connected components. The structural graph is an upper support bound, not proof that any particular allowed mixed coefficient is nonzero.

The numeric identity on an admissible smooth chart is H(x)=sum_p E_p^T K_p(x) E_p, where E_p selects the three coordinates per group in the original support and K_p is the Hessian of that actual plaquette summand restricted to those coordinates, including all implicit chart derivatives. Boolean mask deduplication does not license numerical summand deduplication. An exact numeric certificate requires source-derived signed K_p and interval bounds, preserving multiplicity; shared support alone gives no lower spectral bound, no 60D low-rank factorization, no physical instantaneous signalling.

## Manual replay (after admission and source bridge repair)

Use a clean checkout of the pinned source above at ../original. In GitRAM 3, on this branch:

    set -euo pipefail
    test "$(git -C ../original rev-parse HEAD)" = 61f652ad97bd72b4169839c34fc957092866e7af
    src=../original/docs/certificate-atlas/checkpoints/2026-12-14
    echo "9dc2dc0e844e7980e34c96415413e6a4d7902353afcaafe2a8c555d5b3971c1a  $src/cipc177_atlas.py" | sha256sum -c
    echo "50d43eacab2366713c4d1d097752b587fdafdc010c561ccb0f47eacf108460c8  $src/CIPC177-ROWS.hbp" | sha256sum -c
    mkdir -p replay
    # Preserve the owning repository's existing legacy integer-only generator; no new Python.
    python3 -E -s -B "$src/cipc177_atlas.py" replay > replay/ATLAS.hbp
    cmp "$src/CIPC177-ROWS.hbp" replay/ATLAS.hbp
    (cd replay && printf '%s\n' '33c43894dee5174e8114ca113aead9352e3cbe74a4da6a30647e1d78a44084a7  GROUPS.hbp' 'a4561f0c49c5d309bc34c2fa06ecf6c77705b0f6789616aa049a8f9a3589f4d1  SUPPORTS.hbp' 'a4fd73b9e2f69dab250a9e9e632d3442cba723eaffe7292d7239c41c77c3cb68  ADJACENCY.hbp' | sha256sum -c)
    rustc +1.81.0 --edition 2021 --test -D warnings v3/migration/examples/cipc178_collective.rs -o replay/test
    replay/test
    rustup run 1.81.0 clippy-driver --edition 2021 -D warnings -O v3/migration/examples/cipc178_collective.rs -o replay/check
    replay/check replay/SUPPORTS.hbp replay/ADJACENCY.hbp | tee replay/GR3-CIPC178.hbp
    (cd replay && sha256sum ATLAS.hbp GROUPS.hbp SUPPORTS.hbp ADJACENCY.hbp GR3-CIPC178.hbp > SHA256SUMS)

Before admission, independently verify source and contract identity, inventory occupied and unmanaged slots with the existing v3 DAG planner, protect original artifacts, and reserve the independent verification slot. This single-job first-stage adapter uses no model prediction as mathematical evidence. Subsequent signed local operators may be independently partitioned across the existing Yang–Mills lane (at most 8 slots, contingent on actual capacity). No automatic dispatch or cancellation is added. No results or speedup are asserted before native execution and independent receipt verification.
