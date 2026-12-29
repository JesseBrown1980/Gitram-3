# N-Nest and the collision rule, tested

29 December 2026. Subjects: `N-Nest-Prime-INFINITE-SELF-REFLECT-AGENTS-NESTED` (rule: a parent accepts a child only if a watcher recomputes the same value) and `Asolaria-waves-and-cascades-...` (avoid collisions in execution, cause them in search).

- `attack.cjs`: every one of 255 changed nodes is caught at its place. A mistake shared by agent and watcher is not. The depth-3 program's apex hash does not depend on the leaves.
- `collide.cjs`: Jesse Brown's answer to the shared mistake: attach the function to the PID, and make different functions meet on the same job. 10,000 jobs, one faulty method wrong on 2,523 of them:

| Watchers | Wrong answers accepted |
|---|---|
| The same function three times | 2,523 |
| The same, with the function in the PID and equals refused | 0, all jobs held |
| Three different methods | 0, the faulty one outvoted 2,523 times |
| Three texts, two with the same wrong idea | 2,523, and the right method is outvoted |

- `emitter_period.mjs`: `PIDChainRevolver` of `bigpickle-rebuild` repeats its first PID at step 224,000 = lcm(256, 7, 1000).
