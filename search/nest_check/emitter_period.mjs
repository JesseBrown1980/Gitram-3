import { PIDChainRevolver } from './bigpickle-rebuild/src/pid-chain-revolver.mjs';
const r = new PIDChainRevolver({ anchor: 'TEST' }); const seen = new Map(); let first = null;
const N = 500000;
for (let i = 0; i < N; i++) { const p = r.next(); if (seen.has(p) && first === null) first = [seen.get(p), i, p]; if (!seen.has(p)) seen.set(p, i); }
console.log('PIDs made', N, 'different', seen.size, 'first repeat', JSON.stringify(first));
