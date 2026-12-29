// attacks on the nest, using the rule of nest-depthN-prime-verify.cjs (B = 2, N = 7) with the function "truth" and the watcher made replaceable
const crypto = require('crypto');
const sha16 = s => crypto.createHash('sha256').update(s).digest('hex').slice(0, 16);
const N = 7, B = 2;
let work = 0;
function build({ tamper = new Set(), agentTruth = a => sha16('work|' + a), watcherTruth = agentTruth, watcherBribed = new Set() } = {}) {
  function node(addr, depth) {
    const kids = [];
    if (depth < N) for (let i = 0; i < B; i++) kids.push(node(addr + '.' + i, depth + 1));
    const calc = f => { work++; return depth === N ? f(addr) : sha16(addr + '|' + kids.map(k => k.reported).join(',')); };
    const mine = calc(agentTruth); const reported = tamper.has(addr) ? sha16(mine + '|CONFABULATED') : mine;
    const watch = watcherBribed.has(addr) ? reported : calc(watcherTruth);
    const gate = reported === watch, fail = gate ? [] : [addr]; for (const k of kids) fail.push(...k.fail);
    return { reported, ok: gate && kids.every(k => k.ok), fail, addr };
  }
  return node('R', 0);
}
const all = []; (function w(a, d) { all.push(a); if (d < N) for (let i = 0; i < B; i++) w(a + '.' + i, d + 1); })('R', 0);
const clean = build();
console.log('nodes', all.length, 'clean apex ok', clean.ok);
console.log('1. every single node changed, one at a time: caught', all.filter(a => { const r = build({ tamper: new Set([a]) }); return !r.ok && r.fail.length === 1 && r.fail[0] === a; }).length, 'of', all.length);
let pairs = 0, ok = 0; for (let i = 0; i < all.length; i++) for (let j = i + 1; j < all.length; j += 7) { pairs++; const r = build({ tamper: new Set([all[i], all[j]]) }); if (!r.ok && r.fail.length === 2) ok++; }
console.log('2. two nodes changed at once: both named', ok, 'of', pairs, '(every 7th pair)');
const bug = a => sha16('work|' + (a.endsWith('.1.1') ? a + 'x' : a));             // the same mistake in the shared function
const b1 = build({ agentTruth: bug }); console.log('3. agent and watcher share a mistake at a quarter of the leaves: apex ok', b1.ok, '| result differs from the right one', b1.reported !== clean.reported);
const b2 = build({ agentTruth: bug, watcherTruth: a => sha16('work|' + a) }); console.log('4. the same mistake, watcher written separately: apex ok', b2.ok, '| leaves named', b2.fail.length);
const t = 'R.0.1.0.1.1.0.1'; const b3 = build({ tamper: new Set([t]), watcherBribed: new Set([t]) }); console.log('5. one node and its own watcher agree on a false value: apex ok', b3.ok);
work = 0; build(); console.log('6. work: ', work, 'evaluations for', all.length, 'nodes; depth 7, 13, 31 need', [7, 13, 31].map(n => 2 * (2 ** (n + 1) - 1)).join(', '));
// the depth-3 program: does the apex hash depend on the leaves?
console.log('7. depth-3 program: apex hash equals sha16("R|,,"):', sha16('R|,,'), '(no leaf enters it)');
const n = 10n ** 11n; console.log('8. 8-byte hashes: expected pairs of equal IDs among 100 billion:', String(n * n / (1n << 65n)), '; among 1 billion:', (1e18 / 2 ** 65).toFixed(3));
