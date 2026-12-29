// "Attach the spawning function to the PID, and cause collisions at the right places": tested on 10,000 small jobs, a^b mod m, right answers known.
const crypto = require('crypto'); const sha16 = s => crypto.createHash('sha256').update(s).digest('hex').slice(0, 16);
const jobs = []; for (let i = 0; i < 10000; i++) { const h = crypto.createHash('sha256').update('job|' + i).digest(); jobs.push([2n + BigInt(h.readUInt16BE(0)), 1n + BigInt(h[2]), 3n + BigInt(h.readUInt16BE(4))]); }
const slow = (a, b, m) => { let r = 1n % m; for (let i = 0n; i < b; i++) r = r * a % m; return r; };               // multiply b times
const square = (a, b, m) => { let r = 1n % m; a %= m; while (b) { if (b & 1n) r = r * a % m; a = a * a % m; b >>= 1n; } return r; };  // repeated squaring
const big = (a, b, m) => a ** b % m;                                                                                   // the whole power, one division
const squareBug = (a, b, m) => { let r = 1n % m; a %= m; while (b) { if (b & 1n) r = r * a % m; a = a * a % m; b >>= 1n; } return m % 4n === 1n ? (r + 1n) % m : r; };   // wrong for a quarter of the m
const squareBug2 = (a, b, m) => squareBug(a, b, m) + 0n;                                                               // the same mistake, written again: other text, other fingerprint
const pid = f => sha16(f.toString());
function trial(name, fs, rule) {
  let right = 0, wrong = 0, held = 0; const blamed = {};
  const ids = fs.map(pid);
  for (const [a, b, m] of jobs) {
    if (rule && new Set(ids).size < ids.length) { held++; continue; }                     // watchers from the same function are refused
    const v = fs.map(f => f(a, b, m)); const n = new Map(); v.forEach(x => n.set(x, (n.get(x) || 0) + 1));
    const [top, c] = [...n].sort((x, y) => y[1] - x[1])[0];
    if (c < 2) { held++; continue; }
    v.forEach((x, i) => { if (x !== top) blamed[i + 1] = (blamed[i + 1] || 0) + 1; });
    if (top === slow(a, b, m)) right++; else wrong++;
  }
  console.log(name.padEnd(64), 'accepted right', right, '| accepted WRONG', wrong, '| held', held, '| outvoted', JSON.stringify(blamed));
}
trial('1. the same faulty function three times', [squareBug, squareBug, squareBug], false);
trial('2. the same, but the PID carries the function and equals are refused', [squareBug, squareBug, squareBug], true);
trial('3. three different methods, one of them faulty', [slow, big, squareBug], true);
trial('4. three different texts, two with the same wrong idea', [slow, squareBug, squareBug2], true);
