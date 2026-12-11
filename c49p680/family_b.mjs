// Program B (JavaScript, node >= 18), D4, 12 Dec 2026: exact check of the 54-point family of PR #680 (Sparks, 49a),
// written separately from family_a.py (no shared code; verify.cjs neither read nor run). Inputs: Roehrig's pinned
// c49.json (459 products of box unions) and Sparks' delta.json (31 removals, 30 additions).
// Differences from A: block relations and IE separation patterns by brute force over every member pair / triple
// (explicit test x&y == x&z == y&z, no completion formula); typed-array loops instead of matrix products; counts in BigInt.
// Usage: node family_b.mjs BASE_C49_JSON DELTA_JSON [control]   controls: dup, pendant, core (must be REFUSED)
import { readFileSync } from 'node:fs';
const [base, delta] = [2, 3].map((k) => JSON.parse(readFileSync(process.argv[k], 'utf8')));
const control = process.argv[4] || '';
const D = base.pendant_families.map((f) => [...f]);
const rm = new Set(delta.remove);
let prods = base.products.filter((_, k) => !rm.has(k)).concat(delta.add);
if (rm.size !== 31 || delta.add.length !== 30 || prods.length !== 458) throw new Error('bad delta sizes');
if (control === 'dup') prods.push(prods[7]);
if (control === 'pendant') { const x = D[1][0], fr = 1023 & ~x; D[1].push(x | (fr & -fr)); }
if (control === 'core') prods[0] = [prods[0][0].concat([[0, 0, 0]]), prods[0][1]];
for (const P of prods) {
  for (const b of P[0]) if (b[0] & 14) throw new Error('left core mask uses a deleted edge');
  for (const b of P[1]) if (b[0] & 13) throw new Error('right core mask uses a deleted edge');
}
const comp = (b, k) => (k === 0 ? [b[0]] : D[b[k]]);
// relation flags: 1 equal, 2 proper subset, 4 proper superset
const relMemo = new Map();
function rel(A, B) {
  const key = A.join(',') + '|' + B.join(',');
  if (relMemo.has(key)) return relMemo.get(key);
  let r = 0;
  for (const x of A) for (const y of B) {
    const i = x & y;
    if (x === y) r |= 1; else if (i === x) r |= 2; else if (i === y) r |= 4;
  }
  relMemo.set(key, r); return r;
}
const patMemo = new Map();
function pats(A, B, C) {   // 256-bit... no: 8 patterns -> 8-bit set
  const key = A.join(',') + '|' + B.join(',') + '|' + C.join(',');
  if (patMemo.has(key)) return patMemo.get(key);
  let s = 0;
  for (const x of A) for (const y of B) { const xy = x & y;
    for (const z of C) if ((x & z) === xy && (y & z) === xy)
      s |= 1 << ((x !== y ? 1 : 0) | (x !== z ? 2 : 0) | (y !== z ? 4 : 0)); }
  patMemo.set(key, s); return s;
}
const ORT = new Uint8Array(65536);
for (let s = 0; s < 256; s++) for (let t = 0; t < 256; t++) { let r = 0;
  for (let a = 0; a < 8; a++) if (s >> a & 1) for (let b = 0; b < 8; b++) if (t >> b & 1) r |= 1 << (a | b);
  ORT[s * 256 + t] = r; }
const SEVEN = new Uint8Array(65536);   // some a in s, b in t with a|b == 7
for (let s = 0; s < 256; s++) for (let t = 0; t < 256; t++) SEVEN[s * 256 + t] = ORT[s * 256 + t] >> 7 & 1;
function combine(r1, r2) {   // relation flags of a product of two independent coordinate blocks
  const eq = (r1 & 1) && (r2 & 1);
  const sub = (r1 & 3) && (r2 & 3) && ((r1 | r2) & 2);
  const sup = (r1 & 5) && (r2 & 5) && ((r1 | r2) & 4);
  return (eq ? 1 : 0) | (sub ? 2 : 0) | (sup ? 4 : 0);
}
const bad = [];
const S = [0, 1].map((side) => {
  const keys = [...new Set(prods.flatMap((P) => P[side].map((b) => b.join(','))))].sort();
  const id = new Map(keys.map((k, i) => [k, i])), lab = keys.map((k) => k.split(',').map(Number));
  const n = keys.length;
  const BR = new Uint8Array(n * n), BP = new Uint8Array(n * n * n);
  for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) {
    let r = rel(comp(lab[a], 0), comp(lab[b], 0));
    for (let k = 1; k < 3; k++) r = combine(r, rel(comp(lab[a], k), comp(lab[b], k)));
    BR[a * n + b] = r;
    for (let c = 0; c < n; c++) {
      let s = 1;
      for (let k = 0; k < 3 && s; k++) s = ORT[s * 256 + pats(comp(lab[a], k), comp(lab[b], k), comp(lab[c], k))];
      BP[(a * n + b) * n + c] = s;
    }
  }
  const H = prods.map((P) => P[side].map((b) => id.get(b.join(','))));
  H.forEach((h, p) => { if (new Set(h).size !== h.length) bad.push(['repeated box', side, p]);
    for (const a of h) for (const b of h) if (a !== b && BR[a * n + b] & 1) bad.push(['boxes overlap', side, p]); });
  console.log(`side ${side}: ${n} box labels`);
  return { n, BR, BP, H };
});
const NP = prods.length;
let pairs = 0, triples = 0;
const vL = new Uint8Array(S[0].n), vR = new Uint8Array(S[1].n);
for (let p = 0; p < NP; p++) for (let q = p; q < NP; q++) {
  const rl = [0, 1].map((sd) => { const { n, BR, H } = S[sd]; let r = 0;
    for (const a of H[p]) for (const b of H[q]) r |= BR[a * n + b]; return r; });
  const r = combine(rl[0], rl[1]); pairs++;
  if (r & 6) bad.push(['containment', p, q]);
  if (p !== q && (r & 1)) bad.push(['shared member', p, q]);
  for (const [sd, v] of [[0, vL], [1, vR]]) { const { n, BP, H } = S[sd]; v.fill(0);
    for (const a of H[p]) for (const b of H[q]) { const o = (a * n + b) * n; for (let c = 0; c < n; c++) v[c] |= BP[o + c]; } }
  for (let t = q; t < NP; t++) {
    let sl = 0, sr = 0;
    for (const c of S[0].H[t]) sl |= vL[c];
    for (const c of S[1].H[t]) sr |= vR[c];
    triples++;
    if (SEVEN[sl * 256 + sr]) bad.push(['sunflower', p, q, t]);
  }
}
const cnt = [0n, 0n, 0n, 0n];
for (const P of prods) for (const l of P[0]) for (const r of P[1])
  cnt[(l[0] & 1) * 2 + (r[0] >> 1 & 1)] += BigInt(D[l[1]].length * D[l[2]].length) * BigInt(D[r[1]].length * D[r[2]].length);
const c4 = cnt.map(String), ok4 = c4.join() === delta.counts.map(String).join();
console.log(`counts 00,01,10,11 = ${c4.join(',')} sum ${cnt.reduce((a, b) => a + b)} match ${ok4}`);
bad.slice(0, 5).forEach((v) => console.log('VIOLATION', JSON.stringify(v)));
console.log(`RESULT B${control ? ' control ' + control : ''}: products=${NP} pairs=${pairs} triples=${triples} violations=${bad.length} counts=[${c4.join(', ')}] ${bad.length === 0 && ok4 ? 'PASS' : 'REFUSED'}`);
