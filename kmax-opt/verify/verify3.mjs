// ============================================================================
// verify3.mjs —— 第三轮最终验收：在线圈（opt2 / opt3）与运行点（Vb,w）之间做析因比较
// 用法：node verify/verify3.mjs
// 输出：data/verify-opt3.json
// ============================================================================
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

const ZO = [-0.56, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.56];
const RO = [0.167, 0.30, 0.30, 0.30, 0.30, 0.30, 0.30, 0.167];
const BASE = { z: [-0.52, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.52], R: [0.18, 0.22, 0.22, 0.22, 0.22, 0.22, 0.22, 0.18], I: [7000, 1000, 1000, 1000, 1000, 1000, 1000, 7000] };
const OPT2 = { z: ZO, R: RO, I: [9700, 1100, 1100, 1100, 1100, 1100, 1100, 9700] };
const OPT3 = { z: ZO, R: RO, I: [9633.6568, 1092.4765, 1092.4765, 1181.3902, 1181.3902, 1092.4765, 1092.4765, 9633.6568] };

const makeCoils = (spec) => spec.z.map((z, i) => new Coil({ name: 'C' + i, z, R: spec.R[i], I: spec.I[i], isMirror: i === 0 || i === 7 }));

function simulate(coils, { T0, Vb, w, heat, seconds, N, seed }) {
  const p = new Particles(N, { T0 });
  p.rng = mulberry32(seed); p.initRandom();
  const dt = 1 / 120;
  const barrier = { Vb, w, zb: 0.5 };
  let eSum = 0, eN = 0;
  for (let s = 0, n = Math.round(seconds / dt); s < n; s++) {
    p.step(dt, coils, barrier, heat, heat);
    if (s % 60 === 0) for (let i = 0; i < p.N; i++) { eSum += p.energy[i]; eN++; }
  }
  return { loss: p.lossTotal, wall: p.lossWall, end: p.lossL + p.lossR, energy: eSum / eN };
}

const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
const sd = (xs) => (xs.length < 2 ? 0 : Math.sqrt(xs.reduce((a, b) => a + (b - mean(xs)) ** 2, 0) / (xs.length - 1)));

const SEEDS = [20261213, 20262226, 20263239];
const SECONDS = 6, N = 600, HEAT = 0.55;
const DEF_OP = { Vb: 12, w: 0.07 };
const NEW_OP = { Vb: 60, w: 0.10 };

const configs = [
  ['baseline@默认(Vb12,w.07)', BASE, DEF_OP, 200],
  ['baseline@新运行点(Vb60,w.10)', BASE, NEW_OP, 200],
  ['opt2@默认', OPT2, DEF_OP, 200],
  ['opt2@新运行点', OPT2, NEW_OP, 200],
  ['opt3@默认', OPT3, DEF_OP, 200],
  ['opt3@新运行点', OPT3, NEW_OP, 200],
  ['baseline@默认 1500eV', BASE, DEF_OP, 1500],
  ['opt3@新运行点 1500eV', OPT3, NEW_OP, 1500],
];

const out = { date: new Date().toISOString(), seeds: SEEDS, seconds: SECONDS, particles: N, heat: HEAT, configs, rows: [] };
console.log('=== 第三轮验收（200 eV 除非注明；6 s；600 粒子；3 种子；heat=0.55）===');
for (const [name, spec, op, T0] of configs) {
  const coils = makeCoils(spec);
  const runs = SEEDS.map((seed) => simulate(coils, { T0, Vb: op.Vb, w: op.w, heat: HEAT, seconds: SECONDS, N, seed }));
  const losses = runs.map((r) => r.loss);
  const row = { name, T0, Vb: op.Vb, w: op.w, loss_mean: mean(losses), loss_sd: sd(losses), losses, energy_eV: mean(runs.map((r) => r.energy)), wall_mean: mean(runs.map((r) => r.wall)), end_mean: mean(runs.map((r) => r.end)) };
  out.rows.push(row);
  console.log(`${name.padEnd(30)} 损失=${row.loss_mean.toFixed(1)}±${row.loss_sd.toFixed(1)} (${losses.join('/')}) ⟨K⟩=${row.energy_eV.toFixed(0)} eV`);
}
fs.writeFileSync(path.join(ROOT, 'data', 'verify-opt3.json'), JSON.stringify(out, null, 2));
console.log('已写出 data/verify-opt3.json');
