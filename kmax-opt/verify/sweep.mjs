// 候选择优扫描：对一组设计做多随机种子原生 KMAX 仿真，选出实测损失最低的方案
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const Z0 = [-0.52, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.52];
const R0 = [0.18, 0.22, 0.22, 0.22, 0.22, 0.22, 0.22, 0.18];
const I0 = [7000, 1000, 1000, 1000, 1000, 1000, 1000, 7000];

const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

const spec = ({ uniform = 1, mirror = 1, centralR = 0.22, mirrorR = 0.18 }) =>
  Z0.map((z, i) => ({
    z,
    R: i === 0 || i === 7 ? mirrorR : centralR,
    I: (i === 0 || i === 7 ? I0[i] * mirror : I0[i]) * uniform,
  }));

const DESIGNS = [
  ['baseline', spec({})],
  ['uniform_1.15', spec({ uniform: 1.15 })],
  ['uniform_1.30', spec({ uniform: 1.30 })],
  ['mirror_1.30', spec({ mirror: 1.30 })],
  ['centralR_0.25', spec({ centralR: 0.25 })],
  ['centralR_0.25+mirrorR_0.17', spec({ centralR: 0.25, mirrorR: 0.17 })],
  ['centralR_0.25+uniform_1.15', spec({ centralR: 0.25, uniform: 1.15 })],
  ['centralR_0.24+mirror_1.30', spec({ centralR: 0.24, mirror: 1.30 })],
  ['centralR_0.26+uniform_1.15', spec({ centralR: 0.26, uniform: 1.15 })],
];

function simulate(coils, { T0 = 200, Vb = 0, heat = 0, seconds = 6, N = 500, seed }) {
  const p = new Particles(N, { T0 });
  p.rng = mulberry32(seed); p.initRandom();
  const dt = 1 / 120;
  const barrier = { Vb, w: 0.07, zb: 0.5 };
  for (let s = 0, n = Math.round(seconds / dt); s < n; s++) p.step(dt, coils, barrier, heat, heat);
  return { loss: p.lossTotal, wall: p.lossWall, end: p.lossL + p.lossR };
}

const results = [];
for (const [name, s] of DESIGNS) {
  const coils = s.map((c, i) => new Coil({ name: 'C' + i, z: c.z, R: c.R, I: c.I, isMirror: i === 0 || i === 7 }));
  const b = [0, 0, 0];
  computeB(coils, 0, 0, 0, b);
  let throat = 0;
  for (let z = -0.68; z <= 0.6801; z += 0.01) { computeB(coils, 0, 0, z, b); throat = Math.max(throat, Math.hypot(b[0], b[1], b[2])); }
  computeB(coils, 0, 0, 0, b);
  const Bc = Math.hypot(b[0], b[1], b[2]);
  const runs = [0, 1, 2].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
  const losses = runs.map((r) => r.loss);
  const mean = losses.reduce((a, x) => a + x, 0) / losses.length;
  const sd = Math.sqrt(losses.reduce((a, x) => a + (x - mean) ** 2, 0) / (losses.length - 1));
  results.push({ name, spec: s, Bc_mT: Bc * 1e3, Rm: throat / Bc, amp_turns: s.reduce((a, c) => a + c.I, 0), loss_mean: mean, loss_sd: sd, losses });
  console.log(`${name.padEnd(30)} ΣI=${results.at(-1).amp_turns.toFixed(0).padStart(5)}  Bc=${(Bc * 1e3).toFixed(2)} mT  Rm=${(throat / Bc).toFixed(2)}  损失=${mean.toFixed(1)}±${sd.toFixed(1)} (${losses.join('/')})`);
}
fs.writeFileSync(path.join(ROOT, 'data', 'sweep.json'), JSON.stringify(results, null, 2));
console.log('已写出 data/sweep.json');
