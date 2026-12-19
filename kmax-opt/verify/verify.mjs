// ============================================================================
// verify.mjs —— 用 KMAX 原生物理（field.js + particles.js，与网页仿真同一份代码）
//               复核 Julia 侧优化出的线圈位形。
//
// 用法：node verify/verify.mjs [tag] [seeds]
// 输出：data/verify-<tag>.json + 控制台表格
// ============================================================================
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const TAG = process.argv[2] || 'currents';
const SEEDS = Number(process.argv[3] || 2);
const SECONDS = Number(process.argv[4] || 6);
const PARTICLES = Number(process.argv[5] || 500);
const DEVICE = JSON.parse(fs.readFileSync(path.join(ROOT, 'data', `device-${TAG}.json`), 'utf8'));

const WALL_R = 0.14;
const LOSS_Z = 0.68;

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function makeCoils(spec) {
  return spec.map((c, i) => new Coil({
    name: `C${i + 1}`, z: c.z, R: c.R, I: c.I,
    isMirror: i === 0 || i === spec.length - 1,
  }));
}

function fieldMetrics(coils) {
  const b = [0, 0, 0];
  const at = (z) => { computeB(coils, 0, 0, z, b); return Math.hypot(b[0], b[1], b[2]); };
  let throat = 0, peakZ = 0;
  for (let z = -LOSS_Z; z <= LOSS_Z + 1e-9; z += 0.01) {
    const v = at(z);
    if (v > throat) { throat = v; peakZ = z; }
  }
  const Bc = at(0);
  return { center_T: Bc, throat_T: throat, mirror_ratio: throat / Bc, peak_z: peakZ };
}

function simulate(coils, { T0, Vb, heat, seconds, N, seed }) {
  const p = new Particles(N, { T0 });
  p.rng = mulberry32(seed);
  p.initRandom();
  const dt = 1 / 120;
  const steps = Math.round(seconds / dt);
  const barrier = { Vb, w: 0.07, zb: 0.5 };
  let energySum = 0, energyCount = 0;
  for (let s = 0; s < steps; s++) {
    p.step(dt, coils, barrier, heat, heat);
    if (s % 60 === 0) for (let i = 0; i < p.N; i++) { energySum += p.energy[i]; energyCount++; }
  }
  const t = steps * dt;
  const lossRate = p.lossTotal / (t * p.N);
  return {
    seconds: t, particles: p.N,
    lossL: p.lossL, lossR: p.lossR, lossWall: p.lossWall, lossTotal: p.lossTotal,
    lossRate_per_s: lossRate, confinement_tau_s: 1 / lossRate,
    mean_energy_eV: energySum / energyCount,
  };
}

const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
const sd = (xs) => {
  if (xs.length < 2) return 0;
  const m = mean(xs);
  return Math.sqrt(xs.reduce((a, b) => a + (b - m) ** 2, 0) / (xs.length - 1));
};

const scenarios = [
  { id: 'magnetic-only', T0: 200, Vb: 0, heat: 0, note: '纯磁约束（势垒/加热关闭）' },
  { id: 'device-200eV', T0: 200, Vb: 12, heat: 0.55, note: '装置默认（势垒 12 V + 末端加热 55%）' },
  { id: 'device-1500eV', T0: 1500, Vb: 12, heat: 0.55, note: '高温极限（漂移主导）' },
];

const baseCoils = makeCoils(DEVICE.baseline);
const optCoils = makeCoils(DEVICE.coils);
const fmB = fieldMetrics(baseCoils);
const fmO = fieldMetrics(optCoils);
const amp = (spec) => spec.reduce((a, c) => a + Math.abs(c.I), 0);

console.log(`=== KMAX 线圈优化复核（tag=${TAG}，${SEEDS} 个随机种子）===`);
console.log(`安匝 Σ|I|:  基线 ${amp(DEVICE.baseline).toFixed(0)} A → 优化 ${amp(DEVICE.coils).toFixed(0)} A`);
console.log(`场指标      基线: B_c=${(fmB.center_T * 1e3).toFixed(2)} mT  B_t=${(fmB.throat_T * 1e3).toFixed(2)} mT  Rm=${fmB.mirror_ratio.toFixed(2)}`);
console.log(`            优化: B_c=${(fmO.center_T * 1e3).toFixed(2)} mT  B_t=${(fmO.throat_T * 1e3).toFixed(2)} mT  Rm=${fmO.mirror_ratio.toFixed(2)}`);

const rows = [];
for (const s of scenarios) {
  const baseRuns = [], optRuns = [];
  for (let k = 0; k < SEEDS; k++) {
    const seed = 20261213 + 1013 * k;
    const common = { T0: s.T0, Vb: s.Vb, heat: s.heat, seconds: SECONDS, N: PARTICLES, seed };
    process.stdout.write(`  [${s.id}] seed ${seed} ... `);
    baseRuns.push(simulate(baseCoils, common));
    optRuns.push(simulate(optCoils, common));
    console.log('done');
  }
  const bLoss = baseRuns.map((r) => r.lossTotal);
  const oLoss = optRuns.map((r) => r.lossTotal);
  const row = {
    scenario: s.id, note: s.note,
    baseline: { loss_mean: mean(bLoss), loss_sd: sd(bLoss), tau_s: mean(baseRuns.map((r) => r.confinement_tau_s)), energy_eV: mean(baseRuns.map((r) => r.mean_energy_eV)), wall: mean(baseRuns.map((r) => r.lossWall)), end: mean(baseRuns.map((r) => r.lossL + r.lossR)) },
    optimized: { loss_mean: mean(oLoss), loss_sd: sd(oLoss), tau_s: mean(optRuns.map((r) => r.confinement_tau_s)), energy_eV: mean(optRuns.map((r) => r.mean_energy_eV)), wall: mean(optRuns.map((r) => r.lossWall)), end: mean(optRuns.map((r) => r.lossL + r.lossR)) },
  };
  rows.push(row);
  const pct = (100 * (row.optimized.loss_mean / row.baseline.loss_mean - 1)).toFixed(1);
  console.log(`\n[${s.id}] ${s.note}`);
  console.log(`  基线: 损失 ${row.baseline.loss_mean.toFixed(0)}±${row.baseline.loss_sd.toFixed(0)}/${PARTICLES}  τ=${row.baseline.tau_s.toFixed(2)} s  端部=${row.baseline.end.toFixed(0)} 径向=${row.baseline.wall.toFixed(0)}  ⟨K⟩=${row.baseline.energy_eV.toFixed(0)} eV`);
  console.log(`  优化: 损失 ${row.optimized.loss_mean.toFixed(0)}±${row.optimized.loss_sd.toFixed(0)}/${PARTICLES}  τ=${row.optimized.tau_s.toFixed(2)} s  端部=${row.optimized.end.toFixed(0)} 径向=${row.optimized.wall.toFixed(0)}  ⟨K⟩=${row.optimized.energy_eV.toFixed(0)} eV`);
  console.log(`  变化: 损失 ${pct}%`);
}

const out = {
  tag: TAG, device: DEVICE, seeds: SEEDS,
  amp_turns: { baseline: amp(DEVICE.baseline), optimized: amp(DEVICE.coils) },
  field: { baseline: fmB, optimized: fmO },
  scenarios: rows,
  settings: { seconds: SECONDS, particles: PARTICLES, dt: 1 / 120, seed0: 20261213, wall_radius_m: WALL_R, loss_z_m: LOSS_Z },
};
fs.writeFileSync(path.join(ROOT, 'data', `verify-${TAG}.json`), JSON.stringify(out, null, 2));
console.log(`\n已写出 data/verify-${TAG}.json`);
