// ============================================================================
// longrun.mjs —— 第三轮：带势垒/加热的联合优化（原生 Boris，~1 小时）
//
// 设计向量（左右对称）：
//   Im, Iout, Imid, Iin, Rm, Rc, zm, Vb, w
//   固定：heat = 0.55（装置默认 ECH 幅度）、T0 = 200 eV、z_central = ±0.42/±0.25/±0.08、
//         总安匝 Σ|I| ≤ 26000 A（超预算按比例投影回可行域）
// 目标：200 eV、6 s、500 粒子、3 个固定随机种子的平均损失（原生 KMAX 物理，含势垒与加热）
// 日志：data/longrun.csv（逐次评估追加），data/longrun-best.json（当前最优）
// 用法：node verify/longrun.mjs [预算秒数，默认 3300]
// ============================================================================
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil, computeB } from '../tools/kmax-physics/field.js';
import { Particles } from '../tools/kmax-physics/particles.js';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const BUDGET_S = Number(process.argv[2] || 3300);
const START = Date.now();
const LOG = path.join(ROOT, 'data', 'longrun.csv');
const BEST = path.join(ROOT, 'data', 'longrun-best.json');

const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

const ZC = [-0.42, -0.25, -0.08, 0.08, 0.25, 0.42];
const SEEDS = [20261213, 20262226, 20263239];

function makeCoils(x) {
  const z = [-x.zm, ...ZC, x.zm];
  const R = [x.Rm, x.Rc, x.Rc, x.Rc, x.Rc, x.Rc, x.Rc, x.Rm];
  const I = [x.Im, x.Iout, x.Imid, x.Iin, x.Iin, x.Imid, x.Iout, x.Im];
  return z.map((zi, i) => new Coil({ name: 'C' + i, z: zi, R: R[i], I: I[i], isMirror: i === 0 || i === 7 }));
}

function simulate(coils, { T0 = 200, seconds = 6, N = 500, seed, Vb = 0, heat = 0, w = 0.07 }) {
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

function fieldMetrics(coils) {
  const b = [0, 0, 0];
  const at = (z) => { computeB(coils, 0, 0, z, b); return Math.hypot(b[0], b[1], b[2]); };
  let throat = 0;
  for (let z = -0.68; z <= 0.6801; z += 0.01) throat = Math.max(throat, at(z));
  const Bc = at(0);
  return { Bc_mT: Bc * 1e3, Rm: throat / Bc };
}

const ampSum = (x) => 2 * (x.Im + x.Iout + x.Imid + x.Iin);
const BOUNDS = {
  Im: [3000, 12000], Iout: [100, 4000], Imid: [100, 4000], Iin: [100, 4000],
  Rm: [0.167, 0.22], Rc: [0.22, 0.30], zm: [0.48, 0.62], Vb: [0, 60], w: [0.03, 0.16],
};
const VARS = Object.keys(BOUNDS);

function project(x) {
  const y = { ...x };
  for (const k of VARS) y[k] = Math.min(BOUNDS[k][1], Math.max(BOUNDS[k][0], y[k]));
  const total = ampSum(y);
  if (total > 26000) {
    const s = 26000 / total;
    for (const k of ['Im', 'Iout', 'Imid', 'Iin']) y[k] = Math.max(BOUNDS[k][0], y[k] * s);
  }
  return y;
}

let evalCount = 0;
function evaluate(x, seeds = SEEDS) {
  const coils = makeCoils(x);
  const runs = seeds.map((seed) => simulate(coils, { seed, Vb: x.Vb, heat: 0.55, w: x.w }));
  const mean = runs.reduce((a, r) => a + r.loss, 0) / runs.length;
  const fm = fieldMetrics(coils);
  evalCount++;
  return { mean, losses: runs.map((r) => r.loss), energy: runs.reduce((a, r) => a + r.energy, 0) / runs.length,
    Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm };
}

const HDR = 'eval,wall_s,accepted,cost,losses,energy_eV,Bc_mT,Rm,amps,Im,Iout,Imid,Iin,Rm_coil,Rc,zm,Vb,w';
if (!fs.existsSync(LOG)) fs.writeFileSync(LOG, HDR + '\n');

let best = null;
function record(x, r, accepted, tag = '') {
  const amps = ampSum(x);
  const line = [evalCount, ((Date.now() - START) / 1000).toFixed(0), accepted ? 1 : 0, r.mean.toFixed(3), r.losses.join('/'),
    r.energy.toFixed(1), r.Bc_mT.toFixed(3), r.Rm_ratio.toFixed(3), amps.toFixed(0),
    x.Im.toFixed(1), x.Iout.toFixed(1), x.Imid.toFixed(1), x.Iin.toFixed(1), x.Rm.toFixed(4), x.Rc.toFixed(4), x.zm.toFixed(3), x.Vb.toFixed(2), x.w.toFixed(4)].join(',');
  fs.appendFileSync(LOG, line + '\n' + (tag ? `# ${tag}\n` : ''));
  if (!best || r.mean < best.mean) {
    best = { ...x, ...r };
    fs.writeFileSync(BEST, JSON.stringify(best, null, 2));
  }
  console.log(`#${String(evalCount).padStart(3)} t=${((Date.now() - START) / 1000).toFixed(0)}s ${accepted ? 'ACCEPT' : '      '} loss=${r.mean.toFixed(1)} (${r.losses.join('/')}) Vb=${x.Vb.toFixed(0)} w=${x.w.toFixed(3)} Im=${x.Im.toFixed(0)} Rc=${x.Rc.toFixed(3)} Rm=${x.Rm.toFixed(3)} zm=${x.zm.toFixed(2)} ${tag}`);
}

// ---------- 起始点：第二轮采用方案 + Vb=60 ----------
let x = project({ Im: 9700, Iout: 1100, Imid: 1100, Iin: 1100, Rm: 0.167, Rc: 0.30, zm: 0.56, Vb: 60, w: 0.07 });
let r = evaluate(x);
record(x, r, true, 'start');

// ---------- 阶段 1：势垒宽度扫描（Vb 固定 60） ----------
for (const w of [0.03, 0.05, 0.10, 0.13, 0.16]) {
  const y = project({ ...x, w });
  const rr = evaluate(y);
  record(y, rr, false, `scan w=${w}`);
  if (rr.mean < r.mean) { x = y; r = rr; record(y, rr, true, 'take w'); }
}
console.log(`phase1 done: best w=${best.w}, Vb=${best.Vb}, loss=${best.mean.toFixed(1)}`);

// ---------- 阶段 2：(1+1)-ES，带自适应步长与坐标扫描 ----------
const RANGE = Object.fromEntries(VARS.map((k) => [k, BOUNDS[k][1] - BOUNDS[k][0]]));
let step = Object.fromEntries(VARS.map((k) => [k, 0.06 * RANGE[k]]));
let success = 0, failures = 0;
let cur = { ...x };              // 当前接受的父代：从 best 的物理参数开始（best 含 Rm/Rc 等）
for (const k of VARS) cur[k] = best[k];
r = { mean: best.mean };
while ((Date.now() - START) / 1000 < BUDGET_S && evalCount < 260) {
  // 每隔 8 步做一次单坐标扫描，其余做多坐标高斯扰动
  const coordMode = evalCount % 8 === 0;
  const y = { ...cur };
  if (coordMode) {
    const k = VARS[Math.floor(Math.random() * VARS.length)];
    y[k] = y[k] + (Math.random() < 0.5 ? -1 : 1) * step[k] * (1 + Math.random());
  } else {
    for (const k of VARS) if (Math.random() < 0.75) y[k] += (Math.random() * 2 - 1) * step[k];
  }
  const z = project(y);
  const rr = evaluate(z);
  const improved = rr.mean < r.mean * 0.98;   // 只在 >2% 改进时接受，抗 3 种子噪声
  if (improved) { cur = z; r = rr; success++; record(z, rr, true); }
  else { failures++; record(z, rr, false); }
  // 1/5 成功规则：连续失败则缩步，成功则缓慢放步
  if (success >= 2) { for (const k of VARS) step[k] *= 1.25; success = 0; }
  if (failures >= 8) { for (const k of VARS) step[k] *= 0.6; failures = 0; }
  // 步长下限，防止停转
  for (const k of VARS) step[k] = Math.max(step[k], 1e-4 * RANGE[k]);
}
console.log(`\nDONE evals=${evalCount} best loss=${best.mean.toFixed(2)} at`, JSON.stringify({
  Im: +best.Im.toFixed(0), Iout: +best.Iout.toFixed(0), Imid: +best.Imid.toFixed(0), Iin: +best.Iin.toFixed(0),
  Rm: +best.Rm.toFixed(4), Rc: +best.Rc.toFixed(4), zm: +best.zm.toFixed(3), Vb: +best.Vb.toFixed(1), w: +best.w.toFixed(4),
}));
