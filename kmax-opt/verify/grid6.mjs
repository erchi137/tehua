// 第六轮：结构变体——中心线圈轴向排布（压缩/展开）、混合半径、镜像位置微调
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Coil } from '../tools/kmax-physics/field.js';
import { simulate, fieldMetrics } from './grid2.mjs';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const outPath = path.join(ROOT, 'data', 'grid6.csv');
if (fs.existsSync(outPath)) fs.unlinkSync(outPath);

const ZC = [-0.42, -0.25, -0.08, 0.08, 0.25, 0.42];

// 8 线圈：镜像 2 个 + 中心 6 个；cR 为 6 个中心线圈的半径（或按对的 3 个值：外/中/内）
function makeBase({ Im = 9700, Ic = 1100, Rm = 0.167, Rc = 0.30, zm = 0.56, zScale = 1.0, RcByPair = null }) {
  const z = [-zm, ...ZC.map((v) => v * zScale), zm];
  const R = [Rm];
  if (RcByPair) {
    const [outer, mid, inner] = RcByPair;
    R.push(outer, mid, inner, inner, mid, outer);
  } else {
    R.push(Rc, Rc, Rc, Rc, Rc, Rc);
  }
  R.push(Rm);
  const I = [Im, Ic, Ic, Ic, Ic, Ic, Ic, Im];
  return z.map((zi, i) => new Coil({ name: 'C' + i, z: zi, R: R[i], I: I[i], isMirror: i === 0 || i === 7 }));
}

function evalDesign(name, params) {
  const coils = makeBase(params);
  const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
  const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
  const fm = fieldMetrics(coils);
  const row = { name, ...params, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) };
  fs.appendFileSync(outPath, JSON.stringify(row) + '\n');
  console.log(`${name.padEnd(30)} Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
  return row;
}

const rows = [];
for (const zScale of [0.85, 0.92, 1.0, 1.08]) rows.push(evalDesign(`zScale=${zScale}`, { zScale }));
for (const [label, RcByPair] of [['outer0.26', [0.26, 0.30, 0.30]], ['inner0.26', [0.30, 0.30, 0.26]], ['outer0.30-mid0.28', [0.30, 0.28, 0.30]]]) {
  rows.push(evalDesign(`pairs ${label}`, { RcByPair }));
}
for (const zm of [0.545, 0.555, 0.575]) rows.push(evalDesign(`zm=${zm}`, { zm }));
for (const Ic of [1000, 1200]) rows.push(evalDesign(`Ic=${Ic} (Im=9700)`, { Ic }));
rows.sort((a, b) => a.loss_mean - b.loss_mean);
fs.writeFileSync(path.join(ROOT, 'data', 'grid6.json'), JSON.stringify(rows, null, 2));
console.log('\n前 5:', rows.slice(0, 5).map((r) => `${r.name} → ${r.loss_mean.toFixed(1)}`).join(' | '));
