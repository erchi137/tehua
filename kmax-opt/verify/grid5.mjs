// 第五轮：在最佳电流分配（Im=9700, Ic=1100）上细调中心半径与镜像位置
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { designCoils, simulate, fieldMetrics } from './grid2.mjs';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const outPath = path.join(ROOT, 'data', 'grid5.csv');
if (fs.existsSync(outPath)) fs.unlinkSync(outPath);
const rows = [];
for (const Rc of [0.27, 0.28, 0.29, 0.30]) {
  for (const zm of [0.52, 0.54, 0.56, 0.58]) {
    const x = { Im: 9700, Iout: 1100, Imid: 1100, Iin: 1100, Rm: 0.167, Rc, zm };
    const coils = designCoils(x);
    const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
    const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
    const fm = fieldMetrics(coils);
    const row = { name: `Rc=${Rc} zm=${zm} Rm=0.167 Im=9700`, ...x, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) };
    rows.push(row);
    console.log(`${row.name}  Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
    fs.appendFileSync(outPath, JSON.stringify(row) + '\n');
  }
}
// 镜像半径下限敏感性
for (const Rm of [0.16, 0.165]) {
  const x = { Im: 9700, Iout: 1100, Imid: 1100, Iin: 1100, Rm, Rc: 0.28, zm: 0.55 };
  const coils = designCoils(x);
  const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
  const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
  const fm = fieldMetrics(coils);
  const row = { name: `Rm=${Rm} Rc=0.28 zm=0.55 Im=9700`, ...x, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) };
  rows.push(row);
  console.log(`${row.name}  Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
  fs.appendFileSync(outPath, JSON.stringify(row) + '\n');
}
rows.sort((a, b) => a.loss_mean - b.loss_mean);
fs.writeFileSync(path.join(ROOT, 'data', 'grid5.json'), JSON.stringify(rows, null, 2));
console.log('\n前 5:', rows.slice(0, 5).map((r) => `${r.name} → ${r.loss_mean.toFixed(1)}`).join(' | '));
