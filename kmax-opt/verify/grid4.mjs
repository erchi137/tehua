// 第四轮：在最佳几何上细调电流分配（总安匝固定 26 kA）
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { designCoils, simulate, fieldMetrics } from './grid2.mjs';

const ROOT = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const outPath = path.join(ROOT, 'data', 'grid4.csv');
const rows = [];
const geoms = [
  { name: 'G1', Rc: 0.28, Rm: 0.167, zm: 0.55 },
  { name: 'G2', Rc: 0.30, Rm: 0.167, zm: 0.60 },
];
for (const g of geoms) {
  for (const Im of [8000, 8500, 9100, 9700, 10300]) {
    const Ic = (26000 - 2 * Im) / 6;
    if (Ic < 100) continue;
    const x = { Im, Iout: Ic, Imid: Ic, Iin: Ic, Rm: g.Rm, Rc: g.Rc, zm: g.zm };
    const coils = designCoils(x);
    const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
    const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
    const fm = fieldMetrics(coils);
    rows.push({ name: `${g.name} Im=${Im} Ic=${Ic.toFixed(0)}`, ...x, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) });
    console.log(`${g.name} Im=${Im} Ic=${Ic.toFixed(0)}  Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
    fs.appendFileSync(outPath, rows.at(-1) ? JSON.stringify(rows.at(-1)) + '\n' : '');
  }
}
// 中心线圈电流分布（保持总和 26 kA，Im=9100 → 中心总和 7800，即 3 对之和 3900）
for (const g of geoms) {
  for (const [Iout, Imid, Iin] of [[1600, 1300, 1000], [1000, 1300, 1600], [1300, 1600, 1000], [1600, 1400, 900]]) {
    const x = { Im: 9100, Iout, Imid, Iin, Rm: g.Rm, Rc: g.Rc, zm: g.zm };
    const coils = designCoils(x);
    const runs = [0, 1].map((k) => simulate(coils, { seed: 20261213 + 1013 * k }));
    const mean = runs.reduce((a, r) => a + r.loss, 0) / 2;
    const fm = fieldMetrics(coils);
    const row = { name: `${g.name} dist ${Iout}/${Imid}/${Iin}`, ...x, Bc_mT: fm.Bc_mT, Rm_ratio: fm.Rm, loss_mean: mean, losses: runs.map((r) => r.loss) };
    rows.push(row);
    console.log(`${row.name}  Bc=${fm.Bc_mT.toFixed(2)} Rm=${fm.Rm.toFixed(2)} 损失=${mean.toFixed(1)} (${runs.map((r) => r.loss).join('/')})`);
    fs.appendFileSync(outPath, JSON.stringify(row) + '\n');
  }
}
fs.writeFileSync(path.join(ROOT, 'data', 'grid4.json'), JSON.stringify(rows, null, 2));
rows.sort((a, b) => a.loss_mean - b.loss_mean);
console.log('\n前 5:', rows.slice(0, 5).map((r) => `${r.name} → ${r.loss_mean.toFixed(1)}`).join(' | '));
