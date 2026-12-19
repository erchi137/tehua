// ============================================================================
// particles.js — 等离子体粒子推进（Boris 算法 + 电势垒静电力 + 端部 ECH 加热）
//
// 单位约定（仿真尺度，为可视化调慢回旋运动）：
//   * 位移：米；时间：秒；速度：m/s
//   * 能量显示：K_eV = ½·v²（即取 m/e 比例系数使 ½mv²/e = ½v²）
//   * q/m = 30000 C/kg → 在 B≈6.3 mT 中心场下回旋角频率 ω≈190 rad/s
//     （周期≈33 ms，肉眼可辨的螺旋轨道）
//   * 电势垒以"等效势垒能"（eV=½v² 单位）给出，静电场加速度 a_z = -dφ/dz
//   * 加热：在 |z| > HEAT_Z0 的磁瓶末端区域对垂直速度分量随机注入能量，
//     幅度 0~1 对应注入速率（模拟 ECH / 电子回旋共振加热）
// ============================================================================

import { computeB, barrierField } from './field.js';

export const QM = 160000;        // 荷质比 C/kg：保证 1.5 keV 粒子回旋半径 ≈ 4 cm（< 真空室半径 0.14 m）
                                 // 回旋频率 ω_c ≈ 1400 rad/s（亚帧率），轨迹呈平滑引导中心运动
export const WALL_R = 0.14;      // 真空室壁半径 m（线圈位于壁外，避免近导线场发散）
export const LOSS_Z = 0.68;      // 轴向损失面 |z|
export const HEAT_Z0 = 0.34;     // 加热区边界（磁瓶末端区域 |z| > HEAT_Z0）
export const HEAT_RATE = 45;     // 加热事件率常数（1/s）
export const HEAT_SIGMA = 0.42;  // 单次加热注入垂直速度的标准差 (m/s)
export const SEED_R = 0.095;     // 初始/重生径向范围（m）
export const SEED_Z = 0.25;      // 初始/重生轴向范围 |z|（m，中心区填充）

export const HIST = 9; // 每个粒子的轨迹历史帧数（含当前帧，渲染拖尾）
export const PATH_LEN = 420; // 高亮粒子的完整轨迹缓冲长度（帧，约 7 s @ 60fps）

export class Particles {
  constructor(N, { qm = QM, T0 = 1.0 } = {}) {
    this.qm = qm;
    this.N = N;
    this.T0 = T0;
    this.pos = new Float32Array(N * 3);
    this.vel = new Float32Array(N * 3);
    this.B = new Float32Array(N * 3);   // 最近一步的磁场（用于诊断/着色）
    this.hist = new Float32Array(N * HIST * 3);
    this.histHead = new Uint16Array(N);
    // 完整轨迹缓冲（随机高亮粒子用）：环形，PATH_LEN 帧
    this.path = new Float32Array(N * PATH_LEN * 3);
    this.pathHead = new Uint16Array(N);
    this.pathCount = new Uint16Array(N);
    this.energy = new Float32Array(N);  // ½v² (eV)
    this.tAlive = new Float32Array(N);  // 粒子存活时间
    this.lossL = 0; this.lossR = 0; this.lossWall = 0; this.lossTotal = 0;
    this.t = 0;
    this.rng = Math.random;
    this.initRandom();
  }

  // 初始分布：均匀柱体内 + 麦克斯韦速度分布（温度 T0 eV，vth=sqrt(2T0)）
  initRandom() {
    const { pos, vel, N } = this;
    const vth = Math.sqrt(2 * this.T0);
    for (let i = 0; i < N; i++) {
      const r = SEED_R * Math.sqrt(this.rng());
      const th = 2 * Math.PI * this.rng();
      pos[i * 3] = r * Math.cos(th);
      pos[i * 3 + 1] = r * Math.sin(th);
      pos[i * 3 + 2] = SEED_Z * 2 * (this.rng() - 0.5);
      vel[i * 3] = gauss(this.rng) * vth;
      vel[i * 3 + 1] = gauss(this.rng) * vth;
      vel[i * 3 + 2] = gauss(this.rng) * vth;
      this.energy[i] = 0.5 * (vel[i * 3] ** 2 + vel[i * 3 + 1] ** 2 + vel[i * 3 + 2] ** 2);
      this.tAlive[i] = 0;
      for (let h = 0; h < HIST; h++) {
        this.hist[(i * HIST + h) * 3] = pos[i * 3];
        this.hist[(i * HIST + h) * 3 + 1] = pos[i * 3 + 1];
        this.hist[(i * HIST + h) * 3 + 2] = pos[i * 3 + 2];
      }
      this.histHead[i] = 0;
      this.pathHead[i] = 0;
      this.pathCount[i] = 0;
    }
    this.lossL = 0; this.lossR = 0; this.lossWall = 0; this.lossTotal = 0;
    this.t = 0;
  }

  respawn(i) {
    const vth = Math.sqrt(2 * this.T0);
    const r = SEED_R * Math.sqrt(this.rng());
    const th = 2 * Math.PI * this.rng();
    this.pos[i * 3] = r * Math.cos(th);
    this.pos[i * 3 + 1] = r * Math.sin(th);
    this.pos[i * 3 + 2] = SEED_Z * 2 * (this.rng() - 0.5);
    this.vel[i * 3] = gauss(this.rng) * vth;
    this.vel[i * 3 + 1] = gauss(this.rng) * vth;
    this.vel[i * 3 + 2] = gauss(this.rng) * vth;
    this.energy[i] = 0.5 * (this.vel[i * 3] ** 2 + this.vel[i * 3 + 1] ** 2 + this.vel[i * 3 + 2] ** 2);
    this.tAlive[i] = 0;
    this.pathHead[i] = 0;
    this.pathCount[i] = 0; // 重生后轨迹从头开始，避免画出跳跃
  }

  setTargetN(n) { this.N = Math.max(50, Math.min(4000, n)); }

  // 一个时间步 dt（内部自动按回旋频率拆分子步以保持稳定）
  step(dt, coils, barrier, heatL, heatR) {
    const { pos, vel, N, qm } = this;
    const b = [0, 0, 0];
    // 先扫一遍当前各粒子 |B|，确定子步数保证 dt·ω < 1.2
    let maxB = 0;
    for (let i = 0; i < N; i++) {
      computeB(coils, pos[i * 3], pos[i * 3 + 1], pos[i * 3 + 2], b);
      const m = Math.sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
      if (m > maxB) maxB = m;
    }
    let nsub = Math.ceil((qm * dt * maxB) / 1.2);
    if (nsub < 1) nsub = 1;
    if (nsub > 48) nsub = 48;
    const hdt = dt / nsub;
    const qmh = (qm * hdt) / 2;

    for (let s = 0; s < nsub; s++) {
      for (let i = 0; i < N; i++) {
        const i3 = i * 3;
        const px = pos[i3], py = pos[i3 + 1], pz = pos[i3 + 2];
        let vx = vel[i3], vy = vel[i3 + 1], vz = vel[i3 + 2];

        // --- 磁场（洛伦兹力）与电势垒静电场 ---
        computeB(coils, px, py, pz, b);
        this.B[i3] = b[0]; this.B[i3 + 1] = b[1]; this.B[i3 + 2] = b[2];
        const { Ez } = barrierField(pz, barrier.Vb, barrier.w, barrier.zb);

        // --- 端部加热（|z| > HEAT_Z0）：垂直方向随机注入 ---
        const az = Math.abs(pz);
        if (az > HEAT_Z0 && az < LOSS_Z + 0.02) {
          const amp = pz > 0 ? heatR : heatL;
          if (amp > 0 && this.rng() < amp * HEAT_RATE * hdt) {
            const bm = Math.sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
            if (bm > 1e-9) {
              let e1x, e1y, e1z;
              if (Math.abs(b[2]) < 0.95) { e1x = b[1]; e1y = -b[0]; e1z = 0; }
              else { e1x = 1; e1y = 0; e1z = 0; }
              const e1m = Math.sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
              e1x /= e1m; e1y /= e1m; e1z /= e1m;
              const bxn = b[0] / bm, byn = b[1] / bm, bzn = b[2] / bm;
              const e2x = byn * e1z - bzn * e1y;
              const e2y = bzn * e1x - bxn * e1z;
              const e2z = bxn * e1y - byn * e1x;
              const s = HEAT_SIGMA * amp;
              const g1 = gauss(this.rng), g2 = gauss(this.rng);
              vx += s * (g1 * e1x + g2 * e2x);
              vy += s * (g1 * e1y + g2 * e2y);
              vz += s * (g1 * e1z + g2 * e2z);
            }
          }
        }

        // --- Boris 推进 ---
        vz += Ez * hdt * 0.5;                       // 半步电场加速（电场仅 z 向）
        const tx = qmh * b[0], ty = qmh * b[1], tz = qmh * b[2];
        let t2 = tx * tx + ty * ty + tz * tz;
        let tx2 = tx, ty2 = ty, tz2 = tz;
        if (t2 > 1) { const sc = 1 / Math.sqrt(t2); tx2 = tx * sc; ty2 = ty * sc; tz2 = tz * sc; t2 = 1; }
        const s = 2 / (1 + t2);
        const vpx = vx + (ty2 * vz - tz2 * vy);
        const vpy = vy + (tz2 * vx - tx2 * vz);
        const vpz = vz + (tx2 * vy - ty2 * vx);
        vx += s * (ty2 * vpz - tz2 * vpy);
        vy += s * (tz2 * vpx - tx2 * vpz);
        vz += s * (tx2 * vpy - ty2 * vpx);
        vz += Ez * hdt * 0.5;                       // 后半步电场加速

        // 位移
        const nx = px + vx * hdt, ny = py + vy * hdt, nz = pz + vz * hdt;

        // --- 损失判定与重生 ---
        if (nz > LOSS_Z) { this.lossR++; this.lossTotal++; this.respawn(i); continue; }
        if (nz < -LOSS_Z) { this.lossL++; this.lossTotal++; this.respawn(i); continue; }
        if (nx * nx + ny * ny > WALL_R * WALL_R) { this.lossWall++; this.lossTotal++; this.respawn(i); continue; }

        pos[i3] = nx; pos[i3 + 1] = ny; pos[i3 + 2] = nz;
        vel[i3] = vx; vel[i3 + 1] = vy; vel[i3 + 2] = vz;
        this.energy[i] = 0.5 * (vx * vx + vy * vy + vz * vz);
        this.tAlive[i] += hdt;
      }
    }
    this.t += dt;
  }

  // 每帧采样一次轨迹历史（渲染侧调用）
  sampleHistory() {
    const { pos, hist, histHead, N } = this;
    for (let i = 0; i < N; i++) {
      const h = histHead[i];
      hist[(i * HIST + h) * 3] = pos[i * 3];
      hist[(i * HIST + h) * 3 + 1] = pos[i * 3 + 1];
      hist[(i * HIST + h) * 3 + 2] = pos[i * 3 + 2];
      histHead[i] = (h + 1) % HIST;
    }
  }

  // 每帧把当前位置写入完整轨迹环形缓冲（高亮粒子轨迹用）
  samplePath() {
    const { pos, path, pathHead, pathCount, N } = this;
    for (let i = 0; i < N; i++) {
      const h = pathHead[i];
      const o = (i * PATH_LEN + h) * 3;
      path[o] = pos[i * 3];
      path[o + 1] = pos[i * 3 + 1];
      path[o + 2] = pos[i * 3 + 2];
      pathHead[i] = (h + 1) % PATH_LEN;
      if (pathCount[i] < PATH_LEN) pathCount[i]++;
    }
  }
}

// Box-Muller 高斯随机数
export function gauss(rng) {
  let u = 0, v = 0;
  while (u === 0) u = rng();
  while (v === 0) v = rng();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
