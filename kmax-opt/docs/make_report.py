#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 KMAX 优化 Word 报告（python-docx + Pillow）。"""
import json
from pathlib import Path

from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
DOCS = ROOT / 'docs'
FIG = DOCS / 'figures'
FIG.mkdir(parents=True, exist_ok=True)
OUT = DOCS / 'KMAX磁镜优化报告.docx'

CN_FONT = '微软雅黑'
FONT_REG = r'C:\Windows\Fonts\msyh.ttc'
FONT_BOLD = r'C:\Windows\Fonts\msyhbd.ttc'


def load(name):
    return json.loads((DATA / name).read_text(encoding='utf-8'))


v3 = load('verify-opt3.json')
v2 = load('verify-opt2.json')
vb = load('verify-best.json')
vc = load('verify-currents.json')
sweep = load('sweep.json')

# ---------------- figures ----------------
def bar_chart(path, labels, values, errors, colors, title, ylabel, figsize=(9, 4.2)):
    W, H = int(figsize[0] * 110), int(figsize[1] * 110)
    img = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(img)
    f_title = ImageFont.truetype(FONT_BOLD, 20)
    f_lab = ImageFont.truetype(FONT_REG, 14)
    f_tick = ImageFont.truetype(FONT_REG, 12)
    left, right, top, bottom = 90, 30, 55, 70
    vmax = max(v + e for v, e in zip(values, errors)) * 1.12
    n = len(values)
    slot = (W - left - right) / n
    bw = slot * 0.55
    d.text((left, 12), title, font=f_title, fill='#1F3864')
    d.text((10, top - 18), ylabel, font=f_tick, fill='#333333')
    # y ticks
    for k in range(6):
        val = vmax * k / 5
        y = H - bottom - (H - bottom - top) * k / 5
        d.line([(left - 5, y), (W - right, y)], fill='#E0E0E0', width=1)
        d.text((6, y - 8), f'{val:.0f}', font=f_tick, fill='#444444')
    d.line([(left, H - bottom), (W - right, H - bottom)], fill='#333333', width=2)
    for i, (lab, v, e, col) in enumerate(zip(labels, values, errors, colors)):
        cx = left + slot * (i + 0.5)
        bar_h = (H - bottom - top) * v / vmax
        y0 = H - bottom - bar_h
        d.rectangle([cx - bw / 2, y0, cx + bw / 2, H - bottom], fill=col)
        if e > 0:
            ey = (H - bottom - top) * e / vmax
            d.line([(cx, y0 - ey), (cx, y0 + ey)], fill='#222222', width=2)
            d.line([(cx - 6, y0 - ey), (cx + 6, y0 - ey)], fill='#222222', width=2)
            d.line([(cx - 6, y0 + ey), (cx + 6, y0 + ey)], fill='#222222', width=2)
        d.text((cx, y0 - 6), f'{v:.1f}', font=f_tick, fill='#222222', anchor='ms')
        # wrapped label
        parts = lab.split('\n')
        for j, part in enumerate(parts):
            d.text((cx, H - bottom + 8 + j * 17), part, font=f_tick, fill='#222222', anchor='ma')
    img.save(path)


def convergence_chart(path, csv_path):
    rows = []
    for line in Path(csv_path).read_text(encoding='utf-8').splitlines():
        if not line or line.startswith('eval,') or line.startswith('#'):
            continue
        p = line.split(',')
        rows.append((int(p[0]), float(p[3])))
    W, H = 980, 430
    img = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(img)
    f_title = ImageFont.truetype(FONT_BOLD, 20)
    f_tick = ImageFont.truetype(FONT_REG, 12)
    left, right, top, bottom = 80, 30, 55, 55
    xs = [r[0] for r in rows]
    ys = [r[1] for r in rows]
    ymin, ymax = min(ys) - 3, max(ys) + 3
    xmin, xmax = 1, max(xs)
    def X(x): return left + (W - left - right) * (x - xmin) / (xmax - xmin)
    def Y(y): return H - bottom - (H - top - bottom) * (y - ymin) / (ymax - ymin)
    d.text((left, 12), '第三轮 1 小时 ES：逐次评估损失与最优轨迹', font=f_title, fill='#1F3864')
    for k in range(5):
        yv = ymin + (ymax - ymin) * k / 4
        yy = Y(yv)
        d.line([(left - 5, yy), (W - right, yy)], fill='#E6E6E6', width=1)
        d.text((8, yy - 8), f'{yv:.0f}', font=f_tick, fill='#444444')
    d.line([(left, H - bottom), (W - right, H - bottom)], fill='#333333', width=2)
    d.line([(left, top), (left, H - bottom)], fill='#333333', width=2)
    # points
    best = 1e9
    best_pts = []
    for x, y in rows:
        best = min(best, y)
        best_pts.append((x, best))
        d.ellipse([X(x) - 4, Y(y) - 4, X(x) + 4, Y(y) + 4], outline='#7F7F7F', width=1)
    d.line([(X(x), Y(y)) for x, y in best_pts], fill='#C00000', width=3)
    for x in range(1, xmax + 1, max(1, xmax // 10)):
        d.text((X(x), H - bottom + 8), str(x), font=f_tick, fill='#444444', anchor='ma')
    d.text((left, H - 28), '评估序号（每次=3 种子 × 6 s × 500 粒子）', font=f_tick, fill='#333333')
    d.text((8, 30), '损失 /500', font=f_tick, fill='#333333')
    d.text((W - 250, 30), '灰圈：单次评估；红线：当前最优', font=f_tick, fill='#555555')
    img.save(path)


rows3 = {r['name']: r for r in v3['rows']}
bar200 = [
    ('基线\n默认运行点', rows3['baseline@默认(Vb12,w.07)']["loss_mean"], rows3['baseline@默认(Vb12,w.07)']["loss_sd"], '#A6A6A6'),
    ('基线\nVb=60,w=0.10', rows3['baseline@新运行点(Vb60,w.10)']["loss_mean"], rows3['baseline@新运行点(Vb60,w.10)']["loss_sd"], '#BFBFBF'),
    ('opt2\n默认运行点', rows3['opt2@默认']["loss_mean"], rows3['opt2@默认']["loss_sd"], '#8FAADC'),
    ('opt2\nVb=60,w=0.10', rows3['opt2@新运行点']["loss_mean"], rows3['opt2@新运行点']["loss_sd"], '#4472C4'),
    ('opt3\n默认运行点', rows3['opt3@默认']["loss_mean"], rows3['opt3@默认']["loss_sd"], '#A9D18E'),
    ('opt3\nVb=60,w=0.10', rows3['opt3@新运行点']["loss_mean"], rows3['opt3@新运行点']["loss_sd"], '#548235'),
]
bar_chart(FIG / 'loss_200eV.png', [b[0] for b in bar200], [b[1] for b in bar200],
          [b[2] for b in bar200], [b[3] for b in bar200],
          '200 eV 损失（6 s，600 粒子，3 种子，heat=0.55）', '损失 /600')
b1500 = [
    ('基线 默认', rows3['baseline@默认 1500eV']["loss_mean"], rows3['baseline@默认 1500eV']["loss_sd"], '#A6A6A6'),
    ('opt3 Vb=60,w=0.10', rows3['opt3@新运行点 1500eV']["loss_mean"], rows3['opt3@新运行点 1500eV']["loss_sd"], '#548235'),
]
bar_chart(FIG / 'loss_1500eV.png', [b[0] for b in b1500], [b[1] for b in b1500],
          [b[2] for b in b1500], [b[3] for b in b1500],
          '1500 eV 高温工况损失（6 s，600 粒子，3 种子，heat=0.55）', '损失 /600')
convergence_chart(FIG / 'longrun.png', DATA / 'longrun.csv')

# ---------------- docx helpers ----------------
doc = Document()
section = doc.sections[0]
section.page_height = Cm(29.7)
section.page_width = Cm(21.0)
section.left_margin = Cm(2.2)
section.right_margin = Cm(2.2)
section.top_margin = Cm(2.2)
section.bottom_margin = Cm(2.0)

for sname in ['Normal', 'Heading 1', 'Heading 2', 'Heading 3', 'Title']:
    st = doc.styles[sname]
    st.font.name = 'Calibri'
    rpr = st.element.get_or_add_rPr()
    rf = rpr.find(qn('w:rFonts'))
    if rf is None:
        rf = OxmlElement('w:rFonts')
        rpr.append(rf)
    rf.set(qn('w:ascii'), 'Calibri')
    rf.set(qn('w:hAnsi'), 'Calibri')
    rf.set(qn('w:eastAsia'), CN_FONT)
doc.styles['Normal'].font.size = Pt(10.5)
for sname, sz in (('Heading 1', 16), ('Heading 2', 13), ('Heading 3', 11.5)):
    doc.styles[sname].font.size = Pt(sz)
    doc.styles[sname].font.color.rgb = RGBColor(0x1F, 0x38, 0x64)


def cn_run(run, size=10.5, bold=False, color=None, italic=False):
    run.font.name = 'Calibri'
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    if color:
        run.font.color.rgb = RGBColor(*color)
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn('w:rFonts'))
    if rf is None:
        rf = OxmlElement('w:rFonts')
        rpr.append(rf)
    rf.set(qn('w:eastAsia'), CN_FONT)


def para(text='', style=None, size=10.5, bold=False, align=None, space_after=4, color=None):
    p = doc.add_paragraph(style=style)
    if align == 'center':
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = 1.25
    if text:
        cn_run(p.add_run(text), size=size, bold=bold, color=color)
    return p


def rich(parts, style=None, size=10.5, space_after=4):
    """parts: list of (text, bold) tuples in one paragraph."""
    p = doc.add_paragraph(style=style)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = 1.25
    for text, bold in parts:
        cn_run(p.add_run(text), size=size, bold=bold)
    return p


def bullet(text, size=10.5):
    p = doc.add_paragraph(style='List Bullet')
    p.paragraph_format.space_after = Pt(2)
    cn_run(p.add_run(text), size=size)
    return p


def shade(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement('w:shd')
    shd.set(qn('w:val'), 'clear')
    shd.set(qn('w:color'), 'auto')
    shd.set(qn('w:fill'), fill)
    tcPr.append(shd)


def table(headers, rows, widths=None, size=8.8, header_fill='DCE6F1', first_col_bold=False):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = 'Table Grid'
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    hdr = t.rows[0].cells
    for i, h in enumerate(headers):
        hdr[i].text = ''
        p = hdr[i].paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        cn_run(p.add_run(str(h)), size=size, bold=True)
        shade(hdr[i], header_fill)
    for r in rows:
        cells = t.add_row().cells
        for i, v in enumerate(r):
            cells[i].text = ''
            p = cells[i].paragraphs[0]
            cn_run(p.add_run(str(v)), size=size, bold=(first_col_bold and i == 0))
    if widths:
        for row in t.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Cm(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
    return t


def caption(text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(8)
    cn_run(p.add_run(text), size=8.5, color=(0x55, 0x55, 0x55))


def h1(text):
    doc.add_heading(text, level=1)


def h2(text):
    doc.add_heading(text, level=2)


def h3(text):
    doc.add_heading(text, level=3)


def fmt(x, n=1):
    return f'{x:.{n}f}'


# ==================== 封面 ====================
for _ in range(6):
    doc.add_paragraph()
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
cn_run(p.add_run('KMAX 磁镜装置优化报告'), size=26, bold=True, color=(0x1F, 0x38, 0x64))
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
cn_run(p.add_run('基于 FusionConcept 优化系统的三轮迭代与系统评估'), size=14, color=(0x40, 0x40, 0x40))
for _ in range(4):
    doc.add_paragraph()
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
cn_run(p.add_run('2026 年 12 月 20 日'), size=12)
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
cn_run(p.add_run('项目：kmax-opt（仓库 erchi137/tehua）'), size=10, color=(0x60, 0x60, 0x60))
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
cn_run(p.add_run('工具：FusionConcept L5（zip 4：2026-12-08；zip 5：2026-12-19）'), size=10, color=(0x60, 0x60, 0x60))
doc.add_page_break()

# ==================== 摘要 ====================
h1('摘要')
para('本报告完整记录 2026-12-13 至 2026-12-20 期间，使用 FusionConcept 优化系统对 KMAX 磁镜装置进行的三轮优化，'
     '并对这套系统的优化性能与可靠性作出评估。被优化的对象是 kmax-sim 中的 8 线圈磁镜（2 个镜像线圈 + 6 个中心螺线管，'
     '真空室半径 0.14 m，轴向损失面 |z|=0.68 m）；所有候选设计最终都用 KMAX 原生的全轨道 Boris 仿真'
     '（与网页版同一份 field.js / particles.js）做验收。')
rich([('三轮结果（200 eV、6 s、600 粒子、3 个固定随机种子、装置默认加热 55%）：', True)])
para('基线损失 194.3±21.8 /600（势垒 Vb=12 V、宽度 w=0.07 m）。第二轮采用方案（opt2）把损失降到 110.3±2.1（−43.2%）；'
     '第三轮在 opt2 几何上微调电流并把运行点改为 Vb=60 V、w=0.10 m，得到 opt3：88.0±1.7（相对基线 −54.7%）。'
     '1500 eV 高温工况下基线 1158.0±45.9 → opt3 762.0±13.9（−34.2%）。'
     '若保持默认运行点只换线圈，opt3 的损失为 109.3±1.5，与 opt2 的 110.3±2.1 基本持平——第三轮相对第二轮的额外收益主要来自势垒运行点的联合调整。')
h2('系统评估要点')
bullet('L5 的数值内核是可靠的：伴随梯度与有限差分的相对误差 ≤5×10⁻⁷（基线点与人为制造纹波的点都验过），'
       '几何约束 manufacture、约束 L-BFGS 与增广拉格朗日都能稳定工作；全部脚本在 Julia 1.12.6 上可复现（上游声明 1.10 系，仅有版本警告）。')
bullet('L5 自带的“open mirror”目标函数不能直接用于 KMAX：它奖励无界的 log 镜比、轨道只跟一次反弹，'
       '看不到多次反弹的漂移损失。用它直接优化得到的方案在原生仿真下损失变差 45%–85%；即使经过标定（R²=0.934），'
       '梯度优化器的输出仍比基线差约 9%。')
bullet('第三轮使用的新版 FusionConcept（zip 5）相对 zip 4 在 L5 内核上只有 bridge.jl 一处改动，'
       '其余更新集中在语义搜索/Stage v51 测试/M7-D 边界；对 KMAX 的 L5 优化结论没有内核层面的变化。'
       '本报告没有在 KMAX 上使用语义搜索主流程（缺少 KMAX 的语义模型与实验数据）。')
bullet('最可靠的工作方式是“原生在环”：把 KMAX 仿真直接作为目标函数，用固定随机种子做配对比较。'
       '第二轮/第三轮的采用方案都来自这种方式，而系统梯度优化的直接输出被实测否决并记录在案。')
bullet('重要的保留意见：用新版系统的 manufacture 复核发现，opt2/opt3 在线圈能量（约束 45 J，实际约 57.4 J）、'
       '壁间隙与线匝间距上超出第一轮为 L5 人为设定的限值——因为原生在环搜索没有再施加这些约束。'
       '这一点在 §5.4 讨论。')

# ==================== 1 ====================
h1('1 对象与方法')
h2('1.1 KMAX 磁镜与 kmax-sim')
para('KMAX 磁镜由 8 个圆形线圈构成：两端镜像线圈（初始 R=0.18 m、z=±0.52 m、I=7000 A）与 6 个中心螺线管'
     '（R=0.22 m、z=±0.42/±0.25/±0.08 m、I=1000 A）。真空室半径 0.14 m，轴向损失面 |z|=0.68 m。'
     '磁场由完全椭圆积分解析计算（每个线圈为载流圆环，支持倾角；导线近场幅值封顶 0.05 T）；'
     '粒子用 Boris 算法推进，自动按回旋频率拆子步；q/m = 1.6×10⁵ C/kg 是网页版的缩放单位（K_eV = ½v²）；'
     '两端偏压电极产生双高斯电势垒 φ(z)，反射平行动能低于 qVb 的离子；|z|>0.34 m 区域有端部 ECH 加热，'
     '向垂直速度分量随机注入能量。网页版可调参数包括各线圈 R/I/倾角/z、势垒 Vb（0–60 V）与宽度 w（0.03–0.16 m）、'
     '左右加热幅度（0–100%）、粒子数（300–3000）、初始温度（0.5–1500 eV）与仿真速度。')
h2('1.2 评价指标与统计口径')
para('损失数用 KMAX 的 lossTotal（端部左/右 + 径向壁损失）在给定时间窗内的累计次数；'
     '损失率 = lossTotal / (t·N)，约束时间 τ = 1/损失率。平均动能 ⟨K⟩ 由粒子能量平均得到。'
     '场指标在轴上计算：B_c = B(z=0)，B_t = max_{|z|≤0.68} B(z)，镜比 Rm = B_t/B_c；总安匝 ΣI = Σ|I_i|。'
     '所有对比都在同一组固定随机种子下做配对：种子 20261213 + 1013·k（k=0,1,2）。'
     '表里的“±”是种子间样本标准差（n=2 或 3），因此对 <3%–5% 的差异不能下结论。')
h2('1.3 FusionConcept 系统与 L5 优化栈')
para('FusionConcept 把聚变装置概念搜索组织成 G1（物理过程/方程/守恒）、G2（空间/边界/场源）、G3（驱动/控制/工程网络）三层，'
     '并用 typed AST 与算子超图表示候选；正式搜索入口为 scripts/law_semantic_search.py，候选求解与评价通过 scripts/run.jl。'
     '本项目中与 KMAX 直接相关的是其 L5 子包（src/l5/，FusionConceptStage01 的 Physics/Types 作为底层依赖）：')
bullet('FourierLayout / pack / windings：每个线圈由 a₀ + 3 阶谐波的 XYZ 系数、电流 I、导体软核半径 r_v 表示（8 个线圈共 184 维），'
       '既参数化圆形线圈，也允许优化器把线圈形变成非圆形状。')
bullet('biot_savart_adjoint.jl：分段 Biot-Savart 场及其伴随 VJP（field_vjp! / prepare_field / magnetic_field），'
       '可把任意场相关的目标梯度传回线圈参数。')
bullet('dynamics_adjoint.jl：一阶哈密顿引导中心方程及其伴随，μ=|B| 守恒，带曲率漂移、grad-B 漂移与镜力。')
bullet('geometry.jl：CylinderRegion/TorusRegion、线-壁/线-线距离、曲率、长度、磁能、受力、峰值场与应力的制造约束'
       '（manufacture 返回 margins 与 Jacobian）。')
bullet('optimizer.jl：带盒约束与非线性不等式约束的 L-BFGS + 增广拉格朗日（optimize）。')
para('本项目把 KMAX 的 8 个圆形线圈映射进 FourierLayout(order=3, segments=16, coil_count=8)，'
     '区域取 CylinderRegion(0.14, 0.68)，制造约束取 clearance 0.015 m、min_gap 0.03 m、最小弯曲半径 0.12 m、'
     '最大总长 15 m、最大能量 45 J、最大受力 1e6 N、峰值场 0.15 T，并额外加了一条总安匝预算（Σ|I| ≤ 预算）的线性约束行。'
     '粒子物种取 m=e=1.602e-19 kg、q=m·1.6e5=2.563e-14 C，使 v=√(2K_eV)、ω=1.6e5·B，与 kmax-sim 逐项一致。')
h2('1.4 版本与差异')
para('zip(5)（2026-12-19）相对 zip(4)（2026-12-08）：新增 40 个文件、修改 156 个、删除 0 个（逐文件 SHA-256 对比）。'
     '新增内容主要在语义搜索/Stage v51 测试、M7-D 边界文档 Limitations.md 与 L5 提名脚本；'
     'src/l5/ 中只有 bridge.jl 改动（56790 → 56998 字节），线圈优化/伴随梯度/几何约束内核没有变化。'
     '因此“最新系统”对 KMAX 的 L5 优化结论不会因版本更新而改变；本轮改进来自目标函数与设计空间的扩展、'
     '以及把验收闭环接回原生仿真。')
para('项目安装与运行：Julia 1.12.6（上游要求 1.10 系列；Manifest 的 julia_version 为 1.10.5，会有版本警告）、'
     'Node.js 24（验收脚本无第三方依赖）、Python 3.12（仅用于本报告的 python-docx 与 Pillow 绘图）。')

# ==================== 2 ====================
h1('2 第一轮：接入、伴随梯度与目标函数标定（2026-12-13）')
h2('2.1 模型映射')
table(['KMAX（kmax-sim）', 'FusionConcept L5 中的表示'],
      [['8 个圆线圈（R, z, I）', 'FourierLayout(3,16,8)，a₀=圆心、cos/sin 一阶项=半径，184 个参数'],
       ['真空室 R=0.14 m、损失面 |z|=0.68 m', 'CylinderRegion(0.14, 0.68)'],
       ['导线近场封顶 0.05 T', '由场值检查与优化边界间接处理（不进入伴随）'],
       ['q/m=1.6e5 C/kg、K_eV=½v²', 'ParticleSpecies(m=e, q=m·1.6e5, E=K_eV·e)'],
       ['势垒 Vb, w（双高斯）', 'L5 目标函数中未包含（第三轮加入设计变量）'],
       ['端部 ECH 加热', '目标函数中最初未包含（第三轮固定 heat=0.55）'],
       ['线圈能量/峰值场/间隙', 'GeometryLimits：45 J / 0.15 T / 0.015 m / 0.03 m 等']],
      widths=[6.5, 9.5], size=8.8)
caption('表 2-1 KMAX 到 L5 的映射')
h2('2.2 梯度验证与修复')
para('用 opt/gradcheck.jl 对 8 个电流分量做中心差分（h=1 A），伴随梯度与差分的最大相对误差：'
     '基线点 5.9×10⁻⁸，人工制造的纹波点 5.3×10⁻⁷。过程中发现并修正了两个真实缺陷：'
     '（1）轨道项的平均分母与梯度分母不一致（9 条场线 vs 24 条轨道，误差 18%–200%）；'
     '（2）单调性惩罚只约束 +z 一侧，优化器于是“卖左端”换取右端镜比。修正后在基线点与纹波点都恢复到 10⁻⁷ 量级。')
h2('2.3 L5 自带目标函数的失效')
para('L5 的 open mirror 目标（experiments.jl 的 benchmark_objective）由三部分组成：'
     '沿磁力线的 0.425·log(B_launch/B_end)（奖励镜比但无界）、一次穿越的引导中心轨道壁惩罚（约 1 次反弹）、'
     '中心场下限。把它直接用于 KMAX（把场下限从 1.26 T 改为 2 mT、加总安匝预算）后，优化器给出“压低中心场、拉高镜比”的设计，'
     '但原生验收明显变差：')
table(['方案', 'Rm', 'B_c (mT)', '原生损失 /600', '端部', '径向'],
      [['基线', '3.23', '8.67', '209', '173', '36'],
       ['L5 目标直接优化（旧目标 + 45 J 能量上限）', '4.13', '8.52', '302', '216', '86'],
       ['同预算下重分配（镜像 8500 / 中心 500 A）', '5.5', '5.56', '344', '146', '198'],
       ['中心线圈电流 ×1.3（只抬 B_c，Rm 降）', '2.99', '10.76', '218', '193', '25'],
       ['中心 R=0.25（只改几何）', '3.29', '8.50', '189', '148', '41']],
      widths=[6.6, 1.6, 2.0, 2.6, 1.5, 1.5], size=8.6)
caption('表 2-2 系统自带目标函数的反例（200 eV，8 s，600 粒子，纯磁约束）')
para('原因：KMAX 的真实损失由多次反弹后的 grad-B/曲率漂移主导（6–8 s 约 300 次反弹），'
     '而 L5 的轨道只跟一次反弹；同时 log(Rm) 项无界，优化器不断抽干中心线圈。')
h2('2.4 标定后的目标')
para('改用两个有界、可微的物理量：漂移代理 χ = ΔB/(B²Δz)（∝ 漂移速度）在轴上 26 个点（两侧各一遍）的均方，'
     '归一化到基线值作为 drift_ratio；以及各向同性分布落在损失锥内的比例 f_lc = 1−√(1−B_c/B_t)，'
     '两侧用 p=4 的范数取较弱一端。用 8 个候选的原生实测损失做最小二乘：')
para('loss ≈ −71.5 + 93.2·drift_ratio + 1107.6·f_lc，R² = 0.934；归一化权重 drift=1.0、mirror≈11.9（取 10 以抵消 p-范数系数）。')
table(['候选', '实测损失 /500', '预测', 'drift_ratio', 'f_lc'],
      [['uniform ×1.3', '171', '173', '0.592', '0.171'],
       ['centralR 0.25', '189', '213', '1.054', '0.168'],
       ['uniform ×1.15', '199', '188', '0.756', '0.171'],
       ['mirrorR 0.17', '202', '210', '1.127', '0.160'],
       ['baseline', '209', '211', '1.000', '0.171'],
       ['centralR 0.20', '234', '210', '0.969', '0.173'],
       ['central 6000/1300 A', '235', '236', '0.523', '0.234'],
       ['mirror 8500/500 A', '344', '342', '3.322', '0.094']],
      widths=[4.2, 2.8, 2.0, 2.6, 2.0], size=8.6)
caption('表 2-3 标定集（200 eV，8 s，600 粒子，1 种子；预测由拟合式给出）')
h2('2.5 第一轮结果')
para('标定后的梯度优化器（184 维只放电流，26 kA 预算）把代理目标从 3.03 降到 2.61，但原生验收反而 +9.4%'
     '（165±4→180±3 /600，200 eV；1500 eV 为 −1.7%），再次被否决。随后用受控扫描（verify/sweep.mjs）找到第一轮采用方案：'
     '中心线圈 R 0.24 m（原 0.22）+ 镜像电流 9100 A（原 7000），总安匝 24.2 kA。')
table(['方案', 'ΣI (kA)', 'B_c (mT)', 'Rm', '损失 /500（3 种子）', '相对基线'],
      [[r['name'], f"{r['amp_turns']/1000:.1f}", f"{r['Bc_mT']:.2f}", f"{r['Rm']:.2f}", f"{r['loss_mean']:.1f} ± {r['loss_sd']:.1f}",
        ('—' if i == 0 else f"{(r['loss_mean']/sweep[0]['loss_mean']-1)*100:+.1f}%")]
       for i, r in enumerate(sweep)],
      widths=[6.4, 1.6, 1.8, 1.4, 3.0, 2.0], size=8.4)
caption('表 2-4 第一轮扫描（200 eV，6 s，500 粒子，3 种子，纯磁约束）')
para('第一轮采用方案的原生验收（500 粒子，6 s，2 种子）：纯磁约束 165±4 → 118±6（−28.3%）；'
     '装置默认（Vb=12 V、加热 55%）167±13 → 110±1（−34.2%）；1500 eV 904±13 → 714±9（−21.0%）。')
h2('2.6 第一轮小结')
bullet('L5 的伴随梯度、几何约束与优化器在数学与工程实现上是正确的（有限差分验证到 10⁻⁷）。')
bullet('但它的 open-mirror 目标对 KMAX 的物理机制（多次反弹漂移损失）没有覆盖，直接优化的结果不可用。')
bullet('标定后的代理把排序从“完全相反”改善到 R²=0.93，但不足以支撑 184 维优化：梯度优化器仍然输给简单扫描。'
       '第一轮采用方案来自原生验收扫描。')

# ==================== 3 ====================
h1('3 第二轮：原生在环的几何/电流扫描（2026-12-17）')
h2('3.1 方法')
para('第二轮把 KMAX 原生 Boris 仿真直接放在优化环内：固定种子（20261213+1013k）配对比较，每次 2 种子 × 6 s × 500 粒子，'
     '纯磁约束（Vb=0、加热关）。搜索用 verify/grid2–grid7 做分维扫描与受控实验，目标始终是原生损失。'
     '搜索空间包括：中心半径 Rc、镜像半径 Rm、镜像位置 zm、镜像/中心电流分配、中心排布缩放、混合半径等。')
h2('3.2 轨迹')
table(['步骤', '改动', 'ΣI (kA)', 'B_c (mT)', 'Rm', '损失 /500'],
      [['0', '基线', '20.0', '8.67', '3.23', '161.7 ± 5.5'],
       ['1', '第一轮采用方案', '24.2', '9.07', '3.89', '118.0'],
       ['2a', '26 kA 均匀 + 中心 R 0.28', '26.0', '10.83', '3.36', '108.0'],
       ['2b', '全因子：中心 R 0.28–0.30，镜像 R 0.167，z_m 0.55–0.60', '26.0', '9.9–10.5', '3.7–3.8', '92–94'],
       ['2c', '电流分配：镜像 9700 / 中心 1100 A，Rc=0.28，zm=0.55', '26.0', '9.07', '4.40', '89.5'],
       ['2d', '细网格：Rc=0.30，zm=0.56，Rm=0.167', '26.0', '8.85', '4.49', '86.0'],
       ['2e', '结构变体（排布压缩 0.85、中心电流 1200 等）', '26.0', '—', '—', '85.5–86.5（噪声内）']],
      widths=[1.1, 7.6, 1.7, 1.9, 1.6, 2.4], size=8.4)
caption('表 3-1 第二轮搜索轨迹（200 eV，6 s，500 粒子，2 种子）')
h2('3.3 第二轮采用方案 opt2')
para('opt2：中心 6 线圈 R=0.30 m、镜像线圈 R=0.167 m @ z=±0.56 m、镜像电流 9700 A、中心电流 1100 A，总安匝 26 kA。'
     '原生验收（600 粒子，6 s，3 种子）见下表。')
table(['工况', '基线损失 /600', 'opt2 损失 /600', '变化', 'τ 基线→优化'],
      [['纯磁约束（200 eV）', f"{v2['scenarios'][0]['baseline']['loss_mean']:.0f} ± {v2['scenarios'][0]['baseline']['loss_sd']:.0f}",
        f"{v2['scenarios'][0]['optimized']['loss_mean']:.0f} ± {v2['scenarios'][0]['optimized']['loss_sd']:.0f}",
        f"{(v2['scenarios'][0]['optimized']['loss_mean']/v2['scenarios'][0]['baseline']['loss_mean']-1)*100:.1f}%",
        f"{v2['scenarios'][0]['baseline']['tau_s']:.1f} → {v2['scenarios'][0]['optimized']['tau_s']:.1f} s"],
       ['装置默认（200 eV，Vb=12 V，加热 55%）', f"{v2['scenarios'][1]['baseline']['loss_mean']:.0f} ± {v2['scenarios'][1]['baseline']['loss_sd']:.0f}",
        f"{v2['scenarios'][1]['optimized']['loss_mean']:.0f} ± {v2['scenarios'][1]['optimized']['loss_sd']:.0f}",
        f"{(v2['scenarios'][1]['optimized']['loss_mean']/v2['scenarios'][1]['baseline']['loss_mean']-1)*100:.1f}%",
        f"{v2['scenarios'][1]['baseline']['tau_s']:.1f} → {v2['scenarios'][1]['optimized']['tau_s']:.1f} s"],
       ['高温极限（1500 eV）', f"{v2['scenarios'][2]['baseline']['loss_mean']:.0f} ± {v2['scenarios'][2]['baseline']['loss_sd']:.0f}",
        f"{v2['scenarios'][2]['optimized']['loss_mean']:.0f} ± {v2['scenarios'][2]['optimized']['loss_sd']:.0f}",
        f"{(v2['scenarios'][2]['optimized']['loss_mean']/v2['scenarios'][2]['baseline']['loss_mean']-1)*100:.1f}%",
        f"{v2['scenarios'][2]['baseline']['tau_s']:.1f} → {v2['scenarios'][2]['optimized']['tau_s']:.1f} s"]],
      widths=[4.8, 2.6, 2.6, 1.8, 2.6], size=8.6)
caption('表 3-2 opt2 原生验收（verify-opt2.json，3 种子，6 s，600 粒子）')
h2('3.4 第二轮小结')
bullet('在固定总安匝的约束下，KMAX 基线已接近最优：把安匝搬去镜像线圈会让端部损失下降但径向损失暴涨'
       '（镜像 8500/中心 500 A：损失 344，径向 198）；真正同时改善的是“把中心线圈做大 + 镜像做小并外移 + 增加总安匝”。')
bullet('KMAX 网页版的线圈电流滑块上限是 ±9000 A；压回 9000 A 的等效设计损失 95.5/500，比 9700 A 的 86.0 差约 10%（verify/grid7.mjs）。')
bullet('第二轮的一切结论都来自原生验收扫描；期间没有使用 L5 的伴随优化器，因为第一轮已证明其目标不可靠。')

# ==================== 4 ====================
h1('4 第三轮：新版系统 + 势垒/加热联合优化（2026-12-19/20）')
h2('4.1 新版系统与探针')
para('新版 FusionConcept（zip 5）对 L5 内核只改了 bridge.jl；vendored 子集已更新到 zip 5，并用 opt/check_design.jl 复核了约束（见 §4.5）。'
     '在扩展设计空间前，先用 verify/probe7.mjs 做了势垒/加热/安匝/倾斜的单因素探针（200 eV，6 s，500 粒子，2 种子，opt2 线圈）：')
table(['配置', '损失 /500', '备注'],
      [['Vb=0, heat=0', '86.0', '纯磁约束（与第二轮同口径）'],
       ['Vb=12, heat=0.55', '89.5', '装置默认运行点'],
       ['Vb=30, heat=0.55', '87.5', ''],
       ['Vb=60, heat=0.55', '76.5', '势垒是最强的单一杠杆'],
       ['Vb=60, heat=0.20', '72.5', '加热功率降低也减损'],
       ['基线线圈 Vb=12 / 60, heat=0.55', '166.5 / 134.0', '势垒对基线同样有效（−19.5%）'],
       ['opt2 电流 ×1.15（30 kA）', '81.5', '安匝仍有效'],
       ['opt2 电流 ×1.30（34 kA）', '74.5', ''],
       ['镜像线圈倾斜 ±10°（X / Y）', '154.0 / 174.0', '倾斜显著变差'],
       ['镜像线圈倾斜 ±20° / ±30°', '282.5 / 406.0', ''],
       ['镜像线圈同向倾斜 +10°', '88.5', '与不倾斜接近']],
      widths=[6.2, 3.0, 6.0], size=8.4)
caption('表 4-1 势垒/加热/安匝/倾斜探针')
h2('4.2 联合优化设置')
para('设计向量（左右对称，9 维）：Im、Iout、Imid、Iin（4 路电流）、Rm、Rc、zm（镜像半径、中心半径、镜像位置）、Vb、w（势垒电压、宽度）。'
     '固定：加热幅度 0.55、T0=200 eV、中心线圈位置 ±0.42/±0.25/±0.08 m。边界：Im∈[3000,12000] A、中心电流∈[100,4000] A、'
     'Rm∈[0.167,0.22] m、Rc∈[0.22,0.30] m、zm∈[0.48,0.62] m、Vb∈[0,60] V、w∈[0.03,0.16] m；总安匝 Σ|I| ≤ 26 kA（超预算按比例投影回可行域）。')
para('目标：3 个固定种子的平均损失（200 eV，6 s，500 粒子，heat=0.55，Vb/w 作为设计变量）。'
     '算法：起点 opt2 + Vb=60 V + w=0.07 m（80.0/500）；先扫描 w（0.03–0.16），w=0.10 时 75.0，接受；'
     '之后 (1+1)-ES：每步对 75% 坐标做高斯扰动（步长 6% 量程）、每 8 步一次单坐标扫描，1/5 成功规则调步长，'
     '只有超过 2%（抗 3 种子噪声）才接受。一次评估约 24 s CPU（3 种子 × 8 s），预算 3300 s（脚本时钟），实际运行约 1 小时 53 分（受机器时钟跳变影响）。')
h2('4.3 运行与收敛')
para('共完成 42 次评估（含 w 扫描），2 次接受；最优出现在第 25 次评估（74.0，种子 74/68/80），'
     '与第 37 次（74.3）差异在噪声内。逐次日志见 data/longrun.csv，最优见 data/longrun-best.json。')
doc.add_picture(str(FIG / 'longrun.png'), width=Cm(15.6))
doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
caption('图 4-1 第三轮 1 小时 ES 的逐次损失与当前最优轨迹')
paras = [('第三轮搜索期间修复的一个记录缺陷：最优记录里的“镜比 Rm”覆盖了“镜像线圈半径 Rm”字段，'
          '导致 ES 把半径钳到 0.22 m 上限、在 379 s 时停住；修复后从 Vb=60、w=0.07 重新启动，'
          '即本报告所用的 42 次评估。')]
for t in paras:
    para(t)
h2('4.4 opt3 与验收')
para('第三轮最优（opt3）：Im=9633.7 A，Iout=Imid=1092.5 A，Iin=1181.4 A，Rm=0.167 m，Rc=0.30 m，zm=0.56 m，'
     'Vb=60 V，w=0.10 m；总安匝 26.0 kA。新版 FusionConcept 复核场指标：B_c=9.105 mT、B_t=39.712 mT、Rm=4.36。')
table(['配置（200 eV，heat=0.55）', '损失 /600', '相对基线@默认'],
      [[r['name'], f"{r['loss_mean']:.1f} ± {r['loss_sd']:.1f}", f"{(r['loss_mean']/rows3['baseline@默认(Vb12,w.07)']['loss_mean']-1)*100:+.1f}%"]
       for r in v3['rows'] if r['T0'] == 200],
      widths=[8.4, 3.6, 3.2], size=8.8)
caption('表 4-2 第三轮析因验收（verify-opt3.json，600 粒子，6 s，3 种子）')
doc.add_picture(str(FIG / 'loss_200eV.png'), width=Cm(15.4))
doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
caption('图 4-2 200 eV 损失：线圈（基线与 opt2/opt3）× 运行点（默认 Vb=12,w=0.07 与 Vb=60,w=0.10）')
table(['1500 eV 工况', '损失 /600', '相对基线'],
      [['基线 @ 默认', f"{rows3['baseline@默认 1500eV']['loss_mean']:.1f} ± {rows3['baseline@默认 1500eV']['loss_sd']:.1f}", '—'],
       ['opt3 @ 新运行点', f"{rows3['opt3@新运行点 1500eV']['loss_mean']:.1f} ± {rows3['opt3@新运行点 1500eV']['loss_sd']:.1f}",
        f"{(rows3['opt3@新运行点 1500eV']['loss_mean']/rows3['baseline@默认 1500eV']['loss_mean']-1)*100:.1f}%"]],
      widths=[6.2, 3.6, 2.6], size=8.8)
caption('表 4-3 1500 eV 高温工况验收')
doc.add_picture(str(FIG / 'loss_1500eV.png'), width=Cm(12.0))
doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
caption('图 4-3 1500 eV 损失对比')
para('解读：opt3 相对 opt2 在同一运行点下 96.0→88.0（−8.3%）；opt3 的线圈调整本身（默认运行点 110.3→109.3）收益很小，'
     '第三轮相对第二轮的额外增益主要来自把势垒从 Vb=12 V、w=0.07 m 调到 Vb=60 V、w=0.10 m（opt2 默认 110.3 → 新运行点 96.0，−13.0%）。')
h2('4.5 新系统的约束复核')
para('用新版 FusionConcept 的 manufacture 对三个设计复核几何与制造约束（opt/check_design.jl，输出 data/new-system-check.txt）。'
     '裕度为负表示违反该约束（归一化到对应尺度）：')
table(['设计', 'wall_clearance', 'winding_separation', 'energy', 'peak_field', 'amp_turns', '可行'],
      [['baseline', '+0.0260', '+0.0235', '+0.2432', '+0.4946', '+0.2308', '是'],
       ['opt2', '−0.0965', '−0.0172', '−0.2829', '+0.2952', '0.0000', '否'],
       ['opt3', '−0.0965', '−0.0172', '−0.2756', '+0.2997', '−0.0000', '否']],
      widths=[2.2, 2.2, 2.6, 1.8, 1.8, 1.8, 1.2], size=8.6)
caption('表 4-4 新版 FusionConcept 对采用方案的约束裕度（其余约束为正，未列出）')
para('opt2/opt3 的壁间隙、线匝间距与线圈能量超出了第一轮为 L5 设定的限值：实际壁间隙约 0.0054 m（要求 0.015 m）、'
     '能量约 57.4 J（上限 45 J）、线匝间距约 0.0283 m（要求 0.03 m）。原因是第二轮/第三轮的原生在环搜索没有带上这些 L5 约束，'
     '且 45 J 与 0.015 m 是项目假设而非 KMAX 实测限制。若坚持 L5 约束，需要把安匝降到约 23 kA 或放宽能量/间隙限值——'
     '这是“原生在环结论”与“工具约束可行域”之间的缺口。')
h2('4.6 第三轮小结')
bullet('势垒电压是最强的单一自由度（Vb 12→60 约 −14.5%）；宽度 w=0.10 m 优于默认 0.07 m；加热幅度显著影响损失，但它决定等离子体能量，不能单独压低。')
bullet('镜像倾斜在单粒子全轨道仿真里是负收益；同向小角度倾斜与不倾斜接近。')
bullet('1 小时原生在环 ES 把搜索目标从 80.0 降到 74.0/500（−7.5%），相对第二轮几何+电流，额外增益只有约 −8.3%（同运行点）。')
bullet('联合优化让最终方案在 200 eV 装置默认工况达到 88.0±1.7 /600（相对基线 −54.7%），1500 eV 达到 −34.2%。')

# ==================== 5 ====================
h1('5 系统评估：优化性能与可靠性')
h2('5.1 计算性能')
table(['路径', '单次评估耗时', '典型规模', '说明'],
      [['L5 open 目标（含 9 条场线×2 方向 + 24 条轨道）', '约 1.2 s（4 线程）', '62–162 次 L-BFGS 迭代，9–35 s', 'Julia 侧，含伴随梯度'],
       ['L5 标定目标（drift + f_lc + 单调）', '约 0.2–0.4 s', '同上', '去掉轨道积分后更快'],
       ['L5 几何阶段（32 维）', '约 2.5 s/次', '88 次迭代，223 s', '桥接/制造约束开销较大'],
       ['KMAX 原生 1 种子（500 粒子，6 s）', '约 8 s', '—', 'Boris 18–48 子步/步'],
       ['KMAX 原生 3 种子（500 粒子，6 s）', '约 24 s', '42 次 = 1 小时 53 分', '第三轮 ES 的评估单元'],
       ['KMAX 原生 600 粒子验收', '约 10 s/种子', '8 配置 × 3 种子', 'verify3.mjs']],
      widths=[6.2, 2.4, 3.6, 4.0], size=8.4)
caption('表 5-1 各类评估的计算成本')
para('FusionConcept 的梯度优化在“单次评估”和“迭代次数”上比原生仿真便宜 1–2 个数量级（秒级 vs 分钟级），'
     '这是它最大的性能优势：一个 26 kA 设计方案的原生验收要 3 种子约 24 s，而 L5 伴随目标一次只要 0.2–1.2 s，'
     '可以支撑上百次迭代。但这种速度只有在目标函数可信时才有价值——见 §5.3。')
h2('5.2 数值正确性')
bullet('伴随梯度：与中心差分最大相对误差 5.9×10⁻⁸（基线）、5.3×10⁻⁷（纹波点）；修复了两个真实缺陷（平均分母不一致、单调项漏 −z 侧）。')
bullet('跨实现一致性：Julia L5 场核与 JS kmax-sim 场核在基线 8 线圈上的 B_c/B_t/Rm 偏差 <0.5%（8.62/28.10/3.26 vs 8.67/27.97/3.23），差异来自 16 边形分段与解析圆环。')
bullet('几何约束：manufacture 能给出解析 Jacobian，基线设计所有约束裕度为正；但对 opt2/opt3 的复核暴露了约束与搜索脱钩的问题（§5.4）。')
bullet('数值失败处理：目标中的 DomainError 会被捕获并置为 Inf，优化器会自动减半重试/恢复；本轮实际运行中没有出现 NaN 或发散。')
h2('5.3 目标函数保真度')
para('这是这套系统用于 KMAX 时最薄弱的一环。')
bullet('系统自带的 open mirror 目标：预测排序与原生实测相反，直接优化得到的方案在原生仿真下损失 +45%～+85%（表 2-2）。')
bullet('标定后的代理：R²=0.934，但对 8 个标定点仍有 ±10% 级别的残差；梯度优化器在 26 kA 预算下的 162 次迭代结果（代理 3.03→2.61）'
       '原生验收为 165→180（+9.4%）——代理改进的方向与真实方向不一致。')
bullet('第三轮的新版 L5 复核也显示：标定目标给 opt2 的 2.876 略低于 baseline 的 3.032，给 opt3 的 2.886 与 opt2 几乎相同，'
       '而原生实测在含势垒/加热的工况下 opt3 明显优于 opt2。代理没有建模势垒、加热和多次反弹的能量/粒子输运。')
bullet('原因：轴上的两个标量不足以描述三维场形、漂移与损失锥的耦合；一次反弹的轨道看不到多次反弹的壁损失；log(Rm) 项无界。')
h2('5.4 约束处理与工程可行性')
bullet('L5 的制造约束（间隙、曲率、长度、能量、受力、峰值场、应力）实现完整且带解析 Jacobian，'
       '约束 L-BFGS 与增广拉格朗日均能工作；线性安匝预算也可以作为额外约束行接入。')
bullet('但在“原生在环”的搜索中，如果不再调用 manufacture，采用方案会超出第一轮设定的能量/间隙限值（表 4-4）。'
       '这说明工具约束与原生目标是两套彼此独立的模块，需要使用者自己保持一致性；否则报告里的“可行”只是对某套约束而言。')
bullet('绝对数值的工程意义有限：能量 45 J、间隙 0.015 m、峰值场 0.15 T 都是项目假设；KMAX 网页版物理并不检查它们。')
h2('5.5 可复现性与版本')
bullet('构建：Julia 1.10 系声明 vs 本机 1.12.6，会有版本警告但能加载；预编译 200–610 s（zip 5 更新后重新预编译 610 s）；'
       '预编译工作负载依赖 models/baseline/mirror.toml 与 models/law_core/capability_c_dt_wall_exchange.toml，缺失则加载失败。')
bullet('依赖：vendored 子集 6.65 MB、337 个文件（zip 5 更新后）；离线可 instantiate（本机 depot 仅有 PrecompileTools 1.2.1）。')
bullet('确定性：固定随机种子 + 固定步长（dt=1/120）；同一输入在相同环境下逐次结果可复现；JS 侧在没有浏览器依赖的 Node 下运行。')
bullet('版本漂移：zip 4→5 只有 L5 bridge.jl 改动；其它更新（语义搜索/Stage v51）不影响本项目的 KMAX 结论。'
       '但上游的模型与测试在不断变化，复现时应固定 zip 与提交哈希（本报告使用 zip 5 的源码与 vendored 副本）。')
h2('5.6 语义搜索与全流程（未在 KMAX 上使用）')
para('FusionConcept 的主流程（law_semantic_search.py、run.jl、typed AST、机制库、Stage 5/6/7/10 验证）面向的是“聚变概念与物理机制”的搜索，'
     '而不是给定装置的线圈参数优化。本项目没有为 KMAX 构造语义模型（需要把 KMAX 的磁场、粒子输运、势垒、加热写成 G1/G2/G3 声明与守恒合同，'
     '工作量和不确定性都很大），因此不对语义搜索主流程的性能与可靠性作独立评估。')
para('上游自述（STATUS.md，zip 5）：Stage 10.5/10C 的无过滤 Julia 测试 2417/2417、Python 1/1 通过，'
     'Stage 5.5 通过 15/15、八路烟测 34/34；新增 Limitations.md 明确规定“自造种子/未锚定候选只能用于负例或诊断”，'
     '并对 JET、ITER TBM、C-2W 等缺少公开实测数据的活动登记为 data_insufficient / accepted limitation。'
     '这些都是上游自述，本报告没有独立复算；作为可靠性边界的说明，它们是合理的，但也说明该系统的强项在“有实验锚点的概念评估”，'
     '不是无实验数据的装置参数扫描。')
h2('5.7 综合评分')
table(['维度', '评分', '依据'],
      [['数值正确性（梯度/约束）', 'A', '有限差分 10⁻⁷；解析 Jacobian；跨实现 <0.5%'],
       ['计算性能', 'A−', '单次评估比原生快 1–2 个数量级'],
       ['优化效果（直接用自带目标）', 'D', '原生验收 +45%～+85%，反向'],
       ['优化效果（标定后目标）', 'C−', 'R²=0.93，但梯度优化器输出仍 +9%'],
       ['约束/工程可行性', 'B', '约束框架完整，但与原生搜索脱钩；限值为假设'],
       ['可复现性/可维护性', 'B+', '确定性好；Julia 版本/预编译/依赖模型文件有坑'],
       ['语义搜索主流程（KMAX 未用）', '未评估', '无 KMAX 语义模型；上游自述测试通过'],
       ['端到端用于新装置', 'C', '需要人工构造案例、标定目标并接回原生验收']],
      widths=[5.2, 1.8, 9.2], size=8.6)
caption('表 5-2 系统评估汇总（A 优、D 差；评分为本项目的使用体验，不是官方结论）')
h2('5.8 风险与建议')
bullet('给使用者的建议：不要把 L5 的 open-mirror 目标直接用于新装置；先用 8–16 个候选做“原生仿真标定”，'
       '比较代理排序与实测排序，再决定是否使用伴随优化。')
bullet('对系统的改进建议：在 open-mirror 目标中加入多次反弹/漂移项（例如把轨道步数从 20 提到 80–120、'
       '或直接用漂移代理 + 有界损失锥），并在优化器输出后自动跑高保真验收；把制造约束与用户的目标函数绑定为一个入口，避免脱钩。')
bullet('对本项目：下一步可在 L5 约束下重新做 23 kA 预算的 opt3，得到“工具可行且原生验证”的方案；'
       '或把势垒/加热作为新变量加入 L5 的伴随目标（需要先把势垒与加热的物理进入可微模型）。')

# ==================== 6 ====================
h1('6 结论与后续工作')
para('（1）结论：三轮优化把 KMAX 在 200 eV、装置默认加热工况下的损失从 194.3±21.8 /600 降到 88.0±1.7 /600（−54.7%）；'
     '1500 eV 高温工况从 1158.0±45.9 降到 762.0±13.9（−34.2%）。最终方案 opt3 的线圈几何与 opt2 相同，'
     '差别在电流微调（9634/1092/1181 A）与势垒运行点（Vb=60 V、w=0.10 m）。')
para('（2）系统：FusionConcept L5 是一个数值实现扎实、计算高效的伴随优化框架（梯度 10⁻⁷ 级正确、约束处理完整），'
     '但其自带的 open-mirror 目标与 KMAX 的物理机制不匹配，直接优化会把设计带向更差的方向；'
     '经过标定和原生验收闭环后，才得到可信的改进。本项目的第二轮/第三轮采用方案来自原生在环搜索，而不是系统的梯度优化器。')
para('（3）局限：验收用的是 KMAX 网页版的缩放单位（q/m=1.6e5），不是真实离子；势垒是理想双高斯模型且取到了滑块上限 60 V；'
     'opt2/opt3 超出了第一轮人为设定的 L5 能量/间隙约束；统计误差 3–5%，<3% 的差异不应解读。')
para('（4）后续：在 L5 约束内的 23 kA 版本；把势垒/加热纳入可微目标；多随机种子（≥5）确认小差异；'
     '做“损失 vs 总安匝”的 Pareto 曲线；探索非圆线圈/最小 B 位形（本轮的镜像倾斜是负收益）。')

# ==================== 附录 ====================
h1('附录 A 复现命令')
for line in [
    'julia --project=opt opt/instantiate.jl',
    'julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=80 --amps=26000',
    'julia --project=opt -t 4 opt/run_optimize.jl --free=geometry --iters=80 --amps=26000 --warm=true',
    'node verify/verify.mjs opt2 3 6 600',
    'node verify/verify3.mjs',
    'node verify/longrun.mjs 3300',
    'julia --project=opt -t 4 opt/check_design.jl',
]:
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(1)
    cn_run(p.add_run(line), size=9)
    p.runs[0].font.name = 'Consolas'

h1('附录 B 数据与代码清单')
table(['路径', '内容'],
      [['data/device-opt3.json', '最终方案（opt3）的线圈与运行点'],
       ['data/verify-opt3.json', '第三轮析因验收（8 配置 × 3 种子）'],
       ['data/longrun.csv / longrun-best.json', '第三轮 42 次评估日志与最优参数'],
       ['data/device-opt2.json / verify-opt2.json', '第二轮方案与验收'],
       ['data/sweep.json / grid2–grid7', '第一/二轮扫描数据'],
       ['data/candidates.csv / calibration.csv', '标定集'],
       ['data/new-system-check.txt', '新版 FusionConcept 约束复核输出'],
       ['verify/longrun.mjs / probe7.mjs / verify3.mjs', '第三轮脚本'],
       ['opt/kmax_case.jl / run_optimize.jl / check_design.jl', 'Julia 侧代码'],
       ['tools/fusionconcept/', 'FusionConcept 子集（zip 5）与 VENDOR.md'],
       ['docs/report.md', '文字版总报告（含 §10 第三轮）']],
      widths=[6.2, 9.8], size=8.6)
h1('附录 C 术语')
table(['术语', '含义'],
      [['B_c / B_t', '轴上中心场 / 最大（喉部）场'],
       ['Rm', '镜比 B_t/B_c'],
       ['ΣI', '总安匝（Σ|I_i|）'],
       ['loss /600', '600 个粒子在 6 s 内的累计损失次数（端部+径向）'],
       ['τ', '约束时间 = 1/损失率'],
       ['L5', 'FusionConcept 中负责线圈/轨道伴随优化的子包（src/l5）'],
       ['open mirror', 'L5 的开放式线性磁镜工作负载（experiments.jl）'],
       ['f_lc', '损失锥份额 1−√(1−B_c/B_t)'],
       ['drift_ratio', '轴上 |∇B|/B² 代理的归一化均值']],
      widths=[2.8, 12.2], size=8.6)

# 页码页脚
footer = section.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = footer.add_run()
fld1 = OxmlElement('w:fldChar'); fld1.set(qn('w:fldCharType'), 'begin')
instr = OxmlElement('w:instrText'); instr.set(qn('xml:space'), 'preserve'); instr.text = 'PAGE'
fld2 = OxmlElement('w:fldChar'); fld2.set(qn('w:fldCharType'), 'end')
run._r.append(fld1); run._r.append(instr); run._r.append(fld2)
cn_run(run, size=9, color=(0x66, 0x66, 0x66))

doc.save(OUT)
print('saved', OUT)

# 重新打开验证
d2 = Document(str(OUT))
print('paragraphs:', len(d2.paragraphs), 'tables:', len(d2.tables), 'images:', len(d2.inline_shapes))
for p in d2.paragraphs[:3]:
    print('  ', p.text[:60])
