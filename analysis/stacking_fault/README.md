# 层错能任务：MnIn₂Se₄ 与 Mn₂In₂Se₅（PBE+U, U_eff(Mn)=4 eV, D3-BJ, FM）

## 0. 更正（2026-12-21，用户指出）

* **撤回**此前“Mn₂In₂Se₅ 层错能更低、更容易形成层错”的初步结论。
* 任务二原曲线沿 (1/3, 2/3, 0) 平移：终点 t=1 是 Se 正对 Se 的重叠对位（跨间隙 Se–Se ≈ 3.1–3.2 Å，远短于范德华距离），**不是 P 型界面**，
  该曲线只能叫“朝 Se–Se 重叠方向的滑移能”，**不能当层错能**，也不能说“γ_isf 与 γ_us 相同”。
* 正确方向为 (2/3, 1/3, 0)（R→P 堆垛方向）。旧方向的数据另存并标注为“Se–Se 重叠方向”；t ≤ 0.25 小位移段两方向等价（简谐区），可作层间剪切刚度参考。
* 任务一（ΔE(P−R)）不受影响，数字不变。

## 1. 任务一：ΔE(P−R)（jzzn，已完成）

| 量 | MnIn₂Se₄ | Mn₂In₂Se₅ |
|---|---:|---:|
| E_R（R_stat​ic，eV）| −32.673945 | −45.535428 |
| E_P（P_static，P 弛豫后 CONTCAR 的静态，eV）| −32.567807 | −45.424825 |
| ΔE(P−R) | +106.14 meV/层 | +110.60 meV/层 |
| **ΔE(P−R)/A** | **+118.9 mJ/m²** | **+126.5 mJ/m²** |
| P 弛豫后 a / c (Å) | 4.0639 / 13.9609 | 4.0221 / 17.0999 |
| 面积 A = √3/2·a_P² | 14.373 Å² | 14.063 Å² |

（P-3m1 单层胞沿 c 直接对齐；两材料 P 相 c 较 R 的 c/3 张开 5.65 % / 5.30 %。）

## 2. 任务二：GSFE（正确方向 (2/3, 1/3, 0)）

### 2.1 结构与方法

* 六方 3 层惯用胞（MnIn₂Se₄ 21 原子 / Mn₂In₂Se₅ 27 原子），固定晶胞与面内坐标，只弛豫 z（`ISIF=2`，`Selective dynamics F F T`）。
* 平移：t = 0, 1/8, …, 1 共 9 点，上层（layer1 + layer2）刚体平移 `t·(2/3, 1/3)`，c 轴同步加 `t·[(2/3)a1+(1/3)a2]`（倾斜晶胞，每周期只有一个错排界面）。
* 每点 `NUPDOWN = 15`（MnIn₂Se₄，3 Mn×5）/ `30`（Mn₂In₂Se₅，6 Mn×5）；`MAGMOM` 同；其余：ENCUT 540, PBE, IVDW=12, LDAUU(Mn)=4, ISMEAR=0 σ=0.05, EDIFF=1e-7,
  `IBRION=1, POTIM=0.2, NSW=80, EDIFFG=−0.02, ISYM=0, KPAR=4, ADDGRID=.TRUE., AMIX=0.2, BMIX=0.0001, NELM=300`；k 点 8×8×1（KSPACING 0.038）；16 核/作业。
* γ(t) = [E(t) − E(0)] / A，A 用 R 相面积（√3/2·a_R²：14.373 / 14.063 Å²）；E(0) = R 堆垛 z 弛豫后能量（3 层胞 ≈ 3×E_R，Mn₂In₂Se₅ 已核对）。

### 2.2 终点检查（几何，已做；`01_structures/结构检查.json`）

| 跨间隙最近 Se–Se (Å) | R 堆垛 (t=0) | 任务一 P 弛豫后 | GSFE 正确方向 t=1 | 旧方向 (Se–Se 重叠) t=1 |
|---|---:|---:|---:|---:|
| MnIn₂Se₄ | 3.816 | 3.716 | **3.631** | 3.195 |
| Mn₂In₂Se₅ | 3.723 | 3.745 | **3.538** | 3.106 |

* 正确方向 t=1 的跨间隙 Se–Se 与 P 弛豫后的值一致到 0.09 / 0.21 Å（固定 R 相 c 使其略紧），界面是范德华接触 → 方向正确。
* 旧方向 t=1 的 Se–Se 只有 3.1–3.2 Å（Se 正对 Se 重叠），明显不是 P 界面。
* t=1 倾斜胞 spglib = Cm (8)（固定 c、未弛豫的剪切胞）；界面相对位移 (1/3, 2/3)（旧方向为 (0,0) 直接对齐）。
* **γ(t=1) 判据**：要求 γ(t=1) 接近 ΔE/A（118.9 / 126.5 mJ/m²，固定胞可略高）；若 > 2×ΔE/A 则终点仍不对，停下报告。
  （`04_results/endpoints.json` 自动给出 `ratio_gamma_t1_over_dE_A` 与 `gate_ratio_le_2`。）

### 2.3 结果（正确方向；新作业 6274531–6274548 运行中，完成后填）

| t | 0 | 0.125 | 0.25 | 0.375 | 0.5 | 0.625 | 0.75 | 0.875 | 1.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MnIn₂Se₄ γ (mJ/m²) | 0 | 待 | 待 | 待 | 待 | 待 | 待 | 待 | 待 |
| Mn₂In₂Se₅ γ (mJ/m²) | 0 | 待 | 待 | 待 | 待 | 待 | 待 | 待 | 待 |

* 表（ΔE/A、γ(t=1)、γ_us 及对应 t）由 `脚本/analyze.py` 写 `04_results/table.csv`；逐点 E0、总磁矩、收敛标记在 `04_results/gsfe_curve.csv`。
* 磁矩应 = 15 / 30 μB（NUPDOWN 固定）：`04_results/gsfe_curve.csv` 的 `mag_uB` 列。

### 2.4 旧方向（Se–Se 重叠方向，(1/3, 2/3, 0)）——**不是层错能，仅参考**

* 数据：`03_results/gsfe_se_overlap/`（MnIn₂Se₄ t0–t5、Mn₂In₂Se₅ t0–t6 已收敛，其余未收敛）；
  `04_results/gsfe_curve_se_overlap.csv`、`04_results/gsfe_curves_se_overlap.png`（图标题标明 “Se–Se overlap direction (NOT GSFE)”）。
* t ≤ 0.25 与正确方向等价（简谐区），可作层间剪切刚度参考；t ≥ 0.375 的大位移段终点是 Se 重叠，不作层错能。

## 3. 文件与脚本

* `01_structures/`：R_primitive / R_hex / P_single_layer / **GSFE/**（正确方向 t0–t8）/ `GSFE_se_overlap/`（旧方向 t0–t8）/ `结构检查.json`（含端点 Se–Se 检查）。
* `02_VASP_inputs/`：`task1/`（×6，已跑完）、`gsfe/`（×18，正确方向，新 INCAR）、`gsfe_se_overlap/`（旧方向输入，历史）。
* `脚本/`：`build_structures.py`（建结构 + 端点检查）、`make_inputs.py`（生成 INCAR/KPOINTS/POSCAR/submit.sh）、`pull_results.sh`（拉回 + status.txt）、`analyze.py`（表/曲线/图/端点判据）。
* `03_results/`（从 jzzn 拉回的小文件：OSZICAR/CONTCAR/INCAR/KPOINTS/POSCAR/queue.out/vasp.out + status.txt）、`04_results/`（table.csv、gsfe_curve.csv、gsfe_curve_se_overlap.csv、endpoints.json、task1_energies.json、gsfe_curves.png、gsfe_curves_se_overlap.png）。

## 4. 计算位置与作业

* 全部 VASP 在 **jzzn**（`~/work/stacking_fault/`，cpu192，16 核/作业，VASP 6.4.3，POTCAR Mn_pv+In_d+Se md5 78e733…）；HanHai 已停用（0 作业，旧结果废弃）。
* 任务一作业：R_static / P_relax / P_static（全部完成）；GSFE 正确方向：**6274531–6274548**（2026-12-21 18:18 提交，18 个）。
* 旧方向作业已取消/作废（6274500–6274502、6274225、6273599 等已 scancel）。

## 5. 下一步

1. 等 6274531–6274548 完成 → `bash 脚本/pull_results.sh` → `python3 脚本/analyze.py` → 填 `04_results/table.csv`（ΔE/A、γ(t=1)、γ_us 及 t）。
2. 检查 γ(t=1) 是否 ≤ 2×ΔE/A（`endpoints.json` 的 gate）；若超过，停下报告。
3. 检查每点 mag = 15 / 30 μB 与收敛标记。
4. 更新本 README 的 §2.3 表并提交推送。
