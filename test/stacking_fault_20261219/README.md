# MnIn₂Se₄ / Mn₂In₂Se₅ 的堆垛层错能（PBE+U+D3，FM）

目的：算 R-3m → P-3m1 堆垛的 (1) 相能量差 ΔE(P−R)，(2) 广义层错能曲线 γ(t)（沿 (1/3,2/3,0) 刚性平移），
比较 MnIn₂Se₄ 与 Mn₂In₂Se₅ 哪个更容易形成层错。

计算设置（与力常数 / 原弛豫一致）：VASP 6.4.3（HanHai `taskflow/vasp.6.4.3-optcell`，19Mar24 构建，与原 jzzn 同版本），
POTCAR = Mn_pv + In_d + Se（串联 md5 **78e733daed5d71d1b01cc4ef1ada3bbf**，与 jzzn 原弛豫/力常数计算逐字节相同），
PBE+U（Mn 3d，U_eff = 4 eV，Dudarev LDAUTYPE=2，LMAXMIX=4）、IVDW=12（D3-BJ）、铁磁（Mn MAGMOM=5，其余 0）、
ENCUT=540、EDIFF=1e-7、原弛豫 k 点密度 0.038（1 层胞 8×8×2；3 层胞 8×8×1）、ISMEAR=0 SIGMA=0.05、PREC=Accurate、
LASPH=.TRUE.、LREAL=.FALSE.、ALGO=Normal、NELM=200、NCORE=4 KPAR=4、16 核/作业（HanHai CPU-256C256GB）。

## 1. 结构构建（`脚本/build_structures.py` → `01_structures/`，`结构检查.json`）

起点 = 已弛豫的 R-3m 原胞（`01_structures/<mat>/R_primitive/POSCAR`：
MnIn₂Se₄ 取自 `MnIn2Se4/redo_441/dft/s1_std_opt/CONTCAR`（7 原子），Mn₂In₂Se₅ 取自 `Mn2In2Se5/POSCAR_relaxed`（9 原子））。
用 spglib 标准化的六方惯用胞（3 层，21/27 原子）作 R 相；按 z 方向最大的层间隙（范德华间隙）分出 3 层；
再取最下面一层放进 a₁,a₂,c/3 的 1 层胞得到 **P-3m1 单层堆垛**（层与层沿 c 直接对齐）。
GSFE 用六方 3 层胞：选 layer0/layer1 之间的范德华间隙，把上方两层（layer1、layer2）整体沿 (1/3,2/3,0) 刚性平移 t 倍，
同时 c′ = c + t·[(1/3)a₁+(2/3)a₂]（倾斜胞）：上层原子分数坐标 (x + t(1−z)/3, y + 2t(1−z)/3, z)，下层不变；
t = 0, 1/8, …, 1 共 9 点；所有 POSCAR 带 `Selective dynamics`（F F T，只弛豫 z）。

| 材料 | R-3m 原胞 | 六方 3 层胞 | a (Å) | c (Å) | 范德华间隙 (Å) | 相邻层相对位移 s_AB（分数） | P-3m1 单层胞 | 平移方向 |
|---|---|---|---:|---:|---:|---|---|---|
| MnIn₂Se₄ | 7 原子，spg 166 | 21 原子，spg 166 | 4.0739 | 39.6423 | 3.005 | (2/3, 1/3) | 7 原子，spg 164 (P-3m1) | (1/3, 2/3, 0) |
| Mn₂In₂Se₅ | 9 原子，spg 166 | 27 原子，spg 166 | 4.0297 | 48.7158 | 2.907 | (2/3, 1/3) | 9 原子，spg 164 (P-3m1) | (1/3, 2/3, 0) |

检查（`结构检查.json`）：

* 三层的相邻层相对位移都为 (2/3,1/3)（ABC 堆垛 ✓）；
* P-3m1 单层胞的 Mn–Se 最近邻键长与 R 相完全一致（MnIn₂Se₄ 6×2.7084 Å；Mn₂In₂Se₅ 3×2.6768 + 3×2.8006 Å），
  说明单层几何没有畸变；
* **平移方向检查**：沿 (1/3,2/3,0) 平移到 t=1 时，界面上层（layer1）与下层（layer0）的面内对位最大偏差 = **0.000 Å**
  （7/7 与 9/9 个原子逐一匹配）→ 与 P-3m1 的直接对齐一致 ✓，不需要改用 (2/3,1/3,0)。

## 2. VASP 输入（`02_VASP_inputs/`，`脚本/make_inputs.py`）

* 任务一：`task1/<mat>_R_static`（R 原胞静态）、`<mat>_P_relax`（P-3m1 单层全弛豫 ISIF=3，IBRION=2，EDIFFG=−0.01，NSW=100）、
  `<mat>_P_static`（P 弛豫后静态）；
* 任务二：`gsfe/<mat>_t0..t8`（21/27 原子倾斜胞，只弛豫 z：ISIF=2、IBRION=2、EDIFFG=−0.02、NSW=80、ISYM=0）。

实际在 HanHai 提交（`submit.sh` 里 `--ntasks=16 --mem=20G`，`~/work/stacking_fault/`；32 核/30G 的作业曾提交但排队，
16 核可立即调度，故统一用 16 核）。

## 3. 结果（`04_results/`）

### 3.1 任务一：R 相与 P 相能量差

两材料 R 原胞静态能 E0 与**原弛豫 s1_std_opt 的 OSZICAR 末行完全一致**（MnIn₂Se₄ −32.673945 eV；
Mn₂In₂Se₅ −45.535428 eV），说明 POTCAR / ENCUT / k 网格 / U / D3 / 磁矩设置与原计算完全对齐 ✓。

| 量 | MnIn₂Se₄ | Mn₂In₂Se₅ |
|---|---:|---:|
| E_R (static, R 原胞, eV) | −32.673945 | −45.535428 |
| E_P (static, P 弛豫后, eV) | **−32.568089** | 待跑（见下）|
| P 弛豫末行 E0 (eV) | −32.566474 | −45.414870（未收敛，仍在弛豫）|
| **ΔE = E_P − E_R (meV/层)** | **+105.86** | **+120.6（暂定）** |
| **ΔE (mJ/m²)**（面积 = √3/2·a²，a 取各相弛豫值） | **+118.5**（a_P=4.0654 Å，A=14.315 Å²）| **+138.6（暂定）**（a_P=4.0117 Å，A=13.94 Å²）|
| R: a / c (Å) | 4.0739 / 39.6423 (c/3=13.2141) | 4.0297 / 48.7158 (c/3=16.2386) |
| P (弛豫后): a / c (Å) | 4.0654 / 13.9734 | 4.0117 / 17.081（未定）|
| 弛豫后空间群（spglib）| P-3m1 (164) ✓ | P-3m1（待确认）|
| P 弛豫末态力 / 压力 | max|F| 0.0096 eV/Å，0.22 kB（收敛 ✓）| 0.150 eV/Å，0.25 kB（未收敛）|

* **MnIn₂Se₄ 已完成**：P-3m1 单层全弛豫（ISIF=3，13 个离子步，341 s）收敛，空间群仍为 P-3m1；
  a 略缩（−0.21 %），层厚 c 由 13.214 → 13.973 Å（+5.7 %，直接对齐使 Se–Se 面排斥，c 张开）；
  ΔE(P−R) = **+105.9 meV/层 = +118.5 mJ/m²**（R 相更稳定）。
* **Mn₂In₂Se₅ 尚未最终完成**：第一次 P 弛豫（IBRION=2，POTIM=0.5，ISYM=2）到第 9 个离子步时能量突然出现
  −46.094 eV（比 R 还低 0.56 eV、dE=−0.72 eV），紧接着电子步停滞（OUTCAR 停在 `occupancies and eigenvectors`，
  6 min 无输出）——判定为该步 SCF/占据异常（数值问题，不是物理），已 `scancel` 并把该步 CONTCAR、OUTCAR、OSZICAR
  存档在 HanHai `~/work/stacking_fault/task1/Mn2In2Se5_P_relax/prev/`。从该结构用 IBRION=1、POTIM=0.2 重启（作业 658963），
  得到正常能量 −45.4034 → −45.4149 eV（4 步，力 0.150 eV/Å，压力 0.25 kB），仍在弛豫；当前 a=4.0117、c=17.081 Å。
  **收尾步骤**：等 658963 收敛（`reached required accuracy`）→ `cp P_relax/CONTCAR task1/Mn2In2Se5_P_static/POSCAR` →
  `sbatch task1/Mn2In2Se5_P_static/submit.sh` → `bash 脚本/pull_results.sh` → `python3 脚本/analyze.py`，
  `04_results/table.csv` 自动出现 Mn₂In₂Se₅ 行（当前 `04_results/task1_energies.json` 里 Mn₂In₂Se₅ 的 `P_static_E0_eV`
  是**未弛豫 P** 的 −45.076799，仅作参考已改名到 `03_results/task1/Mn2In2Se5_P_static_unrelaxed_initial/`，不作最终值）。

**初步判断**：仅看 ΔE(P−R)，MnIn₂Se₄（+105.9 meV/层，118.5 mJ/m²）略低于 Mn₂In₂Se₅（暂定 +120.6 meV/层，
138.6 mJ/m²）→ 单从 R→P 堆垛代价看 MnIn₂Se₄ 稍容易；最终「哪个更容易形成层错」要用任务二的 γ_us（动力学势垒）与
γ_isf（层错能）判断，见 §3.2 状态。

### 3.2 任务二：广义层错能曲线（已建结构/提交，未算完）

* 18 个点（每材料 t = 0, 1/8, …, 1）结构、输入已就绪：`01_structures/<mat>/GSFE/t_0..t_8/POSCAR`（Selective dynamics F F T）、
  `02_VASP_inputs/gsfe/<mat>_t<k>/`；提交在 HanHai `~/work/stacking_fault/gsfe/`，作业号 **658966–658983**
  （16 核、`--mem=20G`、KPAR=1、ISYM=0、~34 k 点、ENCUT 540、EDIFF=1e-7、IBRION=2、EDIFFG=−0.02、NSW=80）。
* 截至本记录（2026-12-20 19:07 HanHai 时间）：Mn₂In₂Se₅ 的 t0–t3 运行中（658966–658969，19:03 起），其余 14 个排队
  （调度器给的预计开始时间 2026-12-21 07:41；HanHai 当时 197 pending / 227 running，`Priority` 排队）。
* **速度实测**：27 原子 × 34 k 点 × 540 eV、16 核 KPAR=1 时约 **100 s 一个电子步**（首个离子步 ~30 步 → ~50 min），
  单个 GSFE 点估计 1.5–2.5 h；要快需 KPAR=4（内存 >20 GB，`--mem` 30–45G）或 32–64 核（32 核 / 30G 的作业在
  当时队列里排队约 1.7 h 才轮到，45G 排到次日）。**故 γ(t)、γ_isf、γ_us 本轮未算完**。
* 收尾步骤（算完后）：`bash 脚本/pull_results.sh` → `python3 脚本/analyze.py`：会写出 `04_results/gsfe_curve.csv`
  （每点 E0、E−E0、γ、平移量 Å）与 `04_results/gsfe_curves.png`，并在 `04_results/table.csv` 给出 γ_isf（终点/局部极小）
  与 γ_us（最高点；另给 3 点抛物线细化值）。γ(t) 定义：γ = (E(t) − E(t=0)) / A，A = √3/2·a_R²（固定 3 层胞面内面积），
  t=0 为 R 堆垛（z 已弛豫，作零参考）；t=1 为界面上层与下层直接对齐（= P 堆垛），可与 ΔE(P−R) 交叉核对：
  γ(t=1) 应 ≈ ΔE(P−R)/A（一个周期 3 个界面里只有 1 个变为 P 型）。
* 已知检查（见 §1）：t=1 时界面上层与下层对位偏差 0.000 Å；t=0 与 R 六方胞一致；18 个胞的平移方向均为 (1/3,2/3,0) ✓。

### 3.3 当前交付状态

| 交付物 | 状态 |
|---|---|
| 结构文件（R、P、GSFE 9 点，每材料）| ✓ `01_structures/` |
| OSZICAR 末行能量 | 任务一：R 静态 ×2、P 静态 ×1（MnIn₂Se₄）、P 弛豫轨迹 ×2（Mn₂In₂Se₅ 未收敛）；GSFE 未完成 |
| 表：ΔE(P−R)、γ_isf、γ_us | ΔE：MnIn₂Se₄ 完成、Mn₂In₂Se₅ 暂定；γ_isf/γ_us 待 GSFE |
| GSFE CSV + 图 | 脚本就绪；数据待算（`gsfe_curve.csv` 现仅表头）|

### 3.4 队列/环境备注

* HanHai 作业：任务一 658846–658869 多次改 mem/核数（100G→30G→20G）与 GSFE KPAR 调整（KPAR=4 在 27 原子上 20G 会 OOM：
  `oom_kill event`，MaxRSS 20.96 GB；KPAR=1+20G 可跑）；GSFE 最终 658966–658983；Mn₂In₂Se₅ P 弛豫重启 658963；
  MnIn₂Se₄ P 静态 658964 已完成。
* jzzn 上先提交的 32 核/G 太大作业已 `scancel`（未在 jzzn 跑任何结果；POTCAR md5 与 HanHai 相同）。
* 脚本 `脚本/pull_results.sh` 会把运行中作业的 OUTCAR 也一起拉（gzip 会报 `file size changed`，无害）；analyze.py 已能容忍未完成点。

## 4. 文件

```
test/stacking_fault_20261219/
  README.md
  脚本/            build_structures.py, make_inputs.py, pull_results.sh, analyze.py
  01_structures/   <mat>/{R_primitive,R_hex,P_single_layer,GSFE/t_0..t_8}/POSCAR; 结构检查.json
  02_VASP_inputs/  task1/<job>/{INCAR,KPOINTS,POSCAR,submit.sh}; gsfe/<job>/{...}; 输入清单.json
  03_results/      task1/<job>/, gsfe/<job>/  (OSZICAR, OUTCAR.gz, CONTCAR, INCAR, KPOINTS, POSCAR, queue.out, vasp.out)
  04_results/      table.csv, gsfe_curve.csv, task1_energies.json, task1_checks.json, gsfe_curves.png
```
