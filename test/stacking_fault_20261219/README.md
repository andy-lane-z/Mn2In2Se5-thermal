# MnIn₂Se₄ / Mn₂In₂Se₅ 的堆垛层错能（PBE+U+D3，FM）

目的：算 R-3m → P-3m1 堆垛的 (1) 相能量差 ΔE(P−R)，(2) 广义层错能曲线 γ(t)（沿 (1/3,2/3,0) 刚性平移），
比较 MnIn₂Se₄ 与 Mn₂In₂Se₅ 哪个更容易形成层错。

> **集群约定（2026-12-20 用户指示）**：**禁止在 HanHai 算**。此前在 HanHai 上提交的作业（658963、658964、658966–658983 等）
> 已全部 `scancel`，HanHai 上产生的部分结果（R 静态能、MnIn₂Se₄ P 弛豫/静态、Mn₂In₂Se₅ P 弛豫片段等）**一律废弃、不入库**。
> 本目录的 `03_results/`、`04_results/` 只由 **jzzn** 重算结果生成（`脚本/pull_results.sh` 的 HOST 已改为 jzzn）。

计算设置（与力常数 / 原弛豫一致，jzzn）：VASP **6.4.3**（`/public/home/wangchao/software/vasp.6.4.3/bin/vasp_std`，
与原弛豫/力常数同一集群），POTCAR = **Mn_pv + In_d + Se**（串联 md5 **78e733daed5d71d1b01cc4ef1ada3bbf**，取自
`~/AutoZT/work/Mn2In2Se5_441/kl-dft-cpu/step1_std_opt/POTCAR`，与原计算逐字节相同），PBE+U（Mn 3d，U_eff = 4 eV，
Dudarev LDAUTYPE=2，LMAXMIX=4）、IVDW=12（D3-BJ）、铁磁（Mn MAGMOM=5，其余 0）、ENCUT=540、EDIFF=1e-7、
原弛豫 k 点密度 0.038（1 层胞 8×8×2；3 层胞 8×8×1）、ISMEAR=0 SIGMA=0.05、PREC=Accurate、LASPH=.TRUE.、
LREAL=.FALSE.、ALGO=Normal、NELM=200、NCORE=4、KPAR=4、**16 核/作业**（jzzn `cpu192`，`--qos=regular`，不写 `--mem`；
aocc 4.1.0 + aocl + openmpi/4.1.5-aocc，`OMPI_MCA_*` 覆盖同原 AutoZT 模板）。
（32 核/cpu192 的提交会一直排队——jzzn 当时 16 个 mix 节点每节点空闲核 <32；16 核可被调度。）

## 1. 结构构建（`脚本/build_structures.py` → `01_structures/`，`结构检查.json`）

起点 = 已弛豫的 R-3m 原胞（`01_structures/<mat>/R_primitive/POSCAR`：
MnIn₂Se₄ 取自 `MnIn2Se4/redo_441/dft/s1_std_opt/CONTCAR`（7 原子），Mn₂In₂Se₅ 取自 `Mn2In2Se5/POSCAR_relaxed`（9 原子））。
用 spglib 标准化的六方惯用胞（3 层，21/27 原子）作 R 相；按 z 方向最大的层间隙（范德华间隙）分出 3 层；
再取最下面一层放进 a₁,a₂,c/3 的 1 层胞得到 **P-3m1 单层堆垛**（层与层沿 c 直接对齐）。
GSFE 用六方 3 层胞：选 layer0/layer1 之间的范德华间隙，把上方两层（layer1、layer2）整体沿 (1/3,2/3,0) 刚性平移 t 倍，
同时 c′ = c + t·[(1/3)a₁+(2/3)a₂]（倾斜胞）：上层原子分数坐标 (x + t(1−z)/3, y + 2t(1−z)/3, z)，下层不变；
t = 0, 1/8, …, 1 共 9 点；所有 POSCAR 带 `Selective dynamics`（F F T，只弛豫 z）。

| 材料 | R-3m 原胞 | 六方 3 层胞 | a (Å) | c (Å) | 范德华间隙 (Å) | 相邻层相对位移 s_AB | P-3m1 单层胞 | 平移方向 |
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
  `<mat>_P_static`（P 弛豫后静态；P_static 的 POSCAR 在 P_relax 收敛后换成其 CONTCAR 再提交）；
* 任务二：`gsfe/<mat>_t0..t8`（21/27 原子倾斜胞，只弛豫 z：ISIF=2、IBRION=2、EDIFFG=−0.02、NSW=80、ISYM=0、KPAR=4）。

jzzn 提交（`submit.sh`，16 核）：当前作业号 **6273462–6273485**（task1: 6273462–6273467；gsfe: 6273468–6273485），
运行目录 `~/work/stacking_fault/`。

## 3. 结果（`04_results/`）

### 3.1 当前状态（2026-12-20 01:29 jzzn 时间）

* jzzn 上 24 个作业已提交：**1 个运行中**（6273462 `Mn2In2Se5_P_relax`，cu39，2 个离子步，E0 −45.2094 eV），其余 23 个排队
  （jzzn 当时 43 个 alloc 节点占满、16 个 mix 节点共 ~298 空闲核但调度只给了 1 个槽；排队作业的 StartTime 估计 >1 天）。
* **任务一、任务二都还没有 jzzn 的最终结果**：`03_results/`、`04_results/` 需在目标作业完成后由
  `bash 脚本/pull_results.sh` → `python3 脚本/analyze.py` 生成（analyze.py 已能容忍未完成点：就绪的才进表/图）。
* **说明**：HanHai 上此前算出的 MnIn₂Se₄ 部分结果（ΔE 暂值 +105.9 meV/层、+118.5 mJ/m²，P 弛豫收敛仍 P-3m1、
  a 4.0654 / c 13.973 Å；Mn₂In₂Se₅ P 弛豫片段等）**按用户「禁止在 HanHai 算」的要求已废弃**，不在本目录出现，也不作为结论；
  jzzn 从初始 P 结构重新弛豫（不继承 HanHai 的 CONTCAR）。
* 需要在 jzzn（或 3090）上等队列/加并发才能出数。若 jzzn 长时间只给 1 个槽：GSFE 单点按 16 核算约 1.5–2.5 h
  （27 原子 × 34 k 点 × 540 eV，~100 s/电子步），18 个点单槽要十几小时；可把剩余作业改投 **3090**（当时 40 空闲核）
  或等 jzzn 放行更多槽（32 核提交需 32 空闲核的节点，jzzn mix 节点当时不满足）。

### 3.2 表（`04_results/table.csv`，算完后自动填）

| 量 | MnIn₂Se₄ | Mn₂In₂Se₅ |
|---|---:|---:|
| ΔE(P−R) (meV/层) | 待 jzzn | 待 jzzn |
| ΔE(P−R) (mJ/m²) | 待 jzzn | 待 jzzn |
| γ_isf (mJ/m²)（终点 t=1 / 局部极小） | 待 GSFE | 待 GSFE |
| γ_us (mJ/m²)（最高点；另给 3 点抛物线细化） | 待 GSFE | 待 GSFE |

定义：γ(t) = [E(t) − E(t=0)] / A，A = √3/2·a_R²（固定 3 层胞面内面积，42 个… 两个材料各用各自的 a_R）；
t=0 为 R 堆垛（z 已弛豫，零参考）；t=1 为界面上下层直接对齐（= P 堆垛）——可与任务一交叉核对：γ(t=1) 应 ≈ ΔE(P−R)/A
（一个 3 层周期里 3 个界面只有 1 个变成 P 型）。

### 3.3 收尾步骤

```
bash 脚本/pull_results.sh        # 从 jzzn 拉 OSZICAR/CONTCAR/OUTCAR.gz/... 到 03_results/
python3 脚本/analyze.py          # 生成 04_results/{table.csv, gsfe_curve.csv, task1_energies.json,
                                 #        task1_checks.json, gsfe_curves.png}
```

* Mn₂In₂Se₅ 的 `P_static`：等 `Mn2In2Se5_P_relax` 收敛（OUTCAR 里 `reached required accuracy`）后，
  `cp task1/Mn2In2Se5_P_relax/CONTCAR task1/Mn2In2Se5_P_static/POSCAR` → `sbatch task1/Mn2In2Se5_P_static/submit.sh`；
  MnIn₂Se₄ 同理。`analyze.py` 只在 `P_static` 的 OSZICAR 存在时才计算该材料 ΔE。

## 4. 文件

```
test/stacking_fault_20261219/
  README.md
  脚本/            build_structures.py, make_inputs.py, pull_results.sh, analyze.py
  01_structures/   <mat>/{R_primitive,R_hex,P_single_layer,GSFE/t_0..t_8}/POSCAR; 结构检查.json
  02_VASP_inputs/  task1/<job>/{INCAR,KPOINTS,POSCAR,submit.sh}; gsfe/<job>/{...}; 输入清单.json
  03_results/      (jzzn 结果; 由 pull_results.sh 生成) task1/<job>/, gsfe/<job>/
  04_results/      (由 analyze.py 生成) table.csv, gsfe_curve.csv, task1_energies.json,
                   task1_checks.json, gsfe_curves.png
```

## 5. 踩坑记录

* **HanHai（已禁用）**：27 原子 GSFE 在 `KPAR=4` + `--mem=20G` 下会 OOM（`oom_kill event`，MaxRSS 20.96 GB）；
  KPAR=1 才能装进 20G，但 16 核下 ~100 s/电子步；32 核或大 mem 请求在 HanHai 会排到次日。
* **jzzn**：32 核提交在 mix 节点（每节点空闲 <32 核）排不上（StartTime >1 天），16 核可调度；
  `--qos=regular`、不写 `--mem`（RealMemory=1，写 mem 会被拒）；`OMPI_MCA_*` 覆盖不能省（该集群 IB 问题）。
* 结构构建细节：spglib 标准化得到的六方胞里层心 = 该层 Mn 的 z；相邻层位移用层内相对高度匹配的 Mn 求差；
  GSFE 平移时上层原子的分数坐标校正为 (x + t(1−z)/3, y + 2t(1−z)/3, z)（因为这些原子都在倾斜胞里、胞矢量 c′ 已含 tΔ0）。

## 6. 进展记录（jzzn，2026-12-21 04:05 jzzn 时间）

### 6.1 发现并修复：R_hex / GSFE POSCAR 的元素顺序 bug

* 现象：GSFE t0（= R 六方 3 层胞）在 jzzn 的 VASP 第一步给出 E0 = −107.26 eV、mag = 27.55 μB；
  而 3×R(原胞) 应为 3×(−45.535) = −136.6 eV、mag = 6×4.99 ≈ 30 μB —— 差 29 eV。
* 原因：`spglib.standardize_cell` 返回的标准胞原子顺序是**逐层交错**的（每层 Mn,Mn,In,In,Se×5），
  而 `build_structures.py` 写 POSCAR 时直接按 `species = Mn In Se` + `counts = 6 6 15` 输出——
  于是 POSCAR 把第 3、4 个原子（实为 In）当成 Mn、第 5、6 个（实为 Se）当成 Mn …，**R_hex 与全部 GSFE 胞的元素指认错位**。
  （P_single_layer 当时已按元素重排，R_primitive 来自原文件，所以任务一不受影响。）
* 修复：`build_structures.py` 里对 spglib 输出按元素顺序 (Mn, In, Se) 重排后再写 POSCAR；重跑后检查全部通过
  （Mn 的 z = 0.032/0.301/0.365/0.635/0.699/0.968 ✓ 与层模型一致；层间位移 (2/3,1/3)、t=1 对位偏差 0.000 Å、
  P 胞 spg 164、Mn–Se 键长 P=R 等均不变）。
* 旧（错结构）的 18 个 GSFE 作业已全部 `scancel` 并在修正后重交：**6273591–6273608**（Mn₂In₂Se₅ t0–t8、MnIn₂Se₄ t0–t8，
  已几乎全部并发运行：cu03/06/10/16/27/48/44/45/46…）；错结构的结果作废、不入库。

### 6.2 任务一（jzzn）

| 项 | MnIn₂Se₄ | Mn₂In₂Se₅ |
|---|---:|---:|
| R_static E0（jzzn，eV）| −32.673945 | −45.535428（均与原 s1_std_opt OSZICAR 一致 ✓）|
| P_static（未弛豫初始 P）E0 | −32.319469 | −45.076799（**不是最终值**，仅参考）|
| P_relax 状态 | **收敛**（17 步，`reached required accuracy`，mag 4.9844）| 运行中（6273462，8 步，E0 −45.3919，初始 −45.0768）|
| P_relax 末行 E0（eV）| −32.523904 | −45.3919（未收敛）|
| P 弛豫后 a / c (Å) | 4.0639 / 13.9609 | （未定）|
| P_static（弛豫后）| 已提交 **6273609**（POSCAR = P_relax/CONTCAR）| 待 P_relax 收敛后提交 |

* **待查**：jzzn 的 MnIn₂Se₄ P_relax 能量 −32.5239 eV 与已废弃的 HanHai 那次（−32.5665 eV）差 43 meV，
  但两者结构几乎相同（a 4.0639 vs 4.0654，c 13.9609 vs 13.9734，原子 z 差 ≤0.0007、mag 都 4.9844）——这不是几何能差；
  HanHai 结果已废弃不用；以 jzzn 的 P_static（6273609）为准，并检查是否不同电子态/SCF 收敛差（若 P_static 与 P_relax 一致，
  则还需确认 P 相的电子基态：可试更稳的 SCF/不同初值对照）。
* 任务一其余：等 Mn₂In₂Se₅ P_relax 收敛 → `cp P_relax/CONTCAR P_static/POSCAR` → 提交 P_static；两材料 R_static 完成后
  `analyze.py` 即可算 ΔE(P−R)。

### 6.3 任务二（jzzn）

* 修正后 18 个 GSFE 作业 6273591–6273608 于 04:04 提交并立即并发运行（jzzn 此时有空槽；与 01:26 晚些时候只给 1 槽不同）。
  `Mn₂In₂Se₅` 的 t0–t8 与 `MnIn₂Se₄` 的 t0–t8 各 9 个；16 核、KPAR=4、ISYM=0、~34 k 点、IBRION=2/EDIFFG=−0.02。
* 上一批（错误结构）曾测出：16 核 KPAR=4 时 ~70 s/电子步（t0 首离子步 86 DAV ≈ 1.7 h）→ 单点 1.5–3 h；现在并发运行，
  全部 18 点预计 2–4 h（取决于 jzzn 是否持续给槽）。
* 算完后：`bash 脚本/pull_results.sh` → `python3 脚本/analyze.py` 生成表/CSV/图；γ(t=1) 与 ΔE(P−R)/A 交叉核对。


### 6.4 进展（2026-12-21 13:55 jzzn 时间）：任务一完成，GSFE 13/18 点收敛

**任务一（jzzn，两材料都完成）**

| 量 | MnIn₂Se₄ | Mn₂In₂Se₅ |
|---|---:|---:|
| E_R（R_static，eV）| −32.673945 | −45.535428 |
| E_P（P_static，P 弛豫后 CONTCAR 的静态，eV）| **−32.567807** | **−45.424825** |
| **ΔE(P−R)** | **+106.14 meV/层** | **+110.60 meV/层** |
| **ΔE(P−R)** | **+118.9 mJ/m²** | **+126.5 mJ/m²** |
| P 弛豫后 a / c (Å) | 4.0639 / 13.9609 | 4.0221 / 17.0999 |
| R vs P 的 c（c/3）变化 | 13.214 → 13.961（+5.65 %）| 16.239 → 17.100（+5.30 %）|
| 面积 A = √3/2·a²（用 a_P） | 14.373 Å² | 14.063 Å² |

* 两材料的 P 相（P-3m1，直接对齐）c 都张开 ~5.5 %，ΔE 接近（Mn₂In₂Se₅ 高 4.5 meV/层）。
* 之前 43 meV 的疑点已解：MnIn₂Se₄ 的 P_relax 最后几步的 SCF 落在较高的电子态（末行 −32.5239）；
  对其弛豫后 CONTCAR 另做静态（P_static，新 SCF 起算）得 −32.567807 eV，与（已废弃的）HanHai 静态 −32.5681 一致到 0.3 meV，
  故以 **P_static** 为准。Mn₂In₂Se₅ 同样用 P_static（−45.424825，P_relax 末行 −45.424556 只差 0.3 meV ✓）。

**任务二（GSFE，部分点已收敛；`04_results/gsfe_curve.csv`、`gsfe_curves.png` 为当前部分结果）**

γ(t)（mJ/m²，γ = [E(t) − E(0)]/A，A 用 a_R 面积：MnIn₂Se₄ 14.373 Å²，Mn₂In₂Se₅ 14.063 Å²）：

| t | 0 | 0.125 | 0.25 | 0.375 | 0.5 | 0.625 | 0.75 | 0.875 | 1.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MnIn₂Se₄ | 0 | 135.3 | 492.8 | 883.6 | 1211.9 | 1466.9 | 重算中 | 重算中 | 重算中 |
| Mn₂In₂Se₅ | 0 | 69.3 | 254.9 | 重启中 | 642.5 | 763.1* | 873.1* | 重启中 | 1275.1* |

（带 * 为 un-converged / 仍在弛豫的当前值；MnIn₂Se₄ t6–t8 因 SCF 不收敛（NELM 200×、`WARNING: grid for Broyden might be to small`、
mag 6.8–11 而非 14.9）已取消并加 `ADDGRID=.TRUE.` + `AMIX=0.2/BMIX=0.0001` 重算（6274226–6274228）；
Mn₂In₂Se₅ t3 卡死（CG 线搜索，10:31 后无输出）→ 从 CONTCAR 用 IBRION=1 续跑（6274224）；
t7 NODE_FAIL（cu27 节点故障）→ 从 CONTCAR 续跑（6274225）；Mn₂In₂Se₅ t5/t6/t8 仍在弛豫（9:50 h，39/17/8 离子步）。）

* **初步结论（待大 t 点补齐确认）**：目前 γ(t) 单调上升、**没有局部极小**；同 t 下 MnIn₂Se₄ 的 γ 约为 Mn₂In₂Se₅ 的 2 倍
  （t=0.25：493 vs 255；t=0.5：1212 vs 642；t=0.625：1467 vs 763）→ **Mn₂In₂Se₅ 层错能更低、更容易形成层错**。
* **注意**：本 GSFE 是「固定 R 相晶胞、只弛豫 z」→ t=1（P 型界面，c 未张开）的 γ 远大于完全弛豫的 ΔE(P−R)/A（~127 mJ/m²）：
  Mn₂In₂Se₅ t=1 当前 ~1275 mJ/m²（对应 c 被压在 R 的 16.24 Å vs 弛豫 P 的 17.10 Å）。所以 γ_isf（终点）与 γ_us 在固定胞口径下可能相等
  （单调升至终点）；若补完 t≥0.75 后仍在升，则 γ_us ≈ γ_isf ≈ γ(t=1)（~1.3 J/m² 量级），需在报告里说明该口径。
* 剩余 ETA：Mn₂In₂Se₅ t5/t6/t8 + MnIn₂Se₄ t6/t7/t8 + 重启的 t3/t7 → 视弛豫步数约 2–4 h；然后重跑 `pull_results.sh` + `analyze.py`。


### 6.5 进展（2026-12-21 16:05 jzzn 时间）：12/18 点收敛，MnIn₂Se₄ t6–t8 SCF 问题再处理

* Mn₂In₂Se₅：t0–t5 **6 点收敛**（t3 续跑 6 步收敛，γ(0.375)=464.5）；t6/t7/t8 运行中（当前未收敛值：0.75→860、0.875→1020、1.0→1163.5 mJ/m²，单调上升）。
* MnIn₂Se₄：t0–t5 **6 点收敛**（γ(0.625)=1466.9）。t6–t8 加 ADDGRID+AMIX/BMIX 重算后仍落到错误磁态（t6 mag 12.97、E0 −81.6；t7 mag 8.97、−73.9；
  应为 mag≈14.97、E0≈−95…−94 量级）——原因是 t→1 时上下层直接对齐、固定 R 相 c 使界面 Se–Se 压到 3.0 Å，电子结构变难；
  改加 **NUPDOWN=15**（固定总磁矩 3×5 μB，压掉低磁态）+ 原 ADDGRID/AMIX/BMIX/IBRION=1 重算（6274406–6274408，t6/t7 已运行，t8 排队）。
* 当前 GSFE 表（`04_results/gsfe_curve.csv`，带 * 为未收敛）：

| t | 0 | 0.125 | 0.25 | 0.375 | 0.5 | 0.625 | 0.75 | 0.875 | 1.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MnIn₂Se₄ | 0 | 135.3 | 492.8 | 883.6 | 1211.9 | 1466.9 | 重算 | 重算 | 重算 |
| Mn₂In₂Se₅ | 0 | 69.3 | 254.9 | 464.5 | 642.5 | 761.8 | 860.0* | 1019.9* | 1163.5* |

* 目前仍**单调上升、无局部极小**；同 t 下 MnIn₂Se₄ 的 γ 约是 Mn₂In₂Se₅ 的 2 倍 → 初步 **Mn₂In₂Se₅ 更容易形成层错**。
* ETA：MnIn₂Se₄ t6–t8（换了 NUPDOWN 需 ~1–2 h）+ Mn₂In₂Se₅ t6–t8 收尾（~1–2 h）→ 之后 pull/analyze 出最终表/图。


### 6.6 进展（2026-12-21 17:50 jzzn 时间）：Mn₂In₂Se₅ t6 收敛；MnIn₂Se₄ t6–t8 的部署 bug 修复后真正开始 NUPDOWN 重算

* Mn₂In₂Se₅：**t6 收敛**（28 步，E0 −135.85120，γ(0.75)=859.3 mJ/m²）；t7/t8 运行中（当前 E0 −135.78620 / −135.70700 → γ≈933.3* / 1023.5*，
  仍在弛豫下降，t8 已从 −135.486 降到 −135.707）。→ Mn₂In₂Se₅ 已收敛 7/9 点（t0–t6）。
* MnIn₂Se₄：已收敛 6/9（t0–t5）。**t6–t8 前两次「重算」其实没有生效**：部署时用了 `rsync -az MnIn2Se4_t6/ MnIn2Se4_t7/ MnIn2Se4_t8/ jzzn:.../gsfe/`
  （多源 + 尾斜杠）→ INCAR 等被写到 `gsfe/` 根目录而不是各作业目录，作业仍用 04:04 的旧 INCAR（IBRION=2、无 ADDGRID/AMIX/NUPDOWN），
  所以结果与首轮完全相同（t6 mag 12.97、t7 mag 8.97）。**已改为逐目录 rsync** 并确认远程 INCAR 含
  `IBRION=1 / ADDGRID=.TRUE. / AMIX=0.2 / BMIX=0.0001 / NUPDOWN=15 / NELM=300`，重交 **6274500–6274502**（17:48 起跑，cu05/cu10/cu29）。
* 当前曲线（* 未收敛）：

| t | 0 | 0.125 | 0.25 | 0.375 | 0.5 | 0.625 | 0.75 | 0.875 | 1.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MnIn₂Se₄ | 0 | 135.3 | 492.8 | 883.6 | 1211.9 | 1466.9 | 重算中 | 重算中 | 重算中 |
| Mn₂In₂Se₅ | 0 | 69.3 | 254.9 | 464.5 | 642.5 | 761.8 | 859.3 | 933.3* | 1023.5* |

* 曲线仍单调上升；同 t 下 MnIn₂Se₄ 的 γ 约是 Mn₂In₂Se₅ 的 1.6–2 倍 → 初步 **Mn₂In₂Se₅ 更容易形成层错**（待 MnIn₂Se₄ t6–t8 与 Mn₂In₂Se₅ t7/t8 收敛确认）。
* ETA：Mn₂In₂Se₅ t7/t8 ~1–2 h；MnIn₂Se₄ t6–t8（NUPDOWN）~1.5–2.5 h → 约 19:00–21:00 出最终表/图。

