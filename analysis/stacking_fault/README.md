# 层错能任务：MnIn₂Se₄ 与 Mn₂In₂Se₅（PBE+U, U_eff(Mn)=4 eV, D3-BJ, FM）

## 0. 更正（2026-12-21，用户指出）

* **撤回**此前“Mn₂In₂Se₅ 层错能更低、更容易形成层错”的初步结论。
* 任务二原曲线沿 (1/3, 2/3, 0) 平移：终点 t=1 是 Se 正对 Se 的重叠对位（跨间隙 Se–Se ≈ 3.1–3.2 Å，远短于范德华距离），**不是 P 型界面**，
  该曲线只能叫“朝 Se–Se 重叠方向的滑移能”，**不能当层错能**，也不能说“γ_isf 与 γ_us 相同”。
* 正确方向为 (2/3, 1/3, 0)（R→P 堆垛方向）。旧方向的数据另存并标注为“Se–Se 重叠方向”。t ≤ 0.25 小位移段**只在二阶（谐波项）上两方向等价**，三阶项方向相反（此前写“等价（简谐区）”说过头了，已更正）。
* **2026-12-21 晚：构型 bug（用户声子 FC2 交叉检验发现）——见 §0.1。现在这一批 GSF（6274531–6274548）的结果作废，不再解读。**
* 任务一（ΔE(P−R)）不受影响，数字不变。

## 0.1 构型 bug：GSFE 建胞的位移写法错了（2026-12-21 晚，用户声子 FC2 交叉检验后确认）

* 用户用 test/MnIn2Se4/fc2_442_phonon/fc2.hdf5（同泛函 PBE-D3/U=4/FM，C44 与 DFT 弹性常数只差 1.5%）算刚性层相对滑移：
  k = 0.1255 eV/Å² 每胞；谐波预期 γ(t=0.125, u=0.294 Å) ≈ **6 mJ/m²**（5.4 meV/胞，不弛豫上限）。
  实测 γ(0.125) = 92（新方向）/ 135（旧方向）→ **大 15–22 倍**；若“错排界面 + 层内多一个剪切界面”，FC2 给 117 mJ/m² ≈ 实测均值 114 → 指向建胞问题，不是物理。
* **本地检查结果（对 t0/t1 初始 POSCAR）**：
  - (a) c 的倾斜**是对的**：MnIn₂Se₄ t=0.125 的 c1−c0 = (0.2546, 0.1470, 0) = 0.125·s（s = (2/3)a₁+(1/3)a₂ = (2.037, 1.176) Å）；Mn₂In₂Se₅ 同（(0.2519, 0.1454) = 0.125·s）。
  - (b) **平移的不是整层**：MnIn₂Se₄ 21 原子中 14 个（layer1+layer2）刚体平移了满额 t·s = 0.294 Å，
    **7 个原子（layer0，z=0.205–0.462，Mn 在 z=1/3 的那一层）只移动了 0.060–0.136 Å 且随 z 递增（∝ z）→ 该层被层内剪切**；
    Mn₂In₂Se₅ 同型（18 个原子 0.291 Å；9 个原子 0.057–0.137 Å）。两个方向（GSFE / GSFE_se_overlap）位移比例完全相同。
  - **主因（用户 3 周期叠胞检查发现）：跨胞边界的那一层（Mn 在 z=0）被从 Mn 面劈开**：胞内 z=0–0.129 的上半层平移了 t·s，
    但它的下半层在 c 倾斜后的周期像位移为 0 → 在 dZ = 1.343 Å（Se–Mn 面间距）处出现 0.294 Å 的跳变。
    **单胞内检查看不出这个跳变（单胞检查的盲区）**；上面的 (b) 只看到 layer0 剪切这一层次要项。
  - FC2 谐波拆分（t=0.125，不弛豫）：正确单个 vdW 层错 **6.0 mJ/m²**；只有 layer0 剪切、无劈裂 12.6；
    旧 builder 实际构型（含 Mn 面劈裂）**117.9 mJ/m²**；本地实测 92 / 135（均值 114）→ **约 90% 的能量来自 Mn 面劈裂**。
  - 写法说明：pos_t = pos_h + t(1−z)·D0 写在倾斜胞的分数坐标里，上层为刚体平移、layer0 被剪切；原 builder 的“t=1 对位检查”查的是目标几何 pos_h+D0 而非写出的 pos_t，所以漏检。
* **正确的建胞方法**（124 / 215 都按这个重建；用户已写好 gsf_tools: build_gsf.py / check_gsf.py——本机暂未收到 zip，见 §0.2）：
  1. 先把原点移到某个 vdW 层隙的中点（所有原子沿 c 平移再 wrap），保证没有层跨胞边界；
  2. 选胞内另一个层隙 z_gap，把 z > z_gap 的**整层**原子在**笛卡尔**坐标里刚体平移 t·s（s = (2/3)a₁+(1/3)a₂，R→P 方向）；
  3. 同时把 c 改成 c + t·s（每胞只有一个层错）；弛豫设置不变（所有原子 F F T，ISIF=2）；
  4. 新原点重算 t=0，E0 应在 −98.0161 eV 的 ±1 meV 内。
* **跨周期检查（必须做，不能只看单胞）**：叠 3 个周期逐原子比较，要求：
  - 每个周期只有 1 个跳变，大小 = |t·s|，且位于 vdW 隙 dZ 处（MnIn₂Se₄ 3.005 Å、Mn₂In₂Se₅ 2.903 Å）；
  - 层内 dZ 处不能有跳变；
  - t=1 时跨隙最近 Se–Se 保持交错（约 3.6–3.8 Å），不能出现约 3.0 Å 的 Se 叠 Se。
  - 检查输出写进 README（§0.2）。
* **验收**（先验收再跑整条路径）：
  - 新 t=0（LWAVE=.TRUE. 存 WAVECAR）：E0 应在 **−98.0161 eV ± 1 meV**；
  - t=0.125 刚性单点（NSW=0，ISTART=1 从 t=0 的 WAVECAR 起算）：MnIn₂Se₄ ΔE 应 **4–8 meV/胞**（FC2 谐波值 5.4）；Mn₂In₂Se₅ 无同源 FC2、C44 相近，应在同一量级（≤ 15 mJ/m²）；通过才提交完整路径；
  - 弛豫后 γ(0.125) 应 **≤ 6 mJ/m²**（124）；
  - γ(1) 应接近任务一 ΔE(P−R)（119 / 127 mJ/m²，xy 固定会略高）；
  - 任一条不满足先停下报告。
* 撤回：此前“t1 与旧方向差 35 meV 来自电子态/设置”的说法作废——同一构型换设置只差 3.5 meV（t0：−98.019595 vs −98.016064）；
  35 meV 来自**方向与带 bug 的构型**。面积 bug 的修正 e96acda 保留。
* 不受影响：任务一 ΔE(P−R)（两堆垛各自完全弛豫；MnIn₂Se₄ 119、Mn₂In₂Se₅ 127 mJ/m²）与“两者层错能相当、不能说 215 层错更多”的结论。

## 0.2 重建与跨周期检查（2026-12-21 21:00）

* **gsf_tools.zip 未到本机**（搜过 ~/Downloads、~/.dsh/.dsh-drops、~/.dsh/attachments、workspace、/tmp、/mnt/e/tf_data 两轮均无；请再发一次或给路径）。
  先用自写的 `脚本/build_gsf.py` + `脚本/check_gsf.py`（纯 numpy，按你给的算法与判据实现）；zip 到了立刻再用你的 check_gsf.py 复检。
* **旧目录全部改名保留（不删）为 `*_INVALID_boundary_split`**：jzzn 上 `gsfe_INVALID_boundary_split`（作废的 6274531–6274548 批）、
  `gsfe_se_overlap_INVALID_boundary_split`；repo 里 `01_structures/<mat>/GSFE_INVALID_boundary_split`（作废正确方向构型）、
  `GSFE_se_overlap_INVALID_boundary_split`、`02_VASP_inputs/gsfe_se_overlap_INVALID_boundary_split`、`03_results/gsfe_INVALID_boundary_split`、
  `03_results/gsfe_se_overlap_INVALID_boundary_split`、`04_results_INVALID_boundary_split`（旧曲线/表/图）；`analyze.py` 只读新的 `03_results/gsfe`。
* build_gsf：原点移到某 vdW 隙中点（124: 6.607 Å；215: 8.119 Å）→ 选胞内另一间隙（124: 13.214 Å；215: 16.239 Å）→
  z > z_gap 的**整层**原子笛卡尔平移 t·s（124: 14/21 原子；215: 18/27）→ c → c + t·s；输出已含 F F T。
* **跨周期检查**（叠 3 周期逐原子；输出 `01_structures/GSF_cross_period_check.txt`）：**18/18 PASS**
  - t > 0：每 3 周期 3 个跳变（每周期 1 个），每个 = |t·s|，位于 vdW 隙 dZ（124: 3.005 Å；215: 2.907 Å —— 你的脚本给 215 2.903 Å，差 0.004 属 z 舍入）；
  - t = 0：0 个跳变；层内 dZ 无跳变；
  - t = 1：跨隙最近 Se–Se = **3.816 Å**（124）/ **3.723 Å**（215），保持交错（旧构型 3.1–3.2 Å 叠 Se）。
  - 旧（作废）构型用同一 check：t_1 出现 9 个跳变、含 dZ = 1.343 Å（Se–Mn 面）0.294 Å 跳变 → FAIL，与用户诊断一致。
* 下一步：jzzn 验收（新 t0 + LWAVE=.TRUE. → E0 须 −98.0161 ± 1 meV；t=0.125 刚性单点 NSW=0/ISTART=1 → 124 ΔE 4–8 meV、215 ≤ 15 mJ/m²；通过才提交完整路径）。

## 0.3 验收补充（2026-12-21 22:40）

* **124 的 t0 通过**：E0 = −98.016064 eV（与旧值精确到 6 位小数相同）。已确认跑的是**移过原点的 POSCAR**：新 t0 第一个 Mn 的 z = 0.833333（R_hex 为 0.0），
  原点平移正好是 c/6 = 6.60704 Å（z_mid 6.6070 Å）；若 NGZ 能被 6 整除，FFT 网格平移完全等价 → E0 相同合理；以 CONTCAR 为参考的 check_gsf 仍会拦住任何构型问题。
* **215 的 t0：不杀、不改 AMIX/BMIX**（收敛能量与混合参数无关；当前 DAV 能量 −127.2595 vs 旧默认混合收敛值 −127.2621，差 2.4 meV，在正确态上）。
  Stage 0 等待上限延长到 **jzzn 03:00**（覆盖 NELM=300 最坏情况）；**新增门禁**：t0 必须 `reached required accuracy` 且最后一个离子步 DAV 数 < NELM(300)，撞 NELM 就停并报告、不使用该结果。
* **Stage 3：16 个点都从同一材料 t0 的 WAVECAR 起算**（`ISTART=1`，同刚性单点做法；只改起点不改收敛后能量）；其余 INCAR 不变。
* **analyze 检查每点 SCF**：最后离子步 DAV < NELM 且 `reached required accuracy` → `gsfe_curve.csv` 新增列 `scf_dav_last` / `scf_ok`；
  `scf_ok=false` 的点**不计入 γ_us / γ(1)**，并在 `table.csv` 的 `scf_invalid_t` 列出。

## 0.4 验收进展（2026-12-22 00:45 jzzn 时间）

* 新 t0 两个都收敛（`reached required accuracy`，末离子步 DAV = 10 / 11 < NELM=300）：
  - MnIn₂Se₄：E0 = **−98.016064 eV**（与参考差 **0.00 meV** ✓ ≤3 meV）
  - Mn₂In₂Se₅：E0 = **−136.60281 eV**（记录；比旧默认混合批 −136.60661 高 3.8 meV，与 124 的 INCAR 差 3.5 meV 同量级）
* 刚性 t=0.125（从 t0 CONTCAR 重建、check_gsf 对 CONTCAR PASS）：
  - MnIn₂Se₄：E0 = −98.011757 → **ΔE = +4.307 meV/胞 → γ = 4.80 mJ/m²**（门禁 4–8 meV ✓；FC2 谐波 5.4 meV / 6.0 mJ/m² ✓）
  - Mn₂In₂Se₅：刚性单点 6275130 仍在跑（1:00 h / DAV 46，线性混合慢）→ 流水线 rigid 等待 60 min 超时停下（**不是门禁失败**）；已用 `脚本/resume_stage3.py` 继续等。
* 门禁通过后自动提交 t1..t8（16 个，`ISTART=1` from t0 WAVECAR）→ 等收敛 → pull + analyze。

## 0.5 124 刚性验收通过 + 流程按材料拆开（2026-12-22 01:05 jzzn 时间）

* **124 刚性 t=0.125 验收通过**：ΔE = **4.307 meV/胞**，γ = **4.80 mJ/m²**；比 FC2 谐波预期（5.4 meV / 6.0 mJ/m²）**低约 20%**，方向合理——
  (2/3,1/3) 方向的三阶项为负（此前错误构型里新方向 92 < 旧方向 135 也印证）。**建胞方法确认有效**（旧构型 92–135 mJ/m²）。
* **流程按材料拆开**（用户指示）：124 门禁已过 → 立即提交 124 的 t1–t8（8 个，`ISTART=1` from 124 t0 WAVECAR；**6275267–6275275**）；
  215 的门禁仍等刚性 6275130 完成并满足 **γ ≤ 15 mJ/m²** 后才提交其 t1–t8（`resume_stage3.py` 已改成按材料分别判门禁、分别提交）。
* **124 自洽检查**：弛豫后的 γ(0.125) 应 **≤ 4.80 mJ/m²**（刚性值；`analyze.py` 判据 `relaxed_le_rigid`，容差 0.2 mJ/m²）；不满足会在 `table.csv`/`consistency.json` 标 False 并报告。
* 215 慢就让它跑，不改混合参数（AMIX 0.2/BMIX 0.0001）。

## 0.6 作业号 → 目录 核对（jzzn 01:13，`squeue -o "%i %j %Z"`）

| 124 的 t | 作业号 | 工作目录（`~/work/stacking_fault/` 下）| 01:13 状态 |
|---|---:|---|---|
| t1 | 6275267 | `gsfe/MnIn2Se4_t1` | RUNNING（01:03 起）|
| t2 | 6275268 | `gsfe/MnIn2Se4_t2` | RUNNING |
| t3 | 6275269 | `gsfe/MnIn2Se4_t3` | RUNNING |
| t4 | 6275270 | `gsfe/MnIn2Se4_t4` | PD（Priority，未开始）|
| t5 | 6275271 | `gsfe/MnIn2Se4_t5` | PD |
| t6 | 6275272 | `gsfe/MnIn2Se4_t6` | PD |
| t7 | 6275274 | `gsfe/MnIn2Se4_t7` | PD |
| t8 | 6275275 | `gsfe/MnIn2Se4_t8` | PD |

* **每个目录只对应一个作业** ✓（8 个作业 ↔ 8 个目录，一一对应；无重复提交，无需 scancel/清目录）。
* 此前报告把 6275267–6275275 直接当 t1–t8 是编号笔误：实际 **t7 = 6275274**；**6275273 属另一条工作线的 `nep-sp` 作业**（`work/al-cages/active_learning/step1_calibration`），不属本任务。
* 以后由脚本在 sbatch 后立刻记 `JOBMAP t=<k> job=<id> dir=<绝对路径>`（并用 `squeue -o '%i %j %Z'` 回核）进 `run_log.txt`，不再手工整理；同时 `submit_mat` 加了防重复提交守卫（目录已有输出/队列里已有该目录作业则跳过）。

## 0.7 进展（2026-12-22 02:50 jzzn 时间）：215 刚性门禁通过；124 t1 收敛

* **215 刚性 t=0.125 门禁 PASS**：E0(rigid) = −136.59681 → ΔE = **+6.00 meV/胞** → γ = **6.84 mJ/m²**（≤ 15 ✓）；
  215 t1–t8 于 10:14 提交（`ISTART=1`，WAVECAR 从 215 t0 = 1743251328 B）：
  t1=6275407、t2=6275409、t3=6275410、t4=6275411、t5=6275412、t6=6275413、t7=6275414、t8=6275415。
  已用 `squeue -o '%i %j %Z'` 核对：每个目录只对应一个作业 ✓（6275408 不是本任务的作业）。
* **124 t1 已收敛**：E0 = −98.011748 → ΔE = +4.316 meV/胞 → **γ(0.125) = 4.81 mJ/m²**；
  与刚性值 4.80 比 **+0.01 mJ/m²（0.009 meV/胞）**——`relaxed_le_rigid`（容差 0.2）为 True；physically 两者基本相等（t=0.125 的 z 弛豫本来几乎不降能）。
* 124 t2–t7 运行中（t2 当前 γ(0.25)≈14.36 未收敛 → `scf_ok=0`，表里标 `scf_invalid_t=[0.25]`）；124 t8 与 215 t1–t8 排队；
  当前 16 点中 converged 1、running 6、pending 9。磁矩全部 15.0000 / 30.0000 μB ✓。

## 0.8 进展 + 异常（2026-12-22 05:00 jzzn 时间）

* **124 已收敛 6 点（t1,t2,t4,t5,t6,t7；conv=1，SCF 均 EDIFF reached，mag 15.0000 ✓）**，但 **γ(t) 表面异常**：

| t | E0 (eV) | ΔE vs t0 (meV) | γ (mJ/m²) | 状态 |
|---|---:|---:|---:|---|
| 0 | −98.016064 | 0 | 0 | ✓ |
| 0.125 | −98.011748 | 4.316 | 4.81 | ✓ |
| 0.25 | −98.003255 | 12.809 | 14.28 | ✓ |
| 0.375 | −95.717240 | +2.3 eV | (invalid) | ✗ **SCF 未收敛（NELM 撞线，322 DAV；E0 高 2.3 eV）→ 需重算** |
| 0.5 | −97.995079 | 20.985 | 23.39 | ✓ |
| 0.625 | −98.000378 | 15.686 | 17.49 | ✓ |
| 0.75 | −98.010304 | 5.760 | 6.42 | ✓ |
| 0.875 | −98.020604 | **−4.540** | **−5.06** | ✓（低于 t0！）|
| 1.0 | 运行中（DAV 174, F=0）| | | |

* **异常**：t4→t7 的 γ 非单调下降、t7（t=0.875）比 R 堆垛(t0) 还低 4.5 meV（γ 负）。已核查：几何正常（vdW 隙 3.004–3.007 Å、跨隙 Se–Se 3.63–3.82 Å、最近 In–Se 键 2.52 Å），SCF 收敛（EDIFF reached）+ reached accuracy + mag 15.0000。
  疑似不是数值问题（待与用户确认是否物理/约束口径问题，例如固定 c + 只弛豫 z 的路径上 γ 的形状、或参考态选取）。
* 215：t1–t8 排队中（Pending）；t0 已收敛（E0 −136.60281, mag 30.0000）。

## 0.9 重要更正（2026-12-22，用户）：任务一的 P 是遮挡堆垛、不是层错

* **P 堆垛是 Se 叠 Se 遮挡（occlusion）构型，不是层错**。核对（`脚本/check_occlusion_rprime.py`）：
  - 层内原子序列与 R 相同：124 自下而上 = **Se_A In_C Se_C Mn_A Se_B In_B Se_A**；顶/底外层 Se 都在 Mn 正上/下方（与 Mn 同面内位）；
  - **P（s=0，层中心对齐）跨隙 Se 面内偏移 = 0.000 Å → 外层 Se 正对（Se-on-Se 遮挡）**；R 跨隙 Se 偏移 = 2.352 / 2.327 Å（交错）；vdW 隙 3.005 / 2.907 Å 相同。
  - ⇒ **ΔE(P−R) = +119 / +127 mJ/m² 是遮挡界面的能量，不是层错能**。**撤回**「ΔE(P−R) ≈ 层错能、两者相当 ⇒ 215 不更容易出层错」的推论；不再把 119/127 当层错能引用。
    **真正的层错能 = GSF 的 γ(1)**（t=1 的另一种交错对位，局部相当于反向 R），要等 215 的曲线出来再比较。
* **GSF 曲线形状确认（用户）**：t=0.5 时上层 Se 落在下层两 Se 之间的桥位（最近距离 2.35→2.04 Å），是鞍点，**γ_us ≈ 23 mJ/m²**；
  过 t=0.5 后下降，t=1 落到另一交错位；**γ(0.875) < 0** 表示 t=1 那种界面在 PBE+U+D3 下比 R 界面低；GSF 设置不改。
  （若 124 层错能接近零甚至为负 → 124 很容易出层错，与 XRD（124 沿 c 相干长度 30–40 nm，215 70–180 nm）一致；但这对「215 面外热导更低」不利。）
* **t3**：撞 NELM 的作业 6275269 已 scancel，目录改名 `MnIn2Se4_t3_INVALID_NELM` 保留；新目录 `MnIn2Se4_t3` 用 **t2 的 WAVECAR** 起算（ISTART=1，INCAR 不变）。
  注：t1–t8 的 INCAR 是 `LWAVE=.FALSE.`，t2 目录里的 WAVECAR 其实是提交时从 t0 拷入的那份（t2 没写出自己的 WAVECAR）；故先跑 `gsfe/MnIn2Se4_t2_wave`（t2 CONTCAR 单点，LWAVE=.TRUE.、IBRION=-1、NSW=0、ISTART=1 from t0 WAVECAR；job **6275572**）生成 t2 构型 WAVECAR，再用它起算 t3。
* **R′ 多型直接验证**（`脚本/build_rprime.py`）：从 t0 CONTCAR，第 k 层（k=0,1,2 自原点隙往上）整层平移 k·s（s=(2/3)a1+(1/3)a2）；
  - 3s = (2,1,0) 为晶格矢量 ✓（c 不变）；
  - R′ 三个界面的相对位移均为 2s ≡ (1/3,2/3) = **t=1 GSF 界面的相对位移** ✓；跨隙 Se–Se = 3.816 / 3.723 Å（与 t=1 相同）✓；
  - 作业：`rprime/<m>_Rprime_zrelax`（INCAR/KPOINTS 同 GSF、F F T 只弛豫 z）**6275573 / 6275574**；
    `fullrelax/<m>_R_isif3`（R 原始胞 7/9 原子 ISIF=3 全弛豫）**6275575 / 6275576**；`fullrelax/<m>_Rprime_isif3`（21/27 原子去 selective、ISIF=3 全弛豫）**6275577 / 6275578**；
  - 待算：[E(R′)−E(R)]/(3A) 应与 γ(1) 相当；全弛豫后比较 E(R) 与 E(R′)/3 的先后。
  （注：`结构检查.json` 里 t=1 的 across_gap_SeSe 记 3.631/3.5377 Å，与本次 3.816/3.723 不同，疑为当时取法/倾斜胞处理不同，待核；不影响「相对位移 2s = t=1 界面」的结论。）
* **D3 分解**（124；OUTCAR `Edisp` 最后离子步；`04_results/d3_decomposition.json`）：
  | t | ΔE_tot (meV) | ΔE_D3 (meV) | ΔE_DFT = ΔE_tot−ΔE_D3 (meV) |
  |---|---|---:|---:|---:|
  | 0.75 | +5.76 | −2.06 | +7.82 |
  | 0.875 | **−4.54** | **−2.92** | **−1.62** |
  ⇒ t7 的负值约 **64% 来自 D3 色散、36% 来自电子部分**（两者都为负）；t8 与 R′ 待补。
* **判断规则更新（用户）**：γ(1)（层错能）：215 比 124 低 **≥ 10 mJ/m²**（DFT-D3 典型误差）才算「明显更低」；γ_us 仍按 20%；
  都不满足 → 放弃层错线，SI 只写「两者层错能都很小，与 XRD 中 h0l 宽化一致；没有依据说 215 层错更多」；不再引用 119/127 mJ/m²。

* **215 t3 崩溃重算**：作业 6275410（`gsfe/Mn2In2Se5_t3`）在 05:53 因 `WARNING: Sub-Space-Matrix is not hermitian in DAV`（vasp.out 76 MB 全是该警告）后 `MPI_ABORT errorcode 1` 崩溃，OSZICAR 空、OUTCAR 无 F 行 → 无结果。
  与 124 t3 同一处理：换 **215 t2 的 WAVECAR** 起算（`脚本/wait_215_t3.py`：等 215 t2 收敛 → 跑 215 `t2_wave` 单点 `LWAVE=.TRUE.` → 用其 WAVECAR 提交 215 t3；INCAR 不变）。
* **124 t8**（t=1.0）：首步 SCF 已到 DAV 265（接近 NELM=300），若撞 NELM 则按题 3 规则看其最后离子步是否收敛（`scf_dav_last<300` 且 `reached required accuracy`）。

## 0.10 用户第 2 批指令（2026-12-22 06:15 jzzn 时间）与执行

* **R 的 ISIF=3 换六方胞**（取消 6275575/6275576，原 7/9 原子原胞与 R′ 的 21/27 原子六方胞 k 采样不一致，半金属体系差几 meV/胞，而 R/R′ 只差几 meV/胞 → 不能比）：
  新作业从 t0 CONTCAR（同 21/27 原子六方胞）去 selective dynamics，KPOINTS 8×8×1 同 R′，ISIF=3、EDIFFG −0.01、ISTART=1（t0 WAVECAR）、LWAVE=.TRUE.：
  **6275580（124）/ 6275581（215）**，JOBMAP 已记。
* **今后重算/新作业一律 `LWAVE=.TRUE.`**（只影响输出不改能量，以后可复用 WAVECAR，不再另跑单点）：`make_inputs.py` 与本地 t1–t8 INCAR 已改；
  排队中的 `rprime` z-relax ×2 与 `Rprime_isif3` ×2（6275573/74/77/78）的 INCAR 已改 `LWAVE=.TRUE.`；已跑的 `t2_wave` 流程照常走完。
* **NELM 门禁明确**：有效 = **最后一个离子步 SCF 收敛（DAV<NELM）且 `reached required accuracy`**；若中间离子步撞过 NELM，再加查几何（vdW 隙、跨隙 Se–Se 与相邻 t 点连续，线性内插容差 0.3 / 0.4 Å）；
  只有末步未收敛或几何异常才重算；中间步撞 NELM 但末步收敛 → 末态仍有效。`analyze.py` 已实现：新增 `dav_steps`、`nelm_intermediate`、`geom_gap_A`、`geom_SeSe_A`、`geom_ok`，`scf_ok` 按此判。
* **124 t8 崩溃重算**：6275275 在 06:09 因 `Sub-Space-Matrix is not hermitian in DAV` → `MPI_ABORT` 崩溃（DAV 277、无 F 行、OSZICAR 无 F 行）→
  `脚本/wait_t8.py`：等 t2_wave 完成 → 跑 `MnIn2Se4_t7_wave` 单点（t7 CONTCAR，LWAVE=.TRUE.，IBRION=-1，NSW=0，WAVECAR 从 t2_wave）→ 再用 t7_wave 的 WAVECAR 提交新 t8（清崩溃残留；INCAR 同 GSF，LWAVE=.TRUE.）。
* **`结构检查.json` 已作废项**：`GSFE_correct` 的 across_gap_SeSe（3.631/3.5377 Å）来自旧 builder 的目标几何检查（不是写出的构型）→ 已作废；
  `analyze.py` 现从写出的 `01_structures/<m>/GSFE/t_8/POSCAR` 实测：**3.816 / 3.723 Å**（与 R、R′ 同值；交错位与镜像 |偏移| 相同）。
* **D3 结论（用户）**：t7 的 −4.5 meV = 电子 −1.6 + 色散 −2.9 meV，同号但都只有几 meV/胞 ⇒ **两种交错对位的能量差落在 DFT-D3 精度以内**；最终统一写「**层错能约为零**」，不强调负值。
* **最终报告要求**：R vs R′ 比较给两组 —— z 弛豫（F F T）与 ISIF=3（同六方胞同 KPOINTS）；单位统一「每界面 mJ/m²」= ΔE/(3A)；与 GSF 的 γ(1) 放同一张表。

## 0.11 t6/t7 核查：只是测量选错隙，结构正确（2026-12-22 06:25）

**结论：远程实际构型正确，t6/t7 能量可用；问题在 `analyze.py` 的 `geom()` 按“最大 z 隙”选隙，t6/t7 弛豫后选到了无层错的隙。已修。**

* 核对（`脚本/diag_t6_t7.py`，用远程实际 POSCAR/CONTCAR，与本地 `02_VASP_inputs` md5 一致；都含 `Selective dynamics`；
  POSCAR→CONTCAR **面内最大位移 0.0000–0.0001 Å**，仅 z 动 ≤ 0.0026 Å）：**三个 vdW 隙分别的跨隙 Se–Se**（层错隙 = Se–Se 最小者）：

| t | 预期 | POSCAR（三隙 Se–Se）| CONTCAR（三隙 Se–Se，隙宽）|
|---|---:|---|---|
| 0 | 3.816 | 3.816 ×3 | 3.816 ×3（3.004）|
| 0.125 | 3.736 | **3.736**, 3.816, 3.816 | **3.736**, 3.816, 3.816（3.005/3.004）|
| 0.25 | 3.678 | **3.677**, 3.816, 3.816 | **3.679**, 3.815, 3.815（3.006/3.004）|
| 0.5 | 3.630 | **3.630**, 3.816, 3.816 | **3.632**, 3.815, 3.815（3.007/3.004）|
| 0.625 | 3.642 | **3.642**, 3.816, 3.816 | **3.642**, 3.815, 3.815（3.005/3.004）|
| 0.75 | 3.678 | **3.677**, 3.816, 3.816 | **3.677**, 3.816, 3.816（3.004/3.004）|
| 0.875 | 3.736 | **3.736**, 3.816, 3.816 | **3.731**（隙 2.999）, 3.815, 3.815 |

* `check_gsf` 叠 3 周期：POSCAR t1–t7 **PASS**（每周期 1 跳变 t·|s| 于 vdW 隙，跨隙 Se–Se = 预期值）；CONTCAR 的 `check_gsf` 在 t6/t7 报 3.816/3.815 也是因为它的选隙（取 t0 最大隙）选到了无层错的隙（三隙结果见上表）。
* 根因：`geom()` 原按最大 z 隙选层错隙；t6/t7 弛豫后三隙宽只差 ≤0.006 Å，tie 时选错（3.816/3.815 假象）。**已修**：对 3 个 vdW 隙各算跨隙 Se–Se，取最小者为层错隙（t=0/1 三隙相等 → 3.816）；
  **几何门禁收紧**（用户 2026-12-22）：`|SeSe − 预期| ≤ 0.03 Å`，预期 = `sqrt(gap0² + |offset(t)|²)`，offset=(2/3,1/3)(1+t) 最小像，gap0=3.005（124）/2.907（215）；`gsfe_curve.csv` 加 `exp_SeSe_A` 列。
  修复后 124 t0–t7 全部 `geom_ok=1`（偏差 ≤0.005 Å）；t=0.375 仍为旧作废数据（待重算）。
* 124 预期表（解析）：3.816, 3.736, 3.678, 3.642, 3.630, 3.642, 3.678, 3.736, 3.816（与用户表一致；t2/t6 用户写 3.677、解析 3.678，差 0.001）。
* **崩溃备用规则**（用户 2026-12-22）：任何作业因 `Sub-Space-Matrix is not hermitian` 崩溃 → **ISTART=0 从零起算**（不拷 WAVECAR）重跑一次，INCAR 其余不变、LWAVE=.TRUE.；再崩溃就停下报告。
  已执行：124 t8（6275275 崩溃）→ **6275582**；215 t3（6275410 崩溃）→ **6275583**；**215 t2（6275409，06:17 同样崩溃）→ 6275584**。
  已取消 t8 的 WAVECAR 链（wait_t8）与 215 t3 链（wait_215_t3）；124 t3 仍按原指示用 t2 的 WAVECAR（t2_wave 6275572 结束后由 wait_t3 提交）。排队的 R′（6275573/74/77/78）与 R isif3（6275580/81）若遇同崩溃 → 按此规则 ISTART=0 重跑一次。

## 1. 任务一：ΔE(P−R)（jzzn，已完成）

> ⚠️ **更正（见 §0.9）**：P 为 **Se 叠 Se 遮挡堆垛**，下表 ΔE(P−R) 是遮挡界面能量，**不是层错能**；层错能 = GSF γ(1)。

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
* t ≤ 0.25 只在二阶（谐波项）上与正确方向等价（三阶项方向相反）；t ≥ 0.375 的大位移段终点是 Se 重叠，不作层错能。
* **注意：旧方向与新方向用的是同一个建胞写法，同样带 §0.1 的构型 bug → 整个旧方向曲线也不能当层间剪切刚度参考。**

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
