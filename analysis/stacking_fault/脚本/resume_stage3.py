#!/usr/bin/env python3
'''按材料分别走 (用户 2026-12-22 指示):
  - 124 刚性门禁已通过 (ΔE=4.307 meV/胞, γ=4.80) -> 立即提交 124 的 t1..t8 (8 个, ISTART=1 from 124 t0 WAVECAR);
  - 215 等刚性单点 6275130 完成 -> 门禁 (γ <= 15 mJ/m2) -> 通过才提交 215 的 t1..t8 (8 个);
  - 等 16 个全部收敛 -> pull + analyze (含 scf_ok、刚性 vs 弛豫 γ(0.125) 自洽、磁矩)。
'''
import subprocess, time, re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
PY = sys.executable
HOST = 'jzzn'; REMOTE = 'work/stacking_fault'
MATS = ['MnIn2Se4', 'Mn2In2Se5']
EV = 1.602176634e-19
LOG = ROOT / '04_results' / 'run_log.txt'
logf = open(LOG, 'a')

def log(msg):
    s = time.strftime('%m-%d %H:%M:%S ') + msg
    print(s, flush=True); logf.write(s + '\n'); logf.flush()

def sh(cmd, timeout=150):
    r = subprocess.run(['ssh', '-o', 'BatchMode=yes', HOST, cmd], capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout.strip(), r.stderr.strip()

def pull():
    subprocess.run(['bash', str(ROOT / '脚本' / 'pull_results.sh')], capture_output=True, text=True, timeout=500)

def status():
    pull(); st = {}
    p = ROOT / '03_results' / 'status.txt'
    if p.exists():
        for l in p.read_text().splitlines():
            t = l.split()
            if len(t) >= 2 and t[0].count('/') == 1:
                st[t[0]] = int(t[1])
    return st

def osz(p):
    if not p.exists(): return None
    lines = [l for l in p.read_text(errors='ignore').splitlines() if 'F=' in l and 'E0=' in l]
    if not lines: return None
    m = re.search(r'E0=\s*([-0-9.E+]+)', lines[-1])
    return float(m.group(1)) if m else None

def running_names():
    rc, out, _ = sh('squeue -u $USER -t R,PD -h -o "%.20j"')
    return set(out.split()) if out else set()

def area(mat):
    a = 4.073949 if mat == 'MnIn2Se4' else 4.029721
    return 0.8660254037844386 * a * a

def gamma_mJ(dE, mat):
    return dE * EV / (area(mat) * 1e-20) * 1000.0

def die(msg, code=2):
    log('STOP: ' + msg); sys.exit(code)

def gate(m):
    '''刚性门禁 (按材料): 返回 (ok, dE, gamma); 缺数据返回 (None, None, None)'''
    e0 = osz(ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'OSZICAR')
    er = osz(ROOT / '03_results' / 'gsfe_accept' / f'{m}_t1_rigid' / 'OSZICAR')
    if e0 is None or er is None:
        return None, None, None
    dE = er - e0; g = gamma_mJ(dE, m)
    if m == 'MnIn2Se4':
        ok = 0.004 <= dE <= 0.008
    else:
        ok = g <= 15.0
    return ok, dE, g

def existing_dirs_jobs():
    '''squeue 里属于本任务 gsfe 的 (目录 -> 作业号)'''
    rc, out, _ = sh('squeue -u $USER -t R,PD -h -o "%.12i %.80Z"')
    d = {}
    for l in out.splitlines():
        p = l.split(None, 1)
        if len(p) == 2 and '/stacking_fault/gsfe/' in p[1]:
            d[p[1].strip().split('/')[-1]] = p[0].strip()
    return d

def submit_mat(m):
    log(f'=== submit {m} t1..t8 (ISTART=1 from {m} t0 WAVECAR)')
    ids = []
    queued = existing_dirs_jobs()
    for k in range(1, 9):
        dname = f'{m}_t{k}'
        # 防重复提交: 队列里已有该目录的作业, 或目录已有输出 -> 跳过
        rc, have, _ = sh(f'cd ~/{REMOTE}/gsfe/{dname} 2>/dev/null && (grep -q "F=" OSZICAR 2>/dev/null || [ -s OUTCAR ]) && echo yes || echo no')
        if dname in queued or have.strip() == 'yes':
            log(f'  skip {dname}: already running/queued ({queued.get(dname, "?")}) or has output')
            if dname in queued:
                ids.append((m, k, queued[dname]))
            continue
        src = ROOT / '02_VASP_inputs' / 'gsfe' / f'{m}_t{k}'
        subprocess.run(['rsync', '-az', '-e', 'ssh -o BatchMode=yes', str(src) + '/', f'{HOST}:{REMOTE}/gsfe/{m}_t{k}/'], check=True)
        rc, out, err = sh(f"cd ~/{REMOTE}/gsfe/{m}_t{k} && cp ../{m}_t0/WAVECAR WAVECAR && cp ../{m}_t0/POTCAR POTCAR && echo \"WAVECAR=$(ls -la WAVECAR | awk '{{print $5}}') $(grep -E '^ISTART' INCAR)\" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh")
        mobj = re.search(r'Submitted batch job (\d+)', out)
        log(f'  submit {m}_t{k}: {out} {err}')
        if not mobj: die(f'sbatch failed {m}_t{k}')
        jid = mobj.group(1)
        rc2, q, _ = sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP t={k} job={jid} dir=$HOME/{REMOTE}/gsfe/{dname} squeue="{q.strip()}"')
        ids.append((m, k, jid))
    return ids

jobs = []
# ---------- 124: gate 已过, 立即提交
pull()
ok, dE, g = gate('MnIn2Se4')
log(f'=== 124 rigid gate: ok={ok} dE={None if dE is None else round(dE*1000,3)} meV/cell gamma={None if g is None else round(g,2)} mJ/m2')
if not ok:
    die(f'124 rigid gate not satisfied: dE={dE}, gamma={g}')
pull()
st = status()
if all(st.get(f'gsfe/MnIn2Se4_t{k}') == 1 for k in range(1, 9)):
    log('124 t1..t8 already converged; skip submit')
else:
    jobs += submit_mat('MnIn2Se4')

# ---------- 215: 等刚性 6275130 -> gate -> 提交
log('=== wait 215 rigid (6275130) for gate')
t0 = time.time()
while True:
    pull()
    ok, dE, g = gate('Mn2In2Se5')
    if ok is not None:
        log(f'215 rigid gate: ok={ok} dE={round(dE*1000,3)} meV/cell gamma={round(g,2)} mJ/m2')
        if not ok:
            die(f'215 rigid gate FAIL: gamma={g:.2f} > 15 mJ/m2')
        break
    if time.time() - t0 > 3 * 3600:
        die('timeout waiting 215 rigid (3 h)')
    rc, out, _ = sh("squeue -j 6275130 -h -o '%.9T %.9R %.8M'")
    rc2, nv, _ = sh('cd ~/' + REMOTE + '/gsfe_accept/Mn2In2Se5_t1_rigid && grep -c "DAV:" vasp.out 2>/dev/null')
    log(f'wait rigid 215: {out.strip() or "(job gone)"} DAV={nv.strip()}')
    if not out.strip():
        time.sleep(20); pull()
        ok, dE, g = gate('Mn2In2Se5')
        if ok is None:
            die('215 rigid job ended without result')
        log(f'215 rigid gate: ok={ok} dE={round(dE*1000,3)} meV/cell gamma={round(g,2)} mJ/m2')
        if not ok: die(f'215 rigid gate FAIL: gamma={g:.2f} > 15')
        break
    time.sleep(120)
pull()
st = status()
if all(st.get(f'gsfe/Mn2In2Se5_t{k}') == 1 for k in range(1, 9)):
    log('215 t1..t8 already converged; skip submit')
else:
    jobs += submit_mat('Mn2In2Se5')

# ---------- 等全部收敛
log(f'=== wait all full-path points ({len(jobs)} submitted this run)')
t0 = time.time(); lastlog = 0
allwant = [(m, k) for m in MATS for k in range(1, 9)]
while time.time() - t0 < 8 * 3600:
    st = status()
    nconv = sum(1 for m, k in allwant if st.get(f'gsfe/{m}_t{k}') == 1)
    rn = running_names()
    nr = sum(1 for m, k in allwant if f'{m}_gsfe_t{k}' in rn)
    if time.time() - lastlog > 300:
        log(f'  progress: converged {nconv}/{len(allwant)}, running {nr}')
        lastlog = time.time()
    if nconv == len(allwant):
        log('all 16 converged'); break
    if nr == 0 and nconv < len(allwant):
        time.sleep(120)
        st = status(); nconv = sum(1 for m, k in allwant if st.get(f'gsfe/{m}_t{k}') == 1)
        if nconv == len(allwant): break
        die(f'no running jobs but only {nconv}/{len(allwant)} converged')
    time.sleep(120)
else:
    die('timeout waiting 16 points (8 h)')

# ---------- Stage 4
log('=== pull + analyze')
pull()
r = subprocess.run([PY, str(ROOT / '脚本' / 'analyze.py')], capture_output=True, text=True)
log(r.stdout + r.stderr)
log('=== RESUME2 PIPELINE DONE ===')
