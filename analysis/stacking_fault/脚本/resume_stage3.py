#!/usr/bin/env python3
'''续跑: 等 215 刚性 t=0.125 完成 -> 验刚性门禁 -> 提交 t1..t8 (16, ISTART=1 from t0 WAVECAR) -> 等收敛 -> pull + analyze.
(等价于 run_acceptance_and_gsf.py 的 Stage 2 门禁起 + Stage 3/4; 124 的刚性已 PASS: dE=4.307 meV, gamma=4.80 mJ/m2)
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

# ---- wait 215 rigid (job 6275130) done & pull
log('=== resume: wait rigid Mn2In2Se5 (6275130)')
t0 = time.time()
while time.time() - t0 < 3 * 3600:
    pull()
    er215 = osz(ROOT / '03_results' / 'gsfe_accept' / 'Mn2In2Se5_t1_rigid' / 'OSZICAR')
    if er215 is not None:
        log(f'215 rigid done: E0={er215}'); break
    rc, out, _ = sh("squeue -j 6275130 -h -o '%.10i %.9T %.9R %.8M'")
    if not out.strip():
        # job gone; pull once more
        time.sleep(20); pull()
        er215 = osz(ROOT / '03_results' / 'gsfe_accept' / 'Mn2In2Se5_t1_rigid' / 'OSZICAR')
        if er215 is None:
            die('215 rigid job ended without OSZICAR result')
        log(f'215 rigid done: E0={er215}'); break
    rc2, nv, _ = sh('cd ~/' + REMOTE + '/gsfe_accept/Mn2In2Se5_t1_rigid && grep -c "DAV:" vasp.out 2>/dev/null')
    log(f'wait rigid 215: {out.strip()} DAV={nv.strip()}')
    time.sleep(120)
else:
    die('timeout waiting 215 rigid (3 h)')

# ---- rigid gate
e0 = {m: osz(ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'OSZICAR') for m in MATS}
log(f'=== rigid gate: e0={e0}')
for m in MATS:
    er = osz(ROOT / '03_results' / 'gsfe_accept' / f'{m}_t1_rigid' / 'OSZICAR')
    if e0[m] is None or er is None:
        die(f'missing energy for rigid gate {m}: e0={e0[m]} erig={er}')
    dE = er - e0[m]; g = gamma_mJ(dE, m)
    log(f'  rigid {m}: E0={er:.6f} dE={dE*1000:.3f} meV/cell gamma={g:.2f} mJ/m2')
    if m == 'MnIn2Se4':
        if not (0.004 <= dE <= 0.008):
            die(f'rigid dE(124)={dE*1000:.2f} meV not in [4,8]')
    else:
        if not (g <= 15.0):
            die(f'rigid gamma(215)={g:.2f} mJ/m2 > 15')
log('rigid gate PASS')

# ---- Stage 3: submit t1..t8 (16) with t0 WAVECAR
log('=== submit t1..t8 (16, ISTART=1 from t0 WAVECAR)')
jobs = []
for m in MATS:
    for k in range(1, 9):
        src = ROOT / '02_VASP_inputs' / 'gsfe' / f'{m}_t{k}'
        subprocess.run(['rsync', '-az', '-e', 'ssh -o BatchMode=yes', str(src) + '/', f'{HOST}:{REMOTE}/gsfe/{m}_t{k}/'], check=True)
        rc, out, err = sh(f"cd ~/{REMOTE}/gsfe/{m}_t{k} && cp ../{m}_t0/WAVECAR WAVECAR && cp ../{m}_t0/POTCAR POTCAR && echo \"WAVECAR=$(ls -la WAVECAR | awk '{{print $5}}') $(grep -E '^ISTART' INCAR)\" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh")
        mobj = re.search(r'Submitted batch job (\d+)', out)
        log(f'  submit {m}_t{k}: {out} {err}')
        if not mobj: die(f'sbatch failed {m}_t{k}')
        jobs.append((m, k, mobj.group(1)))
log(f'submitted {len(jobs)} jobs')

# ---- wait all converged
t0 = time.time(); lastlog = 0
while time.time() - t0 < 7 * 3600:
    st = status()
    nconv = sum(1 for m, k, _ in jobs if st.get(f'gsfe/{m}_t{k}') == 1)
    rn = running_names()
    nr = sum(1 for m, k, _ in jobs if f'{m}_gsfe_t{k}' in rn)
    if time.time() - lastlog > 300:
        log(f'  progress: converged {nconv}/{len(jobs)}, running {nr}')
        lastlog = time.time()
    if nconv == len(jobs):
        log('all 16 converged'); break
    if nr == 0 and nconv < len(jobs):
        time.sleep(120)
        st = status(); nconv = sum(1 for m, k, _ in jobs if st.get(f'gsfe/{m}_t{k}') == 1)
        if nconv == len(jobs): break
        die(f'no running jobs but only {nconv}/{len(jobs)} converged')
    time.sleep(120)
else:
    die('timeout waiting 16 points (7 h)')

# ---- Stage 4
log('=== pull + analyze')
pull()
r = subprocess.run([PY, str(ROOT / '脚本' / 'analyze.py')], capture_output=True, text=True)
log(r.stdout + r.stderr)
log('=== RESUME PIPELINE DONE ===')
