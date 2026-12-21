#!/usr/bin/env python3
'''验收 + 完整 GSF 路径的自动流水线 (带门禁; 任一不满足即停并报告, 不自行调整):
Stage 0: 等新 t0 (6274634/35) 完成;
Stage 1: 门禁 E0_124 与 -98.016064 eV 差 <= 3 meV (记录 215 的 E0);
Stage 2: 从 t0 CONTCAR 建刚性 t=0.125 (build_rigid_from_contcar.py) + check_gsf vs CONTCAR -> 拷 WAVECAR -> 提交刚性单点 (NSW=0, ISTART=1);
         门禁 124: 4-8 meV/胞; 215: gamma <= 15 mJ/m2;
Stage 3: 通过后提交 t1..t8 (16 个) 并等全部收敛;
Stage 4: pull + analyze.
'''
import subprocess, time, re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
PY = sys.executable
HOST = 'jzzn'; REMOTE = 'work/stacking_fault'
MATS = ['MnIn2Se4', 'Mn2In2Se5']
EV = 1.602176634e-19
LOG = ROOT / '04_results' / 'run_log.txt'
LOG.parent.mkdir(parents=True, exist_ok=True)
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
    pull()
    st = {}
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
    rc, out, _ = sh('squeue -u $USER -t R,PD -h -o "%.18j"')
    return set(out.split()) if out else set()

def die(msg, code=2):
    log('STOP: ' + msg)
    sys.exit(code)

def area(mat):
    a = 4.073949 if mat == 'MnIn2Se4' else 4.029721
    return 0.8660254037844386 * a * a

def gamma_mJ(dE, mat):
    return dE * EV / (area(mat) * 1e-20) * 1000.0

def seconds_to_jzzn_deadline(dl_hhmm=300):
    '''距下一个 jzzn 03:00 的秒数 (留 1 分钟余量)'''
    rc, out, _ = sh('date +%H%M')
    hm = int(out.strip()[:4])
    mins = (hm // 100) * 60 + hm % 100
    dl = (dl_hhmm // 100) * 60 + dl_hhmm % 100
    wait = (dl - mins) * 60 if mins < dl else ((24 * 60 - mins) + dl) * 60
    return max(60, wait - 60)

def dav_last_step(p):
    """最后一个离子步的 DAV 数 (OSZICAR: 每个 F= 行之前的 DAV 行数)"""
    if not p.exists():
        return None
    cnt = 0; counts = []
    for l in p.read_text(errors='ignore').splitlines():
        if l.strip().startswith('DAV'):
            cnt += 1
        elif 'F=' in l and 'E0=' in l:
            counts.append(cnt); cnt = 0
    return counts[-1] if counts else None

# ---------------- Stage 0: wait t0 (deadline: jzzn 03:00, 覆盖 NELM=300 最坏情况; 用户已授权等待)
log('=== Stage 0: wait new t0 (deadline jzzn 03:00; idle detection: squeue + status)')
_w = seconds_to_jzzn_deadline(300)
log(f'  Stage 0 deadline = now + {_w/60:.0f} min (jzzn 03:00)')
deadline = time.time() + _w
fails = 0
while True:
    st = status()
    done = all(st.get(f'gsfe/{m}_t0') == 1 for m in MATS)
    if done:
        log('t0 both converged'); break
    if time.time() > deadline:
        die('jzzn 03:00 deadline reached waiting t0: ' + str({k: v for k, v in st.items() if 't0' in k}))
    rn = running_names()
    if not (rn & {f'{m}_gsfe_t0' for m in MATS}):
        fails += 1
        if fails >= 2:
            die('t0 jobs not running & not converged: ' + str({k: v for k, v in st.items() if 't0' in k}))
    else:
        fails = 0
    rc, out, _ = sh("for d in ~/" + REMOTE + "/gsfe/MnIn2Se4_t0 ~/" + REMOTE + "/gsfe/Mn2In2Se5_t0; do echo \"$(basename $d) DAV=$(grep -c DAV $d/vasp.out 2>/dev/null) F=$(grep -c 'F=' $d/OSZICAR 2>/dev/null)\"; done")
    log('wait: ' + out.replace('\n', ' | '))
    time.sleep(120)

# ---------------- Stage 1: E0 gate
e0 = {m: osz(ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'OSZICAR') for m in MATS}
log(f'Stage 1: E0(MnIn2Se4)={e0["MnIn2Se4"]}, E0(Mn2In2Se5)={e0["Mn2In2Se5"]}, ref=-98.016064')
if e0['MnIn2Se4'] is None or e0['Mn2In2Se5'] is None:
    die('missing t0 OSZICAR')
# NELM 门禁: t0 必须 reached required accuracy 且最后一个离子步 DAV 数 < NELM(300)
for m in MATS:
    dl = dav_last_step(ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'OSZICAR')
    log(f'  t0 {m}: last-ionic-step DAV = {dl} (NELM=300); converged flag = {status().get(f"gsfe/{m}_t0")}')
    if dl is None or dl >= 300:
        die(f't0 {m} hit NELM=300 (last-step DAV={dl}) — SCF 未收敛, 不使用此结果')
d124 = (e0['MnIn2Se4'] - (-98.016064)) * 1000.0
log(f'  E0(124) - (-98.016064) = {d124:+.2f} meV (门禁 |x|<=3 meV)')
if abs(d124) > 3.0:
    die(f'E0(124) deviates {d124:+.2f} meV > 3 meV')
log('Stage 1 PASS')

# ---------------- Stage 2: rigid t=0.125 from relaxed t0 CONTCAR
log('=== Stage 2: rigid t=0.125 from t0 CONTCAR')
for m in MATS:
    cont = ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'CONTCAR'
    if not cont.exists() or cont.stat().st_size < 200:
        die(f'missing relaxed CONTCAR for {m}')
    outd = ROOT / '02_VASP_inputs' / 'gsfe_accept' / f'{m}_t1_rigid'
    r1 = subprocess.run([PY, str(ROOT / '脚本' / 'build_rigid_from_contcar.py'), str(cont), '0.125', str(outd)], capture_output=True, text=True)
    log('  build: ' + (r1.stdout + r1.stderr).strip())
    if r1.returncode != 0: die('build_rigid failed')
    r2 = subprocess.run([PY, str(ROOT / '脚本' / 'check_gsf.py'), str(cont), str(outd / 'POSCAR')], capture_output=True, text=True)
    log('  check vs CONTCAR: ' + ' ; '.join(x.strip() for x in (r2.stdout + r2.stderr).splitlines() if x.strip()))
    if r2.returncode != 0: die(f'check_gsf FAIL on rigid {m}')
    # deploy per-dir
    subprocess.run(['rsync', '-az', '-e', 'ssh -o BatchMode=yes', str(outd) + '/', f'{HOST}:{REMOTE}/gsfe_accept/{m}_t1_rigid/'], check=True)
    rc, out, err = sh(f"cd ~/{REMOTE}/gsfe_accept/{m}_t1_rigid && cp ../../gsfe/{m}_t0/WAVECAR WAVECAR && cp ../../gsfe/{m}_t0/POTCAR POTCAR 2>/dev/null; ls -la WAVECAR | awk '{{print $5}}'; rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err; sbatch submit.sh")
    log('  submit rigid ' + m + ': ' + out + ' ' + err)
    mobj = re.search(r'Submitted batch job (\d+)', out)
    if not mobj: die('rigid sbatch failed for ' + m)
    jobid = mobj.group(1)
    # wait rigid done: job gone from squeue (or OUTCAR exists & OSZICAR has F line)
    tt = time.time()
    while time.time() - tt < 60 * 60:
        rc, out2, _ = sh(f'cd ~/{REMOTE}/gsfe_accept/{m}_t1_rigid && if squeue -j {jobid} -h 2>/dev/null | grep -q .; then echo running; else echo done; fi')
        if 'done' in out2:
            break
        time.sleep(30)
    else:
        die('rigid timeout ' + m)
    pull()
    er = osz(ROOT / '03_results' / 'gsfe_accept' / f'{m}_t1_rigid' / 'OSZICAR')
    log(f'  rigid E0({m}) = {er}')
    if er is None: die('missing rigid OSZICAR ' + m)
    dE = er - e0[m]
    g = gamma_mJ(dE, m)
    log(f'  rigid dE({m}) = {dE*1000:.3f} meV/cell  -> gamma = {g:.2f} mJ/m2')
    if m == 'MnIn2Se4':
        if not (0.004 <= dE <= 0.008):
            die(f'rigid dE(124) = {dE*1000:.2f} meV not in [4, 8] meV')
    else:
        if not (g <= 15.0):
            die(f'rigid gamma(215) = {g:.2f} mJ/m2 > 15')
log('Stage 2 PASS')

# ---------------- Stage 3: submit full path t1..t8
log('=== Stage 3: submit full path t1..t8')
jobs = []
for m in MATS:
    for k in range(1, 9):
        src = ROOT / '02_VASP_inputs' / 'gsfe' / f'{m}_t{k}'
        subprocess.run(['rsync', '-az', '-e', 'ssh -o BatchMode=yes', str(src) + '/', f'{HOST}:{REMOTE}/gsfe/{m}_t{k}/'], check=True)
        rc, out, err = sh(f"cd ~/{REMOTE}/gsfe/{m}_t{k} && cp ../{m}_t0/WAVECAR WAVECAR && cp ../{m}_t0/POTCAR POTCAR && echo \"WAVECAR=$(ls -la WAVECAR | awk '{{print $5}}') ISTART=$(grep -E '^ISTART' INCAR)\" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh")
        mobj = re.search(r'Submitted batch job (\d+)', out)
        log(f'  submit {m}_t{k}: {out} {err}')
        if not mobj: die(f'sbatch failed {m}_t{k}')
        jobs.append((m, k, mobj.group(1)))
log(f'submitted {len(jobs)} jobs')
# wait all converged
t0 = time.time(); lastlog = 0
while time.time() - t0 < 6 * 3600:
    st = status()
    nconv = sum(1 for m, k, _ in jobs if st.get(f'gsfe/{m}_t{k}') == 1)
    rn = running_names()
    nr = sum(1 for m, k, _ in jobs if f'{m}_gsfe_t{k}' in rn)
    if time.time() - lastlog > 300:
        log(f'  progress: converged {nconv}/{len(jobs)}, running {nr}')
        lastlog = time.time()
    if nconv == len(jobs):
        log('all full-path points converged'); break
    if nr == 0 and nconv < len(jobs):
        # maybe finishing; wait 2 polls then fail
        time.sleep(120)
        st = status(); nconv = sum(1 for m, k, _ in jobs if st.get(f'gsfe/{m}_t{k}') == 1)
        if nconv == len(jobs): break
        die(f'no running jobs but only {nconv}/{len(jobs)} converged')
    time.sleep(120)
else:
    die('timeout waiting full path')

# ---------------- Stage 4: pull + analyze
log('=== Stage 4: pull + analyze')
pull()
r = subprocess.run([PY, str(ROOT / '脚本' / 'analyze.py')], capture_output=True, text=True)
log(r.stdout + r.stderr)
log('=== PIPELINE DONE ===')
