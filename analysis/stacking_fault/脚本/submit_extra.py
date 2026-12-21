#!/usr/bin/env python3
'''新增作业 (用户 2026-12-22 指令):
  - t2_wave : 用 t2 的弛豫构型单点 SCF 写 WAVECAR (LWAVE=.TRUE., IBRION=-1, NSW=0), 供 t3 起算;
  - rprime/<m>_Rprime_zrelax : R' 多型, INCAR/KPOINTS 同 GSF (F F T, 只弛豫 z), WAVECAR 从 t0;
  - fullrelax/<m>_R_isif3 : R 原始胞 (7/9 原子) ISIF=3 全弛豫;
  - fullrelax/<m>_Rprime_isif3 : R' (21/27 原子, 去掉 selective) ISIF=3 全弛豫, WAVECAR 从 t0.
记录 JOBMAP 到 04_results/run_log.txt.
'''
import subprocess, re, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST = 'jzzn'; REMOTE = 'work/stacking_fault'
LOG = ROOT / '04_results' / 'run_log.txt'
logf = open(LOG, 'a')
def log(m):
    s = time.strftime('%m-%d %H:%M:%S ') + m; print(s, flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r = subprocess.run(['ssh', '-o', 'BatchMode=yes', HOST, cmd], capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout.strip(), r.stderr.strip()
def rd(p): return Path(p).read_text()
def wr(p, s):
    p.parent.mkdir(parents=True, exist_ok=True); p.write_text(s)
def iset(inc, key, val):
    return re.sub(rf'(?m)^\s*{key}\s*=.*$', f'{key} = {val}', inc)

EXTRA = ROOT/'02_VASP_inputs'/'extra'
G = ROOT/'02_VASP_inputs'/'gsfe'

# ---------- 1) t2_wave (124)
m = 'MnIn2Se4'
d = EXTRA/f'{m}_t2_wave'; d.mkdir(parents=True, exist_ok=True)
wr(d/'POSCAR', rd(ROOT/'03_results'/'gsfe'/f'{m}_t2'/'CONTCAR'))
inc = rd(G/f'{m}_t2'/'INCAR')
for k, v in (('IBRION', '-1'), ('NSW', '0'), ('LWAVE', '.TRUE.'), ('ISTART', '1'), ('ICHARG', '2')):
    inc = iset(inc, k, v)
wr(d/'INCAR', inc)
wr(d/'KPOINTS', rd(G/f'{m}_t2'/'KPOINTS'))
wr(d/'submit.sh', rd(G/f'{m}_t2'/'submit.sh').replace(f'--job-name={m}_gsfe_t2', f'--job-name={m}_t2_wave'))

# ---------- 2) rprime zrelax
for m in ('MnIn2Se4', 'Mn2In2Se5'):
    d = EXTRA/f'{m}_Rprime_zrelax'; d.mkdir(parents=True, exist_ok=True)
    wr(d/'POSCAR', rd(ROOT/'01_structures'/m/'Rprime'/'POSCAR'))
    wr(d/'INCAR', rd(G/f'{m}_t2'/'INCAR'))
    wr(d/'KPOINTS', rd(G/f'{m}_t2'/'KPOINTS'))
    wr(d/'submit.sh', rd(G/f'{m}_t2'/'submit.sh').replace(f'--job-name={m}_gsfe_t2', f'--job-name={m}_Rprime_zrelax'))

# ---------- 3) fullrelax R isif3 (R primitive, ISIF=3)
for m, magmom, nup in (('MnIn2Se4', '1*5 2*0 4*0', 5), ('Mn2In2Se5', '2*5 2*0 5*0', 10)):
    d = EXTRA/f'{m}_R_isif3'; d.mkdir(parents=True, exist_ok=True)
    L = rd(ROOT/'01_structures'/m/'R_primitive'/'POSCAR').splitlines()
    outL = []
    for x in L:
        if x.strip().lower().startswith('selective'): continue
        if re.match(r'^\s*[FT]\s+[FT]\s+[FT]\s*$', x): x = '  '.join(x.split()[:3])
        outL.append(x)
    wr(d/'POSCAR', '\n'.join(outL) + '\n')
    inc = rd(G/f'{m}_t2'/'INCAR')
    for k, v in (('IBRION', '1'), ('ISIF', '3'), ('NSW', '100'), ('EDIFFG', '-0.01'), ('POTIM', '0.2'),
                 ('ISTART', '0'), ('LWAVE', '.FALSE.'), ('MAGMOM', magmom), ('NUPDOWN', str(nup))):
        inc = iset(inc, k, v)
    wr(d/'INCAR', inc)
    wr(d/'KPOINTS', rd(ROOT/'02_VASP_inputs'/'task1'/f'{m}_R_static'/'KPOINTS'))
    wr(d/'submit.sh', rd(G/f'{m}_t2'/'submit.sh').replace(f'--job-name={m}_gsfe_t2', f'--job-name={m}_R_isif3'))

# ---------- 4) fullrelax R' isif3 (no selective)
for m in ('MnIn2Se4', 'Mn2In2Se5'):
    d = EXTRA/f'{m}_Rprime_isif3'; d.mkdir(parents=True, exist_ok=True)
    L = rd(ROOT/'01_structures'/m/'Rprime'/'POSCAR').splitlines()
    outL = []
    for x in L:
        if x.strip().lower().startswith('selective'): continue
        if re.match(r'^\s*[FT]\s+[FT]\s+[FT]\s*$', x): x = '  '.join(x.split()[:3])
        outL.append(x)
    wr(d/'POSCAR', '\n'.join(outL) + '\n')
    inc = rd(G/f'{m}_t2'/'INCAR')
    for k, v in (('IBRION', '1'), ('ISIF', '3'), ('NSW', '100'), ('EDIFFG', '-0.01'), ('POTIM', '0.2'),
                 ('ISTART', '1'), ('LWAVE', '.FALSE.')):
        inc = iset(inc, k, v)
    wr(d/'INCAR', inc)
    wr(d/'KPOINTS', rd(G/f'{m}_t2'/'KPOINTS'))
    wr(d/'submit.sh', rd(G/f'{m}_t2'/'submit.sh').replace(f'--job-name={m}_gsfe_t2', f'--job-name={m}_Rprime_isif3'))

# ---------- deploy & submit
log('=== submit extra jobs (t2_wave, rprime zrelax x2, fullrelax R/Rprime isif3 x4)')
jobs = [
    (f'{EXTRA}/MnIn2Se4_t2_wave', 'gsfe/MnIn2Se4_t2_wave', 'gsfe/MnIn2Se4_t0/WAVECAR'),
    (f'{EXTRA}/MnIn2Se4_Rprime_zrelax', 'rprime/MnIn2Se4_Rprime_zrelax', 'gsfe/MnIn2Se4_t0/WAVECAR'),
    (f'{EXTRA}/Mn2In2Se5_Rprime_zrelax', 'rprime/Mn2In2Se5_Rprime_zrelax', 'gsfe/Mn2In2Se5_t0/WAVECAR'),
    (f'{EXTRA}/MnIn2Se4_R_isif3', 'fullrelax/MnIn2Se4_R_isif3', None),
    (f'{EXTRA}/Mn2In2Se5_R_isif3', 'fullrelax/Mn2In2Se5_R_isif3', None),
    (f'{EXTRA}/MnIn2Se4_Rprime_isif3', 'fullrelax/MnIn2Se4_Rprime_isif3', 'gsfe/MnIn2Se4_t0/WAVECAR'),
    (f'{EXTRA}/Mn2In2Se5_Rprime_isif3', 'fullrelax/Mn2In2Se5_Rprime_isif3', 'gsfe/Mn2In2Se5_t0/WAVECAR'),
]
for src, rdir, wave in jobs:
    sh(f'mkdir -p ~/{REMOTE}/{rdir}')
    subprocess.run(['rsync', '-az', '-e', 'ssh -o BatchMode=yes', str(src)+'/', f'{HOST}:{REMOTE}/{rdir}/'], check=True)
    cmd = f'cd ~/{REMOTE}/{rdir}'
    if wave: cmd += f' && cp ~/{REMOTE}/{wave} WAVECAR'
    cmd += f' && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR=$(ls -la WAVECAR 2>/dev/null | awk "{{print \\$5}}") $(grep -E "^ISTART" INCAR) $(grep -E "^ISIF" INCAR)" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh'
    rc, out, err = sh(cmd)
    mj = re.search(r'Submitted batch job (\d+)', out)
    log(f'  submit {rdir}: {out} {err}')
    if mj:
        jid = mj.group(1)
        rc2, q, _ = sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP extra: job={jid} dir=$HOME/{REMOTE}/{rdir} squeue="{q.strip()}"')
    else:
        log(f'  FAILED {rdir}')
log('=== extra submit done')
