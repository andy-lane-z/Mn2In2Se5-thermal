#!/usr/bin/env python3
'''用户 2026-12-22 第 2 批指令:
  1) 取消 6275575/6275576 (R ISIF=3 用了 7/9 原子原胞); 改为与 R' 相同的 21/27 原子六方胞 (t0 CONTCAR 去 selective)、同 KPOINTS (8x8x1),
     ISIF=3, EDIFFG -0.01, ISTART=1, WAVECAR 从 t0; LWAVE=.TRUE. (新作业一律开).
  2) 已在排队的 extra 作业 (rprime zrelax x2, R' isif3 x2) 若仍 PENDING, 把 INCAR 的 LWAVE 改成 .TRUE. (其余不动).
'''
import subprocess, re, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG = ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def rd(p): return Path(p).read_text()
def wr(p,s):
    p.parent.mkdir(parents=True,exist_ok=True); p.write_text(s)
def iset(inc,k,v): return re.sub(rf'(?m)^\s*{k}\s*=.*$', f'{k} = {v}', inc)

G = ROOT/'02_VASP_inputs'/'gsfe'; EXTRA = ROOT/'02_VASP_inputs'/'extra'
log('=== fix R ISIF=3: cancel 6275575/6275576, rebuild in hex cell (t0 CONTCAR)')
for j in ('6275575','6275576'):
    rc,out,err = sh(f'scancel {j}')
    log(f'  scancel {j}: rc={rc} {out} {err}')
time.sleep(3)
rc,out,_ = sh("squeue -j 6275575,6275576 -h -o '%i %j %.9T'")
log(f'  after scancel: {out.strip() or "(gone)"}')

for m in ('MnIn2Se4','Mn2In2Se5'):
    d = EXTRA/f'{m}_R_isif3'; d.mkdir(parents=True,exist_ok=True)
    # POSCAR: t0 CONTCAR 去 selective (同一 21/27 原子六方胞、同一几何, 仅未平移)
    L = rd(ROOT/'03_results'/'gsfe'/f'{m}_t0'/'CONTCAR').splitlines()
    outL=[]
    for x in L:
        if x.strip().lower().startswith('selective'): continue
        if re.match(r'^\s*[FT]\s+[FT]\s+[FT]\s*$', x): x='  '.join(x.split()[:3])
        outL.append(x)
    wr(d/'POSCAR', '\n'.join(outL)+'\n')
    inc = rd(G/f'{m}_t2'/'INCAR')   # 与 GSF 相同设置 (含 MAGMOM/NUPDOWN/ADDGRID/AMIX/BMIX/KPAR/ISYM=0/NELM=300)
    for k,v in (('IBRION','1'),('ISIF','3'),('NSW','100'),('EDIFFG','-0.01'),('POTIM','0.2'),
                ('ISTART','1'),('LWAVE','.TRUE.')):
        inc = iset(inc,k,v)
    wr(d/'INCAR', inc)
    wr(d/'KPOINTS', rd(G/f'{m}_t2'/'KPOINTS'))
    wr(d/'submit.sh', rd(G/f'{m}_t2'/'submit.sh').replace(f'--job-name={m}_gsfe_t2', f'--job-name={m}_R_isif3'))
    rdir = f'fullrelax/{m}_R_isif3'
    sh(f'mkdir -p ~/{REMOTE}/{rdir}')
    subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(d)+'/',f'{HOST}:{REMOTE}/{rdir}/'],check=True)
    rc,out,err = sh(f'cd ~/{REMOTE}/{rdir} && cp ~/{REMOTE}/gsfe/{m}_t0/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "POSCAR_natoms=$(sed -n "7p" POSCAR) WAVECAR=$(ls -la WAVECAR | awk "{{print \\$5}}") $(grep -E "^ISTART" INCAR) $(grep -E "^ISIF" INCAR) $(grep -E "^LWAVE" INCAR)" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh')
    log(f'  submit {rdir}: {out} {err}')
    mj = re.search(r'Submitted batch job (\d+)', out)
    if mj:
        jid = mj.group(1)
        rc2,q,_ = sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP R_isif3(hex) job={jid} dir=$HOME/{REMOTE}/{rdir} squeue="{q.strip()}"')
    else:
        log(f'  FAILED {rdir}')

# ---- 2) pending extra jobs: LWAVE -> .TRUE. (其余不动)
log('=== update pending extra jobs INCAR LWAVE=.TRUE.')
for rdir in ('rprime/MnIn2Se4_Rprime_zrelax','rprime/Mn2In2Se5_Rprime_zrelax',
             'fullrelax/MnIn2Se4_Rprime_isif3','fullrelax/Mn2In2Se5_Rprime_isif3'):
    rc,st,_ = sh(f"squeue -h -o '%.9T' -j $(squeue -u $USER -t R,PD -h -o '%.10i %.70Z' | grep '/{rdir}' | awk '{{print $1}}') 2>/dev/null")
    rc2,state,_ = sh(f"cd ~/{REMOTE}/{rdir} && grep -E '^LWAVE' INCAR")
    rc3,tres,_ = sh(f"squeue -u $USER -t R,PD -h -o '%.9T %.70Z' | grep '/{rdir}' | awk '{{print $1}}'")
    if tres.strip() == 'PENDING' or tres.strip().startswith('PENDING'):
        rc4,out,_ = sh(f"cd ~/{REMOTE}/{rdir} && sed -i 's/^LWAVE.*/LWAVE  = .TRUE./' INCAR && grep -E '^LWAVE' INCAR")
        log(f'  {rdir}: was PENDING -> {out.strip()}')
    elif tres.strip() == '':
        log(f'  {rdir}: not in queue (already started/done?) -> skip; LWAVE was: {state.strip()}')
    else:
        log(f'  {rdir}: state={tres.strip()} -> skip INCAR edit')
log('=== fix done')
