#!/usr/bin/env python3
'''Gated pipeline for the split-gamma test (first step):
  0. wait for the 7 ref jobs (spref_*) to finish;
  1. pull ref OUTCAR/POSCAR, run check_refs.py -> if any gate fails: STOP (no disp submitted);
  2. submit disp for the 7 groups (sbatch run_config.sh <dir> disp);
  3. wait until all displaced runs have "General timing" (resubmit-safe: same command);
  4. pull OUTCARs to the local workdir and run analyse_split.py (needs --prev-work).
Any failure: log STOP and exit 2 (no parameter changes).
'''
import subprocess, sys, time, json, re
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent.parent   # repo root
WORK=ROOT  # placeholder
HOST='jzzn'; REMOTE='work/split_gamma_run'
def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo', default=str(ROOT)); ap.add_argument('--remote-work', default=REMOTE)
    ap.add_argument('--local-work', default=str(Path.home()/'work/split_gamma_run'))
    ap.add_argument('--prev-work', default=str(Path.home()/'work/split_gamma_prev'))
    ap.add_argument('--partition', default='cpu192-mem-64G', help='partition for the disp sbatch (user approved A: cpu192-mem-64G)')
    a=ap.parse_args()
    repo=Path(a.repo); lwork=Path(a.local_work); prev=Path(a.prev_work)
    LOG=lwork/'pipeline_log.txt'
    def log(m):
        s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True)
        with open(LOG,'a') as f: f.write(s+'\n')
    def sh(cmd, timeout=200):
        r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
        return r.returncode, r.stdout.strip(), r.stderr.strip()
    def die(m): log('STOP: '+m); sys.exit(2)
    man=json.load(open(lwork/'manifest.json')); cfgs=list(man['configs'])
    def remote_ready(name, pat, n_exp):
        rc,out,_=sh(f"cd ~/{a.remote_work} && grep -l 'General timing' {name}/{pat} 2>/dev/null | wc -l")
        try: return int(out or 0) >= n_exp
        except Exception: return False
    def queue_names():
        rc,out,_=sh("squeue -u $USER -t R,PD -h -o '%.24j'")
        return set(out.split()) if out else set()
    # ---- 0. wait refs
    log('=== stage 0: wait 7 ref runs')
    while True:
        done=[c for c in cfgs if (lwork/c/'ref'/'OUTCAR').exists() and 'General timing' in (lwork/c/'ref'/'OUTCAR').read_text(errors='ignore')]
        if len(done)==len(cfgs): break
        # remote check
        rem={c: remote_ready(c,'ref/OUTCAR',1) for c in cfgs}
        if all(rem.values()): break
        q=queue_names()
        if not any(n.startswith('spref_') for n in q):
            if not all(rem.values()): die('ref jobs gone but not all finished: '+str([c for c in cfgs if not rem[c]]))
        log('  refs done: '+str([c for c in cfgs if rem[c]]))
        time.sleep(120)
    log('refs finished; pulling')
    for c in cfgs:
        subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',f'{HOST}:{a.remote_work}/{c}/ref/OUTCAR',str(lwork/c/'ref'/'OUTCAR')],check=True)
    # ---- 1. check refs
    r=subprocess.run([sys.executable,str(repo/'dft'/'split_gamma'/'check_refs.py'),'--repo',str(repo),'--work',str(lwork)],capture_output=True,text=True)
    log(r.stdout); 
    if r.returncode!=0: die('ref checks failed (see above); disp NOT submitted')
    log('=== stage 1: ref checks PASS; submit disp for '+str(cfgs))
    for c in cfgs:
        rc,out,err=sh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition} --job-name=spdisp_{c} run_config.sh {c} disp")
        log(f'  disp {c}: {out} {err}')
        m=re.search(r'Submitted batch job (\d+)',out)
        if not m: die(f'disp sbatch failed for {c}: {out} {err}')
        jid=m.group(1)
        rc2,q,_=sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP disp {c}: job={jid} squeue="{q.strip()}"')
    # ---- 3. wait disp
    log('=== stage 2: wait displaced runs')
    t0=time.time()
    while True:
        if time.time()-t0 > 12*3600: die('timeout waiting disp (12 h)')
        cnt={}
        for c in cfgs:
            rc,out,_=sh(f"cd ~/{a.remote_work} && grep -l 'General timing' {c}/disp-*/OUTCAR 2>/dev/null | wc -l")
            try: cnt[c]=int(out or 0)
            except Exception: cnt[c]=0
        n_exp={c: man['configs'][c]['n_disp'] for c in cfgs}
        if all(cnt[c]>=n_exp[c] for c in cfgs): break
        q=queue_names()
        if not any(n.startswith('spdisp_') for n in q):
            bad={c:cnt[c] for c in cfgs if cnt[c]<n_exp[c]}
            die(f'disp jobs gone but incomplete: {bad}')
        log('  disp done: '+str({c:f"{cnt[c]}/{n_exp[c]}" for c in cfgs}))
        time.sleep(300)
    log('all displaced runs finished; pulling OUTCARs')
    # ---- 4. pull & analyse
    r=subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes','--include=*/','--include=OUTCAR','--include=POSCAR','--include=displacements.json','--include=INCAR','--exclude=*',f'{HOST}:{a.remote_work}/',str(lwork)+'/'],capture_output=True,text=True)
    log('rsync rc=%d %s'%(r.returncode, r.stderr[-300:]))
    r=subprocess.run([sys.executable,str(repo/'dft'/'split_gamma'/'analyse_split.py'),'--repo',str(repo),'--work',str(lwork),'--prev-work',str(prev)],capture_output=True,text=True)
    log(r.stdout[-6000:]); 
    if r.returncode!=0: log(r.stderr[-1500:]); die('analyse_split failed / problems')
    log('=== SPLIT PIPELINE DONE (results_split.json + analyse_split.log in workdir)')
if __name__=='__main__':
    main()
