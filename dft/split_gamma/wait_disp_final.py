#!/usr/bin/env python3
'''Final-stage waiter for the split-gamma test: wait until the 7 disp groups are complete
(resubmit-safe; reports incomplete if jobs vanish), pull OUTCARs, run analyse_split.py.
No submissions, no parameter changes.'''
import subprocess, sys, time, json
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent.parent
HOST='jzzn'
def main():
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo', default=str(ROOT)); ap.add_argument('--remote-work', default='work/split_gamma_run')
    ap.add_argument('--local-work', default=str(Path.home()/'work/split_gamma_run'))
    ap.add_argument('--prev-work', default=str(Path.home()/'work/split_gamma_prev'))
    ap.add_argument('--timeout-hours', type=float, default=10)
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
    n_exp={c: man['configs'][c]['n_disp'] for c in cfgs}
    log('=== final-stage: wait displaced runs')
    t0=time.time()
    while True:
        if time.time()-t0 > a.timeout_hours*3600: die('timeout waiting disp')
        cnt={}
        for c in cfgs:
            rc,out,_=sh(f"cd ~/{a.remote_work} && grep -l 'General timing' {c}/disp-*/OUTCAR 2>/dev/null | wc -l")
            try: cnt[c]=int(out or 0)
            except Exception: cnt[c]=0
        if all(cnt[c]>=n_exp[c] for c in cfgs): break
        rc,out,_=sh("squeue -u $USER -t R,PD -h -o '%.24j'")
        q=set(out.split()) if out else set()
        if not any(n.startswith('spdisp_') for n in q):
            bad={c:cnt[c] for c in cfgs if cnt[c]<n_exp[c]}
            die(f'disp jobs gone but incomplete: {bad}')
        log('  disp done: '+str({c:f"{cnt[c]}/{n_exp[c]}" for c in cfgs}))
        time.sleep(240)
    log('all displaced runs finished; pulling OUTCARs')
    r=subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes','--include=*/','--include=OUTCAR','--include=POSCAR','--include=displacements.json','--include=INCAR','--exclude=*',f'{HOST}:{a.remote_work}/',str(lwork)+'/'],capture_output=True,text=True)
    log('rsync rc=%d %s'%(r.returncode, r.stderr[-300:]))
    r=subprocess.run([sys.executable,str(repo/'dft'/'split_gamma'/'analyse_split.py'),'--repo',str(repo),'--work',str(lwork),'--prev-work',str(prev)],capture_output=True,text=True)
    log(r.stdout[-8000:])
    if r.returncode!=0:
        log(r.stderr[-1500:]); die('analyse_split failed / problems')
    log('=== SPLIT FINAL STAGE DONE')
if __name__=='__main__':
    main()
