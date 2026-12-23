#!/usr/bin/env python3
'''Gated DFT pipeline for the split_fc2 test (second step):
  0. wait for the 2 ref jobs (spfc2_l0.0, spfc2_l0.5);
  1. pull ref OUTCARs, run check_refs.py -> if any gate fails: STOP (no disp submitted);
  2. submit disp for l0.0 and l0.5 (sbatch --partition=<mem-64G> --exclude=cu96,cu97 run_set.sh <set> disp);
  3. wait until all 9 frames of both sets have "General timing"; on a time-limit stop resubmit the same command
     (run_set.sh skips finished runs); on any other stop: STOP; at most 6 resubmissions;
  4. pull OUTCARs, run analyse_split_fc2.py.
Any failed gate: STOP and report; no parameter/setting change.
'''
import argparse, json, re, subprocess, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
HOST = "jzzn"
SETS = ["l0.0", "l0.5"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--remote-work", default="work/split_fc2_run")
    ap.add_argument("--local-work", default=str(Path.home() / "work/split_fc2_run"))
    ap.add_argument("--step1-work", default=str(Path.home() / "work/split_gamma_run"))
    ap.add_argument("--partition", default="cpu192-mem-64G")
    ap.add_argument("--exclude", default="cu96,cu97")
    ap.add_argument("--max-resubmit", type=int, default=6)
    a = ap.parse_args()
    repo, lwork = Path(a.repo), Path(a.local_work)
    LOG = lwork / "pipeline_log.txt"
    def log(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(LOG, "a") as f: f.write(s + "\n")
    def sh(cmd, timeout=200):
        r = subprocess.run(["ssh", "-o", "BatchMode=yes", HOST, cmd], capture_output=True, text=True, timeout=timeout)
        return r.returncode, r.stdout.strip(), r.stderr.strip()
    def die(m): log("STOP: " + m); sys.exit(2)
    def qnames():
        rc, out, _ = sh("squeue -u $USER -t R,PD -h -o '%.24j'")
        return set(out.split()) if out else set()
    def done_count(s, pat, n):
        rc, out, _ = sh(f"cd ~/{a.remote_work} && grep -l 'General timing' {s}/{pat} 2>/dev/null | wc -l")
        try: return int(out or 0)
        except Exception: return 0

    # ---- 0 wait refs
    log("=== stage 0: wait 2 ref runs")
    while True:
        d = {s: done_count(s, "ref/OUTCAR", 1) for s in SETS}
        if all(d[s] >= 1 for s in SETS): break
        q = qnames()
        if not any(n.startswith("spfc2_") for n in q):
            die("ref jobs gone but not finished: " + str([s for s in SETS if d[s] < 1]))
        log("  refs done: " + str(d))
        time.sleep(300)
    log("refs finished; pulling OUTCARs")
    for s in SETS:
        subprocess.run(["rsync", "-az", "-e", "ssh -o BatchMode=yes", f"{HOST}:{a.remote_work}/{s}/ref/OUTCAR", str(lwork / s / "ref" / "OUTCAR")], check=True)
    # ---- 1 check refs
    r = subprocess.run([sys.executable, str(repo / "dft" / "split_fc2" / "check_refs.py"), "--repo", str(repo), "--work", str(lwork)], capture_output=True, text=True)
    log(r.stdout)
    if r.returncode != 0:
        log(r.stderr[-500:]); die("ref checks failed; disp NOT submitted")
    log("=== stage 1: ref checks PASS; submit disp")
    for s in SETS:
        rc, out, err = sh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition} --exclude={a.exclude} --job-name=spfc2d_{s} run_set.sh {s} disp")
        log(f"  disp {s}: {out} {err}")
        if "Submitted batch job" not in out:
            die(f"disp sbatch failed for {s}: {out} {err}")
    # ---- 3 wait disp
    log("=== stage 2: wait displaced runs (9 frames each)")
    n_sub = 0; t0 = time.time()
    while True:
        if time.time() - t0 > 5 * 24 * 3600: die("timeout waiting disp (5 d)")
        d = {s: done_count(s, "disp-*/OUTCAR", 9) for s in SETS}
        if all(d[s] >= 9 for s in SETS): break
        q = qnames()
        if not any(n.startswith("spfc2d_") for n in q):
            n_sub += 1
            # show last lines of the job outputs for the record
            rc, out, _ = sh(f"cd ~/{a.remote_work} && for f in $(ls -t spinfc2-*.out 2>/dev/null | head -6); do echo \"## $f\"; tail -2 $f; done")
            log("  disp jobs left the queue; last job outputs:\n" + "\n".join("    " + x for x in out.splitlines()[-12:]))
            if n_sub > a.max_resubmit: die(f"disp stopped {n_sub} times; giving up: {d}")
            log(f"  resubmitting disp (attempt {n_sub})")
            for s in SETS:
                if d[s] >= 9: continue
                rc, out, err = sh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition} --exclude={a.exclude} --job-name=spfc2d_{s} run_set.sh {s} disp")
                log(f"    resubmit disp {s}: {out} {err}")
        log("  disp done: " + str(d))
        time.sleep(300)
    log("all disp finished; pulling OUTCARs")
    r = subprocess.run(["rsync", "-az", "-e", "ssh -o BatchMode=yes",
                        "--include=*/", "--include=OUTCAR", "--include=POSCAR", "--include=displacements.json", "--include=INCAR", "--exclude=*",
                        f"{HOST}:{a.remote_work}/", str(lwork) + "/"], capture_output=True, text=True)
    log("rsync rc=%d %s" % (r.returncode, r.stderr[-300:]))
    r = subprocess.run([sys.executable, str(repo / "dft" / "split_fc2" / "analyse_split_fc2.py"),
                        "--repo", str(repo), "--work", str(lwork), "--step1-work", a.step1_work], capture_output=True, text=True)
    log(r.stdout[-8000:])
    if r.returncode != 0:
        log(r.stderr[-1500:]); die("analyse_split_fc2 failed / problems")
    log("=== SPLIT_FC2 DFT PIPELINE DONE")


if __name__ == "__main__":
    main()
