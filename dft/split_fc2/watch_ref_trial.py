#!/usr/bin/env python3
'''First-report watcher for the l0.5 ref trial: waits until job 6278766 is RUNNING and its SCF has
>= 2 iterations, then measures and logs:
  - job node(s), task/node distribution, vasp.log MPI errors;
  - available memory on every job node (srun --jobid --overlap -w <node> -n 1 free -m); min;
  - per-SCF-step wall time over a ~10 min window, compared with the FM_ctl ref (27 iterations in
    5:05:25 -> ~11.3 min/iteration); flags SLOW if > 1.5x;
  - SCF progress (iterations, last energies).
Writes <work>/ref_trial_report.txt and exits (so the report can be sent). No actions on the job.
'''
import re, subprocess, sys, time, argparse
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
HOST = "jzzn"
FMCTL_PER_ITER_MIN = (5 * 60 + 5.4) / 27.0      # 27 iterations in 5:05:25
JID = "6278766"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--remote-work", default="work/split_fc2_run")
    ap.add_argument("--local-work", default=str(Path.home() / "work/split_fc2_run"))
    ap.add_argument("--job", default=JID)
    ap.add_argument("--timeout-hours", type=float, default=40)
    a = ap.parse_args()
    lwork = Path(a.local_work)
    LOG = lwork / "ref_trial_report.txt"
    def log(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(LOG, "a") as f: f.write(s + "\n")
    def ssh(cmd, timeout=120):
        try:
            r = subprocess.run(["ssh", "-o", "BatchMode=yes", HOST, cmd], capture_output=True, text=True, timeout=timeout)
            return r.returncode, r.stdout, r.stderr
        except subprocess.TimeoutExpired:
            return None, "", "timeout"
    def state():
        rc, out, _ = ssh(f"sacct -j {a.job} -n -X -o State 2>/dev/null | head -1")
        return out.strip().split()[0] if (rc == 0 and out.strip()) else None
    def node():
        rc, out, _ = ssh(f"scontrol show job {a.job} 2>/dev/null")
        if rc != 0: return None
        m = re.search(r"(?<![A-Za-z])NodeList=(\S+)", out)
        return m.group(1) if m and m.group(1) not in ("(null)", "(None)") else None
    def tasks():
        rc, out, _ = ssh(f"scontrol show job {a.job} 2>/dev/null")
        n = re.search(r"NumTasks=(\d+)", out or ""); nn = re.search(r"NumNodes=(\d+)", out or "")
        return (nn.group(1) if nn else "?"), (n.group(1) if n else "?")
    def iters():
        rc, out, _ = ssh(f"grep -c 'Iteration' ~/{a.remote_work}/l0.5/ref/OUTCAR 2>/dev/null || true")
        try: return int(out.strip() or 0)
        except Exception: return 0
    def mem(node):
        rc, out, _ = ssh(f"srun --jobid={a.job} --overlap -w {node} -n 1 bash -c 'free -m' 2>/dev/null")
        m = re.search(r"Mem:\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out or "")
        if rc != 0 or not m: return None
        t, u, f, sh, bc, av = [int(x) for x in m.groups()]
        return {"total": t / 1024, "used": u / 1024, "avail": av / 1024}
    log(f"=== ref trial watcher for job {a.job} (FM_ctl ref: {FMCTL_PER_ITER_MIN:.1f} min/SCF iteration)")
    t0 = time.time()
    while True:
        if time.time() - t0 > a.timeout_hours * 3600:
            log("STOP: timeout waiting for the ref to start/iterate"); sys.exit(2)
        st = state(); nd = node()
        if st in ("FAILED", "CANCELLED", "TIMEOUT", "NODE_FAIL"):
            log(f"STOP: job {a.job} state={st} (see spinfc2-{a.job}.out / vasp.log)"); sys.exit(2)
        if st == "RUNNING" and nd:
            it = iters()
            if it >= 2: break
        log(f"  waiting: state={st} node={nd} iters={iters()}")
        time.sleep(120)
    nn, nt = tasks()
    log(f"job running: node={nd} nodes={nn} tasks={nt} state={st} iters={it}")
    # MPI errors in vasp.log + SCF progress
    rc, out, _ = ssh(f"grep -ciE 'error|abort|killed|MPI_|noticed' ~/{a.remote_work}/l0.5/ref/vasp.log 2>/dev/null || true")
    log(f"vasp.log error/MPI lines: {out.strip() or '0'}")
    rc, out, _ = ssh(f"tail -3 ~/{a.remote_work}/l0.5/ref/vasp.log 2>/dev/null")
    log("vasp.log tail: " + " | ".join(x.strip() for x in out.strip().splitlines()[-3:]))
    rc, out, _ = ssh(f"grep 'energy(sigma->0)' ~/{a.remote_work}/l0.5/ref/OUTCAR 2>/dev/null | tail -3")
    log("OUTCAR energies: " + " | ".join(x.strip() for x in out.strip().splitlines()[-3:]))
    # memory on the job node(s)
    nodes = [nd] if "," not in nd else nd.split(",")
    for x in nodes:
        m = mem(x)
        log(f"node memory {x}: " + ("FAILED to query" if not m else f"total {m['total']:.0f} GB, used {m['used']:.0f} GB, available {m['avail']:.0f} GB"))
    # per-SCF-step timing over a window
    t1 = time.time(); i1 = iters()
    log(f"timing window start: {time.strftime('%H:%M:%S')} iters={i1}")
    while True:
        time.sleep(60)
        i2 = iters()
        if i2 >= i1 + 2 or (i2 > i1 and time.time() - t1 > 900):
            break
        if time.time() - t1 > 2400:
            log("timing window timed out"); break
    dt = (time.time() - t1) / 60.0; di = max(i2 - i1, 1)
    per = dt / di
    ratio = per / FMCTL_PER_ITER_MIN
    log(f"timing window end: {time.strftime('%H:%M:%S')} iters={i2}; {di} iterations in {dt:.1f} min -> {per:.2f} min/iteration "
        f"(FM_ctl ref {FMCTL_PER_ITER_MIN:.2f} -> ratio {ratio:.2f}x) " + ("SLOW (>1.5x)" if ratio > 1.5 else "OK (<=1.5x)"))
    # test-only projections for the disp job (6 h vs 24 h); the decision is re-made after the ref finishes
    for t, nm in (("06:00:00", "spfc2t6"), ("24:00:00", "spfc2t24")):
        rc, out, _ = ssh(f"cd ~/{a.remote_work} && sbatch --test-only --partition=cpu192 --time={t} --job-name={nm} run_set.sh l0.5 disp 2>&1 | tail -1")
        log(f"test-only time={t}: {out.strip()}")
    log("=== REF TRIAL REPORT READY")
    sys.exit(0)


if __name__ == "__main__":
    main()
