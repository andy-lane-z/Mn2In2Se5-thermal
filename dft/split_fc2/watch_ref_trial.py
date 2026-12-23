#!/usr/bin/env python3
'''First-report watcher for the l0.5 ref trial (v2: timing from vasp.log DAV lines).

OUTCAR is buffered and its "Iteration" lines lag the SCF steps, so the per-SCF-step time is
measured from the DAV: lines of vasp.log (one per electronic step; FM_ctl reference: 27 DAV
lines in 5:05:25 -> 11.3 min/step, setup included). Waits until the job is RUNNING with >= 2
DAV lines, then measures memory on the node(s) and the DAV rate over a ~10-20 min window,
[--test-only 6 h / 24 h], and writes ref_trial_report.txt, then exits. No action on the job.
'''
import re, subprocess, sys, time, argparse
from pathlib import Path
HOST = "jzzn"
FMCTL_PER_ITER_MIN = (5 * 60 + 5.4) / 27.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--remote-work", default="work/split_fc2_run")
    ap.add_argument("--local-work", default=str(Path.home() / "work/split_fc2_run"))
    ap.add_argument("--job", default="6278766")
    ap.add_argument("--timeout-hours", type=float, default=40)
    ap.add_argument("--window-min", type=float, default=24.0)
    a = ap.parse_args()
    lwork = Path(a.local_work)
    OUT = lwork / "ref_trial_report.txt"
    def log(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(OUT, "a") as f: f.write(s + "\n")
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
    def dav():
        rc, out, _ = ssh(f"grep -c 'DAV:' ~/{a.remote_work}/l0.5/ref/vasp.log 2>/dev/null || true")
        try: return int(out.strip() or 0)
        except Exception: return 0
    def mem(nd):
        rc, out, _ = ssh(f"srun --jobid={a.job} --overlap -w {nd} -n 1 bash -c 'free -m' 2>/dev/null")
        m = re.search(r"Mem:\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out or "")
        if rc != 0 or not m: return None
        t, u, f, sh, bc, av = [int(x) for x in m.groups()]
        return {"total": t / 1024, "used": u / 1024, "avail": av / 1024}
    log(f"=== ref trial watcher v2 (DAV-based timing; FM_ctl ref {FMCTL_PER_ITER_MIN:.2f} min/SCF step from 27 DAV lines / 5:05:25)")
    t0 = time.time()
    while True:
        if time.time() - t0 > a.timeout_hours * 3600:
            log("STOP: timeout waiting for the ref to start/iterate"); sys.exit(2)
        st = state(); nd = node()
        if st in ("FAILED", "CANCELLED", "TIMEOUT", "NODE_FAIL"):
            log(f"STOP: job {a.job} state={st}"); sys.exit(2)
        if st == "RUNNING" and nd and dav() >= 2:
            break
        log(f"  waiting: state={st} node={nd} DAV={dav()}")
        time.sleep(120)
    nn, nt = tasks()
    log(f"job running: node={nd} nodes={nn} tasks={nt} state={st} DAV={dav()}")
    rc, out, _ = ssh(f"grep -ciE 'error|abort|killed|MPI_|noticed' ~/{a.remote_work}/l0.5/ref/vasp.log 2>/dev/null || true")
    log(f"vasp.log error/MPI lines: {out.strip() or '0'}")
    rc, out, _ = ssh(f"grep 'DAV:' ~/{a.remote_work}/l0.5/ref/vasp.log 2>/dev/null | tail -3")
    log("last DAV lines: " + " | ".join(x.strip() for x in out.strip().splitlines()))
    rc, out, _ = ssh(f"grep 'energy(sigma->0)' ~/{a.remote_work}/l0.5/ref/OUTCAR 2>/dev/null | tail -2")
    log("OUTCAR energies: " + " | ".join(x.strip() for x in out.strip().splitlines()))
    nodes = [nd] if "," not in nd else nd.split(",")
    for x in nodes:
        m = mem(x)
        log(f"node memory {x}: " + ("FAILED to query" if not m else f"total {m['total']:.0f} GB, used {m['used']:.0f} GB, available {m['avail']:.0f} GB"))
    t1 = time.time(); d1 = dav()
    log(f"timing window start: {time.strftime('%H:%M:%S')} DAV={d1}")
    while True:
        time.sleep(60)
        d2 = dav()
        el = (time.time() - t1) / 60.0
        if d2 >= d1 + 2 or (d2 > d1 and el >= 8.0) or el >= a.window_min:
            break
    dt = (time.time() - t1) / 60.0; dd = max(d2 - d1, 1)
    per = dt / dd
    ratio = per / FMCTL_PER_ITER_MIN
    log(f"timing: DAV {d1}->{d2} ({dd} electronic steps) in {dt:.1f} min -> {per:.2f} min/SCF-step "
        f"(FM_ctl {FMCTL_PER_ITER_MIN:.2f} -> ratio {ratio:.2f}x) " + ("SLOW (>1.5x)" if ratio > 1.5 else "OK (<=1.5x)"))
    for t, nm in (("06:00:00", "spfc2t6"), ("24:00:00", "spfc2t24")):
        rc, out, _ = ssh(f"cd ~/{a.remote_work} && sbatch --test-only --partition=cpu192 --time={t} --job-name={nm} run_set.sh l0.5 disp 2>&1 | tail -1")
        log(f"test-only time={t}: {out.strip()}")
    log("=== REF TRIAL REPORT READY")
    sys.exit(0)


if __name__ == "__main__":
    main()
