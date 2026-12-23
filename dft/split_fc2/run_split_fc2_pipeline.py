#!/usr/bin/env python3
'''Hardened DFT pipeline for the split_fc2 test. v4 (2026-12-23, user: only l0.5; dual-node trial fallback).

  - --sets default l0.5 (l0.0 cancelled 2026-12-23; its inputs are kept on disk, never waited for);
  - --partition default cpu192; the actual partition / node / time settings are logged;
  - ref submission: --time=<ref-time> (default 08:00:00); disp: --time=<disp-time> (default 24:00:00);
    --nodes/--ntasks-per-node passed only when --nodes > 1 (dual-node trial; run_set.sh uses $SLURM_NTASKS=48);
  - squeue failure is NOT swallowed (J=$(squeue ...) || exit 8); failed/timed-out query skips the round;
  - before judging a job gone: sacct state; RUNNING/PENDING/... -> skip round;
  - job counted gone only after two consecutive successful queries; resubmit ONLY on confirmed time limit;
  - same-node: warning only (when >1 set);
  - node-memory check once per job when SCF has >= 2 iterations: all nodes of the job (NodeList expanded),
    free -m via srun --jobid --overlap -w <node>; logs each node and the minimum; warns if min < 20 GB;
  - restart-safe adoption of queued/running jobs;
  - ref checks gate -> disp only if all pass; check_refs.py / analyse_split_fc2.py get --sets.
'''
import argparse, json, re, subprocess, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
HOST = "jzzn"
SETS = ["l0.5"]
ALIVE = ("RUNNING", "PENDING", "COMPLETING", "CONFIGURING", "SUSPENDED", "REQUEUED", "RESIZING")


def expand_nodes(nl):
    '''"cu46" / "cu46,cu47" / "cu[46-47]" / "cu[46,48]" -> list of node names'''
    out = []
    for part in nl.split(","):
        m = re.match(r"^(.*)\[([0-9,\-]+)\]$", part.strip())
        if not m:
            out.append(part.strip()); continue
        pre, spec = m.group(1), m.group(2)
        for tok in spec.split(","):
            if "-" in tok:
                a, b = tok.split("-"); out += [f"{pre}{i}" for i in range(int(a), int(b) + 1)]
            else:
                out.append(f"{pre}{tok}")
    return [x for x in out if x]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--remote-work", default="work/split_fc2_run")
    ap.add_argument("--local-work", default=str(Path.home() / "work/split_fc2_run"))
    ap.add_argument("--step1-work", default=str(Path.home() / "work/split_gamma_run"))
    ap.add_argument("--sets", nargs="+", default=["l0.5"])
    ap.add_argument("--partition", default="cpu192")
    ap.add_argument("--exclude", default="")
    ap.add_argument("--nodes", type=int, default=1)
    ap.add_argument("--ntasks-per-node", type=int, default=0)
    ap.add_argument("--ref-time", default="08:00:00")
    ap.add_argument("--disp-time", default="24:00:00")
    ap.add_argument("--max-resubmit", type=int, default=8)
    a = ap.parse_args()
    global SETS
    SETS = list(a.sets)
    repo, lwork = Path(a.repo), Path(a.local_work)
    LOG = lwork / "pipeline_log.txt"
    STATE = lwork / "pipeline_state.json"
    MEM_DONE = set()
    def log(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(LOG, "a") as f: f.write(s + "\n")
    def die(m):
        log("STOP: " + m); sys.exit(2)
    def ssh(cmd, timeout=150):
        try:
            r = subprocess.run(["ssh", "-o", "BatchMode=yes", HOST, cmd], capture_output=True, text=True, timeout=timeout)
            return r.returncode, r.stdout, r.stderr
        except subprocess.TimeoutExpired:
            return None, "", "timeout"
    def load_state():
        try: return json.loads(STATE.read_text())
        except Exception: return {}
    def save_state(st):
        STATE.write_text(json.dumps(st, indent=1))
    def query():
        cmd = (f"cd ~/{a.remote_work} 2>/dev/null || exit 9; "
               "J=$(squeue -u $USER -t R,PD -h -o '%.10i:%.24j') || exit 8; "
               "echo JOBLINES_BEGIN; printf '%s\\n' \"$J\"; echo JOBLINES_END; "
               + "".join(f"echo DONE_{s}=$(grep -l 'General timing' {s}/disp-*/OUTCAR 2>/dev/null | wc -l); " for s in SETS)
               + "".join(f"echo REF_{s}=$(grep -l 'General timing' {s}/ref/OUTCAR 2>/dev/null | wc -l); " for s in SETS)
               + "echo END=1")
        rc, out, err = ssh(cmd)
        if rc != 0 or "END=1" not in out or "JOBLINES_BEGIN" not in out or "JOBLINES_END" not in out:
            return None
        body = out.split("JOBLINES_BEGIN", 1)[1].split("JOBLINES_END", 1)[0]
        ids, names = {}, set()
        for ln in body.splitlines():
            ln = ln.strip()
            if ":" in ln:
                i, n = ln.split(":", 1)
                i, n = i.strip(), n.strip()
                if i and n:
                    ids[n] = i; names.add(n)
        tail = out.split("JOBLINES_END", 1)[1]
        d = {}
        for line in tail.splitlines():
            if "=" in line:
                k, v = line.split("=", 1); d[k.strip()] = v.strip()
        try:
            return {"names": names, "ids": ids,
                    "done": {s: int(d[f"DONE_{s}"]) for s in SETS},
                    "ref": {s: int(d[f"REF_{s}"]) for s in SETS}}
        except Exception:
            return None
    def job_field(jid, field):
        if not jid: return None
        rc, out, _ = ssh(f"scontrol show job {jid} 2>/dev/null")
        if rc != 0: return None
        m = re.search(rf"(?<![A-Za-z]){field}=(\S+)", out)
        if not m or m.group(1) in ("(null)", "(None)"):
            return None
        return m.group(1)
    def job_node(jid):
        return job_field(jid, "NodeList")
    def job_nodes(jid):
        n = job_node(jid)
        return expand_nodes(n) if n else []
    def job_state(jid):
        if not jid: return None
        rc, out, _ = ssh(f"sacct -j {jid} -n -X -o State 2>/dev/null | head -1")
        if rc != 0: return None
        s = out.strip().split()
        return s[0] if s else None
    def has_timelimit(jid):
        if not jid: return False
        rc, out, _ = ssh(f"grep -c 'DUE TO TIME LIMIT' ~/{a.remote_work}/spinfc2-{jid}.out 2>/dev/null || true")
        if rc == 0 and out.strip() not in ("", "0"):
            return True
        stt = job_state(jid)
        return stt is not None and "TIMEOUT" in stt
    def submit(kind, s):
        name = ("spfc2_" if kind == "ref" else "spfc2d_") + s
        stage = "ref" if kind == "ref" else "disp"
        exc = f" --exclude={a.exclude}" if a.exclude else ""
        extra = ""
        if a.nodes > 1:
            npn = a.ntasks_per_node if a.ntasks_per_node else (48 // a.nodes)
            extra = f" --nodes={a.nodes} --ntasks=48 --ntasks-per-node={npn}"
        t = a.ref_time if kind == "ref" else a.disp_time
        rc, out, err = ssh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition}{exc}{extra} --time={t} --job-name={name} run_set.sh {s} {stage}")
        m = re.search(r"Submitted batch job (\d+)", out or "")
        if rc != 0 or not m:
            die(f"sbatch {kind} {s} failed: rc={rc} out={out!r} err={err!r}")
        log(f"  submitted {kind} {s}: job {m.group(1)} (partition={a.partition}{' exclude=' + a.exclude if a.exclude else ''}"
            f"{' nodes=' + str(a.nodes) + ' ntasks-per-node=' + str(a.ntasks_per_node or 48 // a.nodes) if a.nodes > 1 else ''} time={t})")
        return m.group(1)
    def iters(kind, s):
        pat = f"{s}/ref/OUTCAR" if kind == "ref" else f"{s}/disp-*/OUTCAR"
        rc, out, _ = ssh(f"cat ~/{a.remote_work}/{pat} 2>/dev/null | grep -c 'Iteration' || true")
        try: return int(out.strip() or 0)
        except Exception: return None
    def node_free_one(jid, node):
        rc, out, _ = ssh(f"srun --jobid={jid} --overlap -w {node} -n 1 bash -c 'free -m' 2>/dev/null")
        if rc != 0: return None
        m = re.search(r"Mem:\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out)
        if not m: return None
        total, used, free, shared, bc, avail = [int(x) for x in m.groups()]
        return {"total_GB": total / 1024, "used_GB": used / 1024, "free_GB": free / 1024, "avail_GB": avail / 1024}
    def maybe_check_mem(kind):
        '''one node-memory check per job (all nodes of the job; min), once its SCF has >= 2 iterations'''
        key = "spfc2_" if kind == "ref" else "spfc2d_"
        for s in SETS:
            jid = st[kind].get(s)
            if not jid or jid in MEM_DONE: continue
            nodes = job_nodes(jid)
            if not nodes: continue
            stt = job_state(jid)
            if stt != "RUNNING": continue
            it = iters(kind, s)
            if it is None or it < 2: continue
            MEM_DONE.add(jid)
            res = {nd: node_free_one(jid, nd) for nd in nodes}
            good = {nd: v for nd, v in res.items() if v}
            if not good:
                log(f"  node memory check ({kind} {s}, job {jid}, nodes {nodes}) failed (srun --overlap unavailable)")
                continue
            avail = min(v["avail_GB"] for v in good.values())
            det = "; ".join(f"{nd}: total {v['total_GB']:.0f} GB, used {v['used_GB']:.0f} GB, available {v['avail_GB']:.0f} GB" for nd, v in good.items())
            log(f"  node memory ({kind} {s}, job {jid}, SCF iterations {it}): {det} ; min available = {avail:.0f} GB")
            if avail < 20:
                log(f"  WARNING: min available memory {avail:.0f} GB < 20 GB for {kind} {s} (job uses ~179 GB) -> report to user")
                st.setdefault("mem_warn", []).append({"kind": kind, "set": s, "job": jid, "nodes": nodes, "avail_GB": avail})
                save_state(st)

    st = load_state()
    st.setdefault("ref", {}); st.setdefault("disp", {})
    log(f"=== SPLIT_FC2 pipeline v4 start: sets={SETS} partition={a.partition!r} exclude={a.exclude!r} "
        f"nodes={a.nodes} ntasks-per-node={a.ntasks_per_node or '-'} ref_time={a.ref_time} disp_time={a.disp_time} remote=~/{a.remote_work}")

    # ---------------- stage 0: refs
    log(f"=== stage 0: wait {len(SETS)} ref run(s): {SETS}")
    q = query()
    if q is None: die("initial query failed (ssh/squeue rc != 0)")
    for s in SETS:
        jid = q["ids"].get(f"spfc2_{s}")
        if jid: st["ref"][s] = jid
    save_state(st)
    log(f"  ref jobs: {st['ref']}; nodes: " + str({s: job_node(st['ref'].get(s)) for s in SETS}))
    ns = [job_node(st["ref"].get(s)) for s in SETS]
    ns = [x for x in ns if x]
    if len(SETS) > 1 and len(ns) == len(SETS) and len(set(ns)) == 1:
        log(f"  WARNING: both ref jobs on the same node {ns[0]} (allowed on {a.partition}; node memory will be checked)")
    miss = {s: 0 for s in SETS}
    while True:
        q = query()
        if q is None:
            log("  query failed/timeout (squeue/ssh rc != 0) -> skip round"); time.sleep(300); continue
        if all(q["ref"][s] >= 1 for s in SETS): break
        for s in SETS:
            if q["ref"][s] >= 1:
                miss[s] = 0; continue
            if f"spfc2_{s}" in q["names"]:
                if f"spfc2_{s}" in q["ids"]:
                    st["ref"][s] = q["ids"][f"spfc2_{s}"]; save_state(st)
                miss[s] = 0; continue
            miss[s] += 1
            if miss[s] < 2:
                log(f"  ref {s} absent once (successful query); waiting for second confirmation"); continue
            jid = st["ref"].get(s)
            stt = job_state(jid)
            if stt is None:
                log(f"  ref {s} absent twice but sacct state unknown (job {jid}) -> skip round"); continue
            if stt in ALIVE:
                log(f"  ref {s} absent from squeue but sacct state={stt} (job {jid}) -> still alive, skip round")
                miss[s] = 0; continue
            if not has_timelimit(jid):
                die(f"ref {s} stopped (job {jid}, sacct state={stt}) and it is NOT a time-limit stop")
            q2 = query()
            if q2 is None or f"spfc2_{s}" in q2["names"]:
                log("  resubmit postponed (query failed or job present)"); continue
            st["ref"][s] = submit("ref", s); save_state(st); miss[s] = 0
        maybe_check_mem("ref")
        log("  refs done: " + str({s: q["ref"][s] for s in SETS}))
        time.sleep(300)
    log("refs finished; pulling OUTCARs")
    for s in SETS:
        subprocess.run(["rsync", "-az", "-e", "ssh -o BatchMode=yes", f"{HOST}:{a.remote_work}/{s}/ref/OUTCAR",
                        str(lwork / s / "ref" / "OUTCAR")], check=True)
    r = subprocess.run([sys.executable, str(repo / "dft" / "split_fc2" / "check_refs.py"),
                        "--repo", str(repo), "--work", str(lwork), "--sets"] + SETS, capture_output=True, text=True)
    log(r.stdout)
    if r.returncode != 0:
        log(r.stderr[-500:]); die("ref checks failed; disp NOT submitted")
    log("=== stage 1: ref checks PASS")

    # ---------------- stage 2: disp (adopt if already submitted, never re-submit)
    q = query()
    if q is None: die("query failed before disp submission")
    to_submit = []
    for s in SETS:
        if q["done"][s] >= 9: continue
        if f"spfc2d_{s}" in q["names"]:
            jid = q["ids"].get(f"spfc2d_{s}")
            if jid: st["disp"][s] = jid; save_state(st)
            log(f"  disp {s} already queued/running (job {st['disp'].get(s)}); adopting, not re-submitting")
            continue
        if st["disp"].get(s) and not has_timelimit(st["disp"][s]):
            log(f"  disp {s} recorded job {st['disp'][s]} not in queue; wait loop will confirm")
            continue
        to_submit.append(s)
    for s in to_submit:
        jid = submit("disp", s); st["disp"][s] = jid; save_state(st)
    save_state(st)
    nodes = {s: job_node(st["disp"].get(s)) for s in SETS}
    log(f"  disp job nodes: {nodes}")
    ns = [x for x in nodes.values() if x]
    if len(SETS) > 1 and len(ns) == len(SETS) and len(set(ns)) == 1:
        log(f"  WARNING: both disp jobs on the same node {ns[0]} (allowed on {a.partition}; node memory will be checked)")

    # ---------------- stage 3: wait disp
    log("=== stage 2: wait displaced runs (9 frames each; resubmit only on confirmed time limit)")
    n_sub = 0; t0 = time.time()
    miss = {s: 0 for s in SETS}
    while True:
        if time.time() - t0 > 10 * 24 * 3600: die("timeout waiting disp (10 d)")
        q = query()
        if q is None:
            log("  query failed/timeout (squeue/ssh rc != 0) -> skip round"); time.sleep(300); continue
        if all(q["done"][s] >= 9 for s in SETS): break
        for s in SETS:
            if q["done"][s] >= 9:
                miss[s] = 0; continue
            if f"spfc2d_{s}" in q["names"]:
                miss[s] = 0; continue
            miss[s] += 1
            if miss[s] < 2:
                log(f"  disp {s} absent once (successful query); waiting for second confirmation"); continue
            jid = st["disp"].get(s)
            stt = job_state(jid)
            if stt is None:
                log(f"  disp {s} absent twice but sacct state unknown (job {jid}) -> skip round"); continue
            if stt in ALIVE:
                log(f"  disp {s} absent from squeue but sacct state={stt} (job {jid}) -> still alive, skip round")
                miss[s] = 0; continue
            if not has_timelimit(jid):
                rc, out, _ = ssh(f"tail -3 ~/{a.remote_work}/spinfc2-{jid}.out 2>/dev/null")
                die(f"disp {s} stopped (job {jid}, sacct state={stt}) and it is NOT a time-limit stop; tail: {out.strip()[-300:]}")
            if n_sub >= a.max_resubmit: die(f"too many resubmissions ({n_sub}): {q['done']}")
            q2 = query()
            if q2 is None or f"spfc2d_{s}" in q2["names"]:
                log("  resubmit postponed (query failed or job present)"); continue
            log(f"  disp {s} stopped by TIME LIMIT (job {jid}, sacct state={stt}); resubmitting (attempt {n_sub+1})")
            jid_new = submit("disp", s); st["disp"][s] = jid_new; save_state(st)
            n_sub += 1; miss[s] = 0
        maybe_check_mem("disp")
        log("  disp done: " + str(q["done"]))
        time.sleep(300)
    log("all disp finished; pulling OUTCARs")
    r = subprocess.run(["rsync", "-az", "-e", "ssh -o BatchMode=yes",
                        "--include=*/", "--include=OUTCAR", "--include=POSCAR", "--include=displacements.json", "--include=INCAR", "--exclude=*",
                        f"{HOST}:{a.remote_work}/", str(lwork) + "/"], capture_output=True, text=True)
    log("rsync rc=%d %s" % (r.returncode, r.stderr[-300:]))
    r = subprocess.run([sys.executable, str(repo / "dft" / "split_fc2" / "analyse_split_fc2.py"),
                        "--repo", str(repo), "--work", str(lwork), "--step1-work", a.step1_work, "--sets"] + SETS, capture_output=True, text=True)
    log(r.stdout[-8000:])
    if r.returncode != 0:
        log(r.stderr[-1500:]); die("analyse_split_fc2 failed / problems")
    log("=== SPLIT_FC2 DFT PIPELINE DONE")


if __name__ == "__main__":
    main()
