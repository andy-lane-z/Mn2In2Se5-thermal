#!/usr/bin/env python3
'''Hardened DFT pipeline for the split_fc2 test. v5 (2026-12-23, user review).

  - --sets default l0.5 (l0.0 cancelled; inputs kept, never waited for);
  - ref (8 h request): if it hits its time limit WITHOUT finishing -> STOP & report with iteration count and
    energy change; refs are NEVER resubmitted;
  - after ref checks pass: disp mode is decided from two --test-only projections (6 h frame job vs 24 h single
    job, made after the ref finishes): if the 6 h job starts >= 12 h earlier -> split into 9 frame jobs
    (run_set.sh <set> disp disp-01..disp-09, 6 h each); otherwise keep one 24 h job;
    split frames are tracked per frame, never two jobs for the same frame, and a frame that hits its 6 h limit
    without finishing stops the pipeline and is reported (no resubmit); the single 24 h job is resubmitted
    only on a confirmed time limit;
  - --partition default cpu192; --exclude optional; --nodes/--ntasks-per-node only when --nodes > 1;
  - squeue failure is not swallowed (J=$(squeue ...) || exit 8); failed/timed-out query skips the round;
  - before judging a job gone: sacct state; RUNNING/PENDING/... -> skip round; gone only after two consecutive
    successful queries;
  - node-memory check once per job (all job nodes, minimum), once its SCF has >= 2 iterations; warn if < 20 GB;
  - restart-safe adoption of queued/running jobs; check_refs.py / analyse_split_fc2.py get --sets.
'''
import argparse, json, re, subprocess, sys, time
from datetime import datetime
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
HOST = "jzzn"
SETS = ["l0.5"]
FRAMES = [f"disp-{i:02d}" for i in range(1, 10)]
ALIVE = ("RUNNING", "PENDING", "COMPLETING", "CONFIGURING", "SUSPENDED", "REQUEUED", "RESIZING")


def expand_nodes(nl):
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
    ap.add_argument("--frame-time", default="06:00:00")
    ap.add_argument("--split-gap-hours", type=float, default=12.0)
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
               + "".join(f"echo FRM_{s}_{i + 1:02d}=$(grep -l 'General timing' {s}/disp-{i + 1:02d}/OUTCAR 2>/dev/null | wc -l); "
                         for s in SETS for i in range(9))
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
                    "ref": {s: int(d[f"REF_{s}"]) for s in SETS},
                    "frames": {s: {i: int(d[f"FRM_{s}_{i:02d}"]) for i in range(1, 10)} for s in SETS}}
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
    def iterations(glob):
        rc, out, _ = ssh(f"cat ~/{a.remote_work}/{glob} 2>/dev/null | grep -c 'Iteration' || true")
        try: return int(out.strip() or 0)
        except Exception: return None
    def energies(glob):
        rc, out, _ = ssh(f"grep 'energy(sigma->0)' ~/{a.remote_work}/{glob} 2>/dev/null | tail -3")
        return " | ".join(x.strip() for x in out.strip().splitlines()) if rc == 0 else ""
    def submit_raw(kind, s, name, time_str, frame=None):
        stage = "ref" if kind == "ref" else "disp"
        exc = f" --exclude={a.exclude}" if a.exclude else ""
        extra = ""
        if a.nodes > 1:
            npn = a.ntasks_per_node if a.ntasks_per_node else (48 // a.nodes)
            extra = f" --nodes={a.nodes} --ntasks=48 --ntasks-per-node={npn}"
        arg = f" {frame}" if frame else ""
        rc, out, err = ssh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition}{exc}{extra} --time={time_str} "
                           f"--job-name={name} run_set.sh {s} {stage}{arg}")
        m = re.search(r"Submitted batch job (\d+)", out or "")
        if rc != 0 or not m:
            die(f"sbatch {kind} {s} {name} failed: rc={rc} out={out!r} err={err!r}")
        log(f"  submitted {kind} {s}{' ' + frame if frame else ''}: job {m.group(1)} (name={name}, partition={a.partition}"
            f"{' exclude=' + a.exclude if a.exclude else ''}{' nodes=' + str(a.nodes) + ' ntasks-per-node=' + str(a.ntasks_per_node or 48 // a.nodes) if a.nodes > 1 else ''} time={time_str})")
        return m.group(1)
    def node_free_one(jid, node):
        rc, out, _ = ssh(f"srun --jobid={jid} --overlap -w {node} -n 1 bash -c 'free -m' 2>/dev/null")
        if rc != 0: return None
        m = re.search(r"Mem:\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out)
        if not m: return None
        total, used, free, shared, bc, avail = [int(x) for x in m.groups()]
        return {"total_GB": total / 1024, "used_GB": used / 1024, "free_GB": free / 1024, "avail_GB": avail / 1024}
    def check_mem_job(jid, label, glob):
        if not jid or jid in MEM_DONE: return
        nodes = job_nodes(jid)
        if not nodes: return
        stt = job_state(jid)
        if stt != "RUNNING": return
        it = iterations(glob)
        if it is None or it < 2: return
        MEM_DONE.add(jid)
        good = {}
        for nd in nodes:
            v = node_free_one(jid, nd)
            if v: good[nd] = v
        if not good:
            log(f"  node memory check ({label}, job {jid}, nodes {nodes}) failed (srun --overlap unavailable)")
            return
        avail = min(v["avail_GB"] for v in good.values())
        det = "; ".join(f"{nd}: total {v['total_GB']:.0f} GB, used {v['used_GB']:.0f} GB, available {v['avail_GB']:.0f} GB" for nd, v in good.items())
        log(f"  node memory ({label}, job {jid}, SCF iterations {it}): {det} ; min available = {avail:.0f} GB")
        if avail < 20:
            log(f"  WARNING: min available memory {avail:.0f} GB < 20 GB for {label} (job ~179 GB) -> report to user")
            st.setdefault("mem_warn", []).append({"label": label, "job": jid, "nodes": nodes, "avail_GB": avail})
            save_state(st)
    def test_only(s, time_str):
        rc, out, _ = ssh(f"cd ~/{a.remote_work} && sbatch --test-only --partition={a.partition} --time={time_str} "
                         f"--job-name=spfc2test run_set.sh {s} disp 2>&1 | tail -1")
        line = out.strip()
        m = re.search(r"to start at (\S+)", line)
        dt = None
        if m:
            try: dt = datetime.fromisoformat(m.group(1))
            except Exception: dt = None
        return dt, line

    st = load_state()
    st.setdefault("ref", {}); st.setdefault("disp", {}); st.setdefault("disp_mode", {}); st.setdefault("frames", {})
    log(f"=== SPLIT_FC2 pipeline v5 start: sets={SETS} partition={a.partition!r} exclude={a.exclude!r} "
        f"nodes={a.nodes} ref_time={a.ref_time} disp_time={a.disp_time} frame_time={a.frame_time} remote=~/{a.remote_work}")

    # ---------------- stage 0: refs (no resubmission on time limit!)
    log(f"=== stage 0: wait {len(SETS)} ref run(s): {SETS}")
    q = query()
    if q is None: die("initial query failed (ssh/squeue rc != 0)")
    for s in SETS:
        jid = q["ids"].get(f"spfc2_{s}")
        if jid: st["ref"][s] = jid
    save_state(st)
    log(f"  ref jobs: {st['ref']}; nodes: " + str({s: job_node(st['ref'].get(s)) for s in SETS}))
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
            it = iterations(f"{s}/ref/OUTCAR"); en = energies(f"{s}/ref/OUTCAR")
            if has_timelimit(jid):
                die(f"ref {s} reached its time limit WITHOUT finishing (job {jid}, state={stt}); iters={it}; energies: {en}; "
                    f"refs are NOT resubmitted -> stop and report")
            die(f"ref {s} stopped (job {jid}, state={stt}) and it is NOT a time-limit stop; iters={it}; energies: {en}")
        for s in SETS:
            check_mem_job(st["ref"].get(s), f"ref {s}", f"{s}/ref/OUTCAR")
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

    # ---------------- stage 2: decide disp mode (test-only, made now, after the ref finished), submit/adopt
    q = query()
    if q is None: die("query failed before disp submission")
    for s in SETS:
        if str(st["disp_mode"].get(s)) in ("split", "single"):
            log(f"  disp mode for {s} already decided: {st['disp_mode'][s]}")
            continue
        t6, l6 = test_only(s, a.frame_time)
        t24, l24 = test_only(s, a.disp_time)
        log(f"  test-only {a.frame_time}: {l6}")
        log(f"  test-only {a.disp_time}: {l24}")
        split = bool(t6 and t24 and (t24 - t6).total_seconds() >= a.split_gap_hours * 3600)
        st["disp_mode"][s] = "split" if split else "single"
        log(f"  disp mode for {s}: {st['disp_mode'][s]} (6 h starts >= {a.split_gap_hours:g} h earlier than 24 h -> split)")
        save_state(st)
    to_submit = []
    for s in SETS:
        if st["disp_mode"][s] == "single":
            if q["done"][s] >= 9: continue
            if f"spfc2d_{s}" in q["names"]:
                jid = q["ids"].get(f"spfc2d_{s}")
                if jid: st["disp"][s] = jid; save_state(st)
                log(f"  disp {s} already queued/running (job {st['disp'].get(s)}); adopting")
                continue
            if st["disp"].get(s):
                log(f"  disp {s} recorded job {st['disp'][s]} not in queue; wait loop will confirm")
                continue
            to_submit.append(("single", s, None))
        else:
            st.setdefault("frames", {}).setdefault(s, {})
            for i, fr in enumerate(FRAMES, 1):
                if q["frames"][s][i] >= 1: continue
                nm = f"spfc2d_{s}_f{i:02d}"
                if nm in q["names"]:
                    jid = q["ids"].get(nm)
                    if jid: st["frames"][s][fr] = jid; save_state(st)
                    log(f"  disp {s} {fr} already queued/running (job {st['frames'][s].get(fr)}); adopting")
                    continue
                if st["frames"][s].get(fr):
                    log(f"  disp {s} {fr} recorded job {st['frames'][s][fr]} not in queue; wait loop will confirm")
                    continue
                to_submit.append(("split", s, fr))
    for mode, s, fr in to_submit:
        if mode == "single":
            jid = submit_raw("disp", s, f"spfc2d_{s}", a.disp_time)
            st["disp"][s] = jid
        else:
            i = FRAMES.index(fr) + 1
            jid = submit_raw("disp", s, f"spfc2d_{s}_f{i:02d}", a.frame_time, frame=fr)
            st["frames"].setdefault(s, {})[fr] = jid
        save_state(st)
    save_state(st)

    # ---------------- stage 3: wait disp
    log("=== stage 2: wait displaced runs (split frames or single job; decisions logged above)")
    n_sub = 0; t0 = time.time()
    miss = {}
    while True:
        if time.time() - t0 > 14 * 24 * 3600: die("timeout waiting disp (14 d)")
        q = query()
        if q is None:
            log("  query failed/timeout (squeue/ssh rc != 0) -> skip round"); time.sleep(300); continue
        # build the job list
        jobs = []
        for s in SETS:
            if st["disp_mode"][s] == "single":
                jobs.append({"key": (s, None), "s": s, "frame": None, "name": f"spfc2d_{s}",
                             "glob": f"{s}/disp-*/OUTCAR", "done": q["done"][s] >= 9, "jid": st["disp"].get(s)})
            else:
                for i, fr in enumerate(FRAMES, 1):
                    jobs.append({"key": (s, fr), "s": s, "frame": fr, "name": f"spfc2d_{s}_f{i:02d}",
                                 "glob": f"{s}/{fr}/OUTCAR", "done": q["frames"][s][i] >= 1,
                                 "jid": st["frames"].get(s, {}).get(fr)})
        if all(j["done"] for j in jobs): break
        for j in jobs:
            key = j["key"]
            if j["done"]:
                miss[key] = 0; continue
            if j["name"] in q["names"]:
                if j["name"] in q["ids"]:
                    if j["frame"] is None: st["disp"][j["s"]] = q["ids"][j["name"]]
                    else: st["frames"].setdefault(j["s"], {})[j["frame"]] = q["ids"][j["name"]]
                    j["jid"] = q["ids"][j["name"]]; save_state(st)
                miss[key] = 0; continue
            miss[key] = miss.get(key, 0) + 1
            label = f"{j['s']} {j['frame']}" if j["frame"] else j["s"]
            if miss[key] < 2:
                log(f"  disp {label} absent once (successful query); waiting for second confirmation"); continue
            jid = j["jid"]; stt = job_state(jid)
            if stt is None:
                log(f"  disp {label} absent twice but sacct state unknown (job {jid}) -> skip round"); continue
            if stt in ALIVE:
                log(f"  disp {label} absent from squeue but sacct state={stt} (job {jid}) -> still alive, skip round")
                miss[key] = 0; continue
            it = iterations(j["glob"]); en = energies(j["glob"])
            if not has_timelimit(jid):
                rc, out, _ = ssh(f"tail -3 ~/{a.remote_work}/spinfc2-{jid}.out 2>/dev/null")
                die(f"disp {label} stopped (job {jid}, state={stt}) and it is NOT a time-limit stop; iters={it}; "
                    f"energies: {en}; tail: {out.strip()[-250:]}")
            if j["frame"] is not None:
                die(f"disp {label} reached its {a.frame_time} time limit WITHOUT finishing (job {jid}, state={stt}); "
                    f"iters={it}; energies: {en}; split frames are NOT resubmitted -> stop and report")
            # single 24 h job: one resubmission on confirmed time limit
            if n_sub >= a.max_resubmit: die(f"too many resubmissions ({n_sub}): {[ (x['name'], x['done']) for x in jobs ]}")
            q2 = query()
            if q2 is None or j["name"] in q2["names"]:
                log("  resubmit postponed (query failed or job present)"); continue
            log(f"  disp {label} stopped by TIME LIMIT (job {jid}, state={stt}; iters={it}); resubmitting (attempt {n_sub+1})")
            jid_new = submit_raw("disp", j["s"], j["name"], a.disp_time)
            st["disp"][j["s"]] = jid_new; j["jid"] = jid_new; save_state(st); n_sub += 1; miss[key] = 0
        for j in jobs:
            if not j["done"]:
                check_mem_job(j["jid"], (f"disp {j['s']} {j['frame']}" if j["frame"] else f"disp {j['s']}"), j["glob"])
        log("  disp done: " + str({(j["frame"] or j["s"]): j["done"] for j in jobs}))
        time.sleep(240)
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
