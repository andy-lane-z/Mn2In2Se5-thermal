#!/usr/bin/env python3
'''Hardened DFT pipeline for the split_fc2 test (second step).

Fixes (2026-12-23, user review):
  - ssh/squeue return code is checked: a failed or timed-out query is skipped, no judgement made;
  - a job is considered gone only after TWO consecutive SUCCESSFUL queries show it absent;
  - a stopped disp job is resubmitted ONLY when a time-limit stop is confirmed (DUE TO TIME LIMIT in its
    output / state TIMEOUT); any other stop -> STOP and report; before resubmitting, a fresh successful query
    confirms no job of that set is queued/running;
  - l0.0 and l0.5 jobs are placed on different nodes (the second submission excludes the first job's node);
  - restart-safe: if disp jobs are already queued/running they are adopted, never re-submitted;
  - ref checks gate -> disp only if all pass.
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
    ap.add_argument("--max-resubmit", type=int, default=8)
    a = ap.parse_args()
    repo, lwork = Path(a.repo), Path(a.local_work)
    LOG = lwork / "pipeline_log.txt"
    STATE = lwork / "pipeline_state.json"
    def log(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(LOG, "a") as f: f.write(s + "\n")
    def die(m):
        log("STOP: " + m); sys.exit(2)
    def ssh(cmd, timeout=120):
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
               "echo NAMES=$(squeue -u $USER -t R,PD -h -o '%.24j' | tr '\\n' ','); "
               "echo IDS=$(squeue -u $USER -t R,PD -h -o '%.10i:%.24j' | tr '\\n' ','); "
               + "".join(f"echo DONE_{s}=$(grep -l 'General timing' {s}/disp-*/OUTCAR 2>/dev/null | wc -l); " for s in SETS)
               + "".join(f"echo REF_{s}=$(grep -l 'General timing' {s}/ref/OUTCAR 2>/dev/null | wc -l); " for s in SETS)
               + "echo END=1")
        rc, out, err = ssh(cmd)
        if rc != 0 or "END=1" not in out:
            return None
        d = {}
        for line in out.splitlines():
            if "=" in line:
                k, v = line.split("=", 1); d[k.strip()] = v.strip()
        try:
            ids = {}
            for tok in d.get("IDS", "").split(","):
                if ":" in tok:
                    i, n = tok.split(":", 1); ids[n.strip()] = i.strip()
            names = set(x.strip() for x in d["NAMES"].split(",") if x.strip())
            return {"names": names, "ids": ids,
                    "done": {s: int(d[f"DONE_{s}"]) for s in SETS},
                    "ref": {s: int(d[f"REF_{s}"]) for s in SETS}}
        except Exception:
            return None
    def job_field(jid, field):
        if not jid: return None
        rc, out, err = ssh(f"scontrol show job {jid} 2>/dev/null")
        if rc != 0: return None
        m = re.search(rf"(?<![A-Za-z]){field}=(\S+)", out)
        if not m or m.group(1) in ("(null)", "(None)"):
            return None
        return m.group(1)
    def job_node(jid):
        n = job_field(jid, "NodeList")
        if n: return n
        return job_field(jid, "SchedNodeList")
    def has_timelimit(jid):
        if not jid: return False
        rc, out, _ = ssh(f"grep -c 'DUE TO TIME LIMIT' ~/{a.remote_work}/spinfc2-{jid}.out 2>/dev/null || true")
        if rc == 0 and out.strip() not in ("", "0"):
            return True
        rc, out, _ = ssh(f"sacct -j {jid} -n -X -o State 2>/dev/null | head -1")
        return rc == 0 and "TIMEOUT" in out
    def submit(kind, s, exclude):
        name = ("spfc2_" if kind == "ref" else "spfc2d_") + s
        stage = "ref" if kind == "ref" else "disp"
        rc, out, err = ssh(f"cd ~/{a.remote_work} && sbatch --partition={a.partition} --exclude={exclude} "
                           f"--job-name={name} run_set.sh {s} {stage}")
        m = re.search(r"Submitted batch job (\d+)", out or "")
        if rc != 0 or not m:
            die(f"sbatch {kind} {s} failed: rc={rc} out={out!r} err={err!r}")
        log(f"  submitted {kind} {s}: job {m.group(1)} (exclude={exclude})")
        return m.group(1)

    # ---------------- stage 0: refs
    st = load_state()
    st.setdefault("ref", {}); st.setdefault("disp", {})
    log("=== stage 0: wait 2 ref runs (hardened: ssh/rc checked, 2-miss rule)")
    q = query()
    if q is None:
        die("initial query failed (ssh/squeue rc != 0)")
    for s in SETS:
        if f"spfc2_{s}" in q["ids"]:
            st["ref"][s] = q["ids"][f"spfc2_{s}"]
    save_state(st)
    log(f"  ref jobs: {st['ref']}; nodes: " + str({s: job_node(st['ref'].get(s)) for s in SETS}))
    miss = {s: 0 for s in SETS}
    while True:
        q = query()
        if q is None:
            log("  query failed/timeout -> skip round"); time.sleep(300); continue
        if all(q["ref"][s] >= 1 for s in SETS):
            break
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
            if has_timelimit(jid):
                q2 = query()
                if q2 is None or f"spfc2_{s}" in q2["names"]:
                    log("  resubmit postponed (query failed or job present)"); continue
                other = [job_node(st["ref"].get(o)) for o in SETS if o != s and st["ref"].get(o)]
                other = [x for x in other if x]
                excl = a.exclude + ("," + ",".join(other) if other else "")
                st["ref"][s] = submit("ref", s, excl); save_state(st); miss[s] = 0
            else:
                die(f"ref {s} left the queue without finishing (job {jid}); not a time-limit stop")
        log("  refs done: " + str({s: q["ref"][s] for s in SETS}))
        time.sleep(300)
    log("refs finished; pulling OUTCARs")
    for s in SETS:
        subprocess.run(["rsync", "-az", "-e", "ssh -o BatchMode=yes", f"{HOST}:{a.remote_work}/{s}/ref/OUTCAR",
                        str(lwork / s / "ref" / "OUTCAR")], check=True)
    r = subprocess.run([sys.executable, str(repo / "dft" / "split_fc2" / "check_refs.py"), "--repo", str(repo), "--work", str(lwork)], capture_output=True, text=True)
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
            # state says submitted earlier but job not in queue and not time-limited: let the wait loop decide
            log(f"  disp {s} recorded job {st['disp'][s]} not in queue; wait loop will confirm")
            continue
        to_submit.append(s)
    for s in to_submit:
        other_nodes = []
        for o in SETS:
            if o == s: continue
            jid = st["disp"].get(o) or st["ref"].get(o)
            if jid:
                nd = job_node(jid)
                if nd: other_nodes.append(nd)
        excl = a.exclude + ("," + ",".join(other_nodes) if other_nodes else "")
        jid = submit("disp", s, excl); st["disp"][s] = jid; save_state(st)
        # wait until this job's node is known, so the next one can exclude it
        if len(to_submit) > 1:
            for _ in range(60):
                nd = job_node(jid)
                if nd: log(f"  disp {s} node: {nd}"); break
                time.sleep(60)
    save_state(st)
    # node separation check
    nodes = {s: job_node(st["disp"].get(s)) for s in SETS}
    log(f"  disp job nodes: {nodes}")
    if nodes["l0.0"] and nodes["l0.5"] and nodes["l0.0"] == nodes["l0.5"]:
        die(f"both disp jobs on the same node {nodes['l0.0']} (memory would overflow); not proceeding")

    # ---------------- stage 3: wait disp
    log("=== stage 2: wait displaced runs (9 frames each; resubmit only on confirmed time limit)")
    n_sub = 0; t0 = time.time()
    miss = {s: 0 for s in SETS}
    while True:
        if time.time() - t0 > 6 * 24 * 3600: die("timeout waiting disp (6 d)")
        q = query()
        if q is None:
            log("  query failed/timeout -> skip round"); time.sleep(300); continue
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
            if not has_timelimit(jid):
                rc, out, _ = ssh(f"tail -3 ~/{a.remote_work}/spinfc2-{jid}.out 2>/dev/null; sacct -j {jid} -n -X -o State,ExitCode,Elapsed 2>/dev/null | head -1")
                die(f"disp {s} stopped (job {jid}) and it is NOT a time-limit stop: {out.strip()}")
            if n_sub >= a.max_resubmit: die(f"too many resubmissions ({n_sub}): {q['done']}")
            q2 = query()
            if q2 is None or f"spfc2d_{s}" in q2["names"]:
                log("  resubmit postponed (query failed or job present)"); continue
            other_nodes = []
            for o in SETS:
                if o == s: continue
                jid2 = st["disp"].get(o) or st["ref"].get(o)
                if jid2:
                    nd = job_node(jid2)
                    if nd: other_nodes.append(nd)
            excl = a.exclude + ("," + ",".join(other_nodes) if other_nodes else "")
            log(f"  disp {s} stopped by TIME LIMIT (job {jid}); resubmitting (attempt {n_sub+1})")
            jid_new = submit("disp", s, excl); st["disp"][s] = jid_new; save_state(st)
            n_sub += 1; miss[s] = 0
            for _ in range(60):
                nd = job_node(jid_new)
                if nd: log(f"  resubmitted disp {s} node: {nd}"); break
                time.sleep(60)
        log("  disp done: " + str(q["done"]))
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
