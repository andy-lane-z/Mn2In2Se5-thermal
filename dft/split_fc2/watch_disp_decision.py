#!/usr/bin/env python3
'''Watches the disp-mode decision of the l0.5-only pipeline: waits for the line
"disp mode for l0.5:" in pipeline_log.txt, then records the mode, the submitted
frame jobs (f01..f09) and exits so the result can be reported.
If the mode is single (unexpected), it says so; nothing is cancelled.'''
import argparse, re, subprocess, sys, time
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--local-work", default=str(Path.home() / "work" / "split_fc2_run"))
    ap.add_argument("--out", default=None)
    ap.add_argument("--timeout-hours", type=float, default=72)
    a = ap.parse_args()
    lwork = Path(a.local_work)
    LOG = lwork / "pipeline_log.txt"
    OUT = Path(a.out) if a.out else lwork / "disp_decision_report.txt"
    t0 = time.time()
    def logline(m):
        s = time.strftime("%m-%d %H:%M:%S ") + m
        print(s, flush=True)
        with open(OUT, "a") as f: f.write(s + "\n")
    logline("=== watching for disp-mode decision")
    while True:
        if time.time() - t0 > a.timeout_hours * 3600:
            logline("STOP: timeout waiting for disp decision"); sys.exit(2)
        txt = LOG.read_text(errors="ignore") if LOG.exists() else ""
        m = re.search(r"disp mode for (\S+): (split|single)", txt)
        if m:
            break
        # pipeline stopped?
        if "STOP:" in txt.split("=== SPLIT_FC2 pipeline")[-1]:
            logline("STOP: pipeline stopped before deciding disp mode; see pipeline_log.txt"); sys.exit(2)
        time.sleep(60)
    mode = m.group(2); line = m.group(0)
    idx = txt.rfind(line)
    tail = txt[idx:].splitlines()[:30]
    logline("decision line: " + line)
    logline("pipeline log around decision:\n" + "\n".join("    " + x for x in tail))
    if mode != "split":
        logline("UNEXPECTED: mode is single (--split-gap-hours=-999999 was expected to force split); report and stop")
        sys.exit(2)
    time.sleep(45)
    txt = LOG.read_text(errors="ignore")
    sub = [l for l in txt[txt.rfind(line):].splitlines() if "submitted disp" in l]
    logline("submitted disp jobs (" + str(len(sub)) + "):\n" + "\n".join("    " + x for x in sub))
    r = subprocess.run(["ssh", "-o", "BatchMode=yes", "jzzn",
                        "date +%T; squeue -u $USER -t R,PD -h -o '%.10i %.24j %.9T %.9P %.9R %.9l' | grep spfc2d"],
                       capture_output=True, text=True, timeout=90)
    logline("squeue (spfc2d_*):\n" + "\n".join("    " + x for x in r.stdout.strip().splitlines()))
    logline("=== DISP DECISION REPORT READY (mode=" + mode + ")")


if __name__ == "__main__":
    main()
