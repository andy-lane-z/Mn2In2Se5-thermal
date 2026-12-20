#!/bin/bash
# 把 HanHai ~/work/stacking_fault/{task1,gsfe}/<job> 的结果拉回 03_results/<set>/<job>/
# 只拉: OSZICAR, OUTCAR.gz (远端先 gzip), CONTCAR, INCAR, KPOINTS, POSCAR, queue.out, vasp.out
# 用法: bash 脚本/pull_results.sh [--only-done]
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(dirname "$HERE")
HOST=hanhai25
REMOTE=work/stacking_fault
ONLY_DONE=${1:-}
rsync_args=(-az -e "ssh -o BatchMode=yes")
for set in task1 gsfe; do
  for d in $ROOT/02_VASP_inputs/$set/*/; do
    job=$(basename "$d")
    rdir=$REMOTE/$set/$job
    out=$ROOT/03_results/$set/$job
    mkdir -p "$out"
    if [ "$ONLY_DONE" = "--only-done" ]; then
      if ! ssh -o BatchMode=yes $HOST "test -f $rdir/ALL_DONE_MARKER -o -f $rdir/vasp.out && grep -q ALL_DONE $rdir/vasp.out 2>/dev/null"; then
        continue
      fi
    fi
    ssh -o BatchMode=yes $HOST "cd $rdir 2>/dev/null && [ -f OUTCAR ] && gzip -cf OUTCAR > OUTCAR.gz || true"
    for f in OSZICAR CONTCAR INCAR KPOINTS POSCAR queue.out vasp.out OUTCAR.gz; do
      rsync "${rsync_args[@]}" "$HOST:$rdir/$f" "$out/" 2>/dev/null || true
    done
  done
done
echo pulled to $ROOT/03_results
