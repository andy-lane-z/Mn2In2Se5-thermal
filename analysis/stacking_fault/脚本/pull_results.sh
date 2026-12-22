#!/bin/bash
# 从 jzzn 拉结果 (小文件): 03_results/{task1,gsfe,gsfe_se_overlap}/<job>/{OSZICAR,CONTCAR,INCAR,KPOINTS,POSCAR,queue.out,vasp.out}
# 并写 03_results/status.txt: 每行 '<集合>/<作业> <reached required accuracy 次数>'
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(dirname "$HERE")
HOST=jzzn
REMOTE=work/stacking_fault
mkdir -p "$ROOT/03_results"
timeout 180 rsync -az -e "ssh -o BatchMode=yes" \
  --include='*/' --include='OSZICAR' --include='OUTCAR' --include='CONTCAR' --include='INCAR' --include='KPOINTS' --include='POSCAR' \
  --include='queue.out' --include='queue-*.err' --exclude='*' --exclude='vasp.out' \
  "$HOST:$REMOTE/" "$ROOT/03_results/" || true
timeout 150 ssh -o BatchMode=yes $HOST "cd $REMOTE && for set in task1 gsfe gsfe_accept; do [ -d \$set ] || continue; for d in \$set/*; do [ -d \"\$d\" ] || continue; echo \"\$d \$(grep -ac 'reached required accuracy' \$d/OUTCAR 2>/dev/null || true)\"; done; done" > "$ROOT/03_results/status.txt" || true
echo "pulled to $ROOT/03_results (status.txt written)"
