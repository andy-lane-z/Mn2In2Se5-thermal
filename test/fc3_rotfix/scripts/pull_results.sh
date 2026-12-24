#!/bin/bash
# Pull every rotfix result from the two clusters into test/fc3_rotfix/results/.
# Incremental: safe to re-run while jobs are still finishing.
#
#   HanHai ~/work/fc3_rotfix_20261223/out/ : gate_*, spin/, zz_124_*, zz_215_*, inplane_*
#   jzzn   ~/work/fc3_rotfix_jzzn/out/     : inplane_*, coh_*
set -u
R="$(cd "$(dirname "$0")/.." && pwd)/results"
mkdir -p "$R"/gate "$R"/inplane_jzzn "$R"/inplane_hanhai "$R"/zz "$R"/spin
RS=(rsync -a -e "ssh -o BatchMode=yes")
HB=work/fc3_rotfix_20261223/out
ZB=work/fc3_rotfix_jzzn/out

echo "== gate"
for mat in MnIn2Se4 Mn2In2Se5; do
  for fc in old new; do
    d="gate_${mat}_${fc}"
    mkdir -p "$R/gate/$d"
    "${RS[@]}" "hanhai25:$HB/$d/result.json" "$R/gate/$d/" 2>/dev/null || echo "  missing $d"
  done
done

echo "== spin"
"${RS[@]}" "hanhai25:$HB/spin/" "$R/spin/" 2>/dev/null || echo "  missing spin"

echo "== zz (HanHai)"
for fc in old new; do
  for m in 14 18 24 30; do
    d="zz_124_${fc}/m$m"
    mkdir -p "$R/zz/$d"
    "${RS[@]}" "hanhai25:$HB/zz_124_${fc}/m$m/result.json" \
        "hanhai25:$HB/zz_124_${fc}/m$m/kappa-m$m$m$m.hdf5" "$R/zz/$d/" 2>/dev/null || true
  done
  for m in 24 28 32; do
    d="zz_215_${fc}/m$m"
    mkdir -p "$R/zz/$d"
    "${RS[@]}" "hanhai25:$HB/zz_215_${fc}/m$m/result.json" \
        "hanhai25:$HB/zz_215_${fc}/m$m/kappa-m$m$m$m.hdf5" "$R/zz/$d/" 2>/dev/null || true
  done
done

echo "== inplane (jzzn)"
"${RS[@]}" "jzzn:$ZB/" "$R/inplane_jzzn/" 2>/dev/null || echo "  missing jzzn inplane"
echo "== inplane (HanHai)"
"${RS[@]}" --include='inplane_*/' --include='inplane_*/**' --include='coh215_*/' \
    --include='coh215_*/**' --exclude='*' \
    "hanhai25:$HB/" "$R/inplane_hanhai/" 2>/dev/null || echo "  missing HanHai inplane"
# a killed, discarded old-coherence run on jzzn; not a result
rm -rf "$R/inplane_jzzn/killed_old_coh"
# keep only the JSON results; drop per-mode kappa hdf5 of the RTA step and combined result.json
for d in "$R/inplane_jzzn" "$R/inplane_hanhai"; do
  find "$d" -name 'kappa-m*.hdf5' -delete 2>/dev/null || true
  find "$d" -name 'result.json' -delete 2>/dev/null || true
done
echo "== done"
du -sh "$R"
