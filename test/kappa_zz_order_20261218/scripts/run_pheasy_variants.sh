#!/bin/bash
# Run pheasy FC2 refit variants (FIT_ORDER=2) on the 4x4x2 MnIn2Se4 dataset on 3090.
set -u
source /home/wangchaoyue852/miniconda3/etc/profile.d/conda.sh
conda activate wc
export PHEASY_USE_GPU=0
W=$HOME/work/kappa_zz_order_20261218
P=$W/pheasy_442
OUT=$W/fc2_refit
mkdir -p $OUT
cd $P || exit 1
runone() {
  name=$1; shift
  d=$P/var_$name
  if [ -s "$d/fc2.hdf5" ]; then echo "[skip] $name"; return; fi
  rm -rf "$d"; mkdir -p "$d"
  cp POSCAR SPOSCAR.ref disp_matrix.pkl force_matrix.pkl pheasy_fit.sh "$d"/
  cp SPOSCAR.ref "$d/SPOSCAR"
  echo "=== [$name] $* $(date)"
  ( cd "$d" && timeout 3600 bash pheasy_fit.sh FIT_ORDER=2 C2_CUTOFF=None ALIGN_DATA=true NCPU=8 "$@" > run.log 2>&1 )
  rc=$?
  grep -E "RASR|Relative error|Free IFC|fit accepted|Non-zero" "$d/run.log" | tail -5
  if [ -s "$d/fc2.hdf5" ]; then
    cp "$d/fc2.hdf5" "$OUT/fc2_pheasy442_$name.hdf5"
    echo "[ok] $name rc=$rc $(date)"
  else
    echo "[fail] $name rc=$rc $(date)"
  fi
}
runone noRASR FIT_METHOD=OLS RASR=None
runone OLS_BHH FIT_METHOD=OLS RASR=BHH DO_RASR=FIT
runone OLS_BH  FIT_METHOD=OLS RASR=BH  DO_RASR=FIT
runone OLS_H   FIT_METHOD=OLS RASR=H   DO_RASR=FIT
runone OLS_BHH_PP FIT_METHOD=OLS RASR=BHH DO_RASR=PP
runone ALASSO_BHH FIT_METHOD=ALASSO RASR=BHH DO_RASR=FIT
runone RFEOLS_BHH FIT_METHOD=RFE-OLS RASR=BHH DO_RASR=FIT
runone OLS_BHH_c65 FIT_METHOD=OLS RASR=BHH DO_RASR=FIT C2_CUTOFF=6.5
runone OLS_BHH_c80 FIT_METHOD=OLS RASR=BHH DO_RASR=FIT C2_CUTOFF=8.0
echo ALL_VARIANTS_DONE $(date)
