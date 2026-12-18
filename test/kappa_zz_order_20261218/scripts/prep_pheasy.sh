#!/bin/bash
# Prepare the pheasy FC2 refit (order 2, BHH rotational sum rules) of MnIn2Se4
# on the 4x4x2 displacement dataset, then run it on the 3090 cluster.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
source /home/wangchaoyue852/miniconda3/etc/profile.d/conda.sh
conda activate wc
cd "$HERE"
SC=$HERE/scripts/make_sposcar.py
python3 "$SC" phonopy_disp.yaml SPOSCAR
cp SPOSCAR SPOSCAR.ref
python3 prepare_dataset.py SPOSCAR dataset_disps.npy dataset_forces.npy --no-subtract-residual
ls -la SPOSCAR disp_matrix.pkl force_matrix.pkl
