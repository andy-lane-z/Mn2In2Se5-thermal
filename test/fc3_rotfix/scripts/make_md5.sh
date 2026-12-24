#!/bin/bash
# Generate results/MD5SUMS.txt (all result files; excludes the summary files and
# MD5SUMS.txt itself).  Run from anywhere.
set -eu
R="$(cd "$(dirname "$0")/.." && pwd)/results"
cd "$R"
find . -type f ! -name 'MD5SUMS.txt' ! -name 'summary.json' ! -name 'summary_tables.md' \
    | sort | xargs md5sum > MD5SUMS.txt
echo "files: $(wc -l < MD5SUMS.txt)"
echo "summary.json      $(md5sum summary.json | cut -d' ' -f1)"
echo "summary_tables.md $(md5sum summary_tables.md | cut -d' ' -f1)"
