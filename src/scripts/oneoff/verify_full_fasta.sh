#!/usr/bin/env bash
# --- portable project root (auto-inserted) ---
ROOT="${PANPATH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}"
# --- end portable project root ---

set -euo pipefail
DIR=$ROOT/data/04_external/full_fasta
echo "total files: $(ls "$DIR"/*.fasta | wc -l)"
echo "total size: $(du -sh "$DIR" | cut -f1)"
echo "--- empty files ---"
find "$DIR" -name "*.fasta" -empty | wc -l
echo "--- files smaller than 10KB (possible truncated) ---"
find "$DIR" -name "*.fasta" -size -10k | wc -l
find "$DIR" -name "*.fasta" -size -10k | head -10
echo "--- size distribution (bytes) ---"
find "$DIR" -name "*.fasta" -printf '%s\n' | sort -n | awk '
  BEGIN{c=0} {a[c++]=$1; sum+=$1}
  END{print "min="a[0]; print "p25="a[int(c*0.25)]; print "median="a[int(c*0.5)];
      print "p75="a[int(c*0.75)]; print "max="a[c-1]; print "mean="int(sum/c)}'
