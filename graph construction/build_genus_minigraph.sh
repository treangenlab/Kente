#!/usr/bin/env bash
# build_graph_medoid.sh ROOT GENUS [THREADS]
# ROOT = absolute path to .../human_readable/refseq/bacteria
# GENUS = e.g., Bacteroides
# THREADS = CPUs to use 
# Requires: mash, minigraph

set -euo pipefail
ROOT="${1:?ABS path to .../refseq/bacteria}"; GENUS="${2:?Genus}"; THREADS="${3:-20}"

GENUS_DIR="${ROOT}/${GENUS}"
OUTDIR="graphs/${GENUS}"
mkdir -p "$OUTDIR"

# Skip if already built
if [[ -s "$OUTDIR/${GENUS}.rgfa" ]]; then
  echo "[skip] $GENUS already built"
  exit 0
fi

echo "[*] Scanning (following symlinks): $GENUS_DIR"

# 1) Collect FASTAs (follow symlinks), accept .fa/.fna ± .gz
find -L "$GENUS_DIR" -type f \
  \( -iname '*genomic.fna*' -o -iname '*.fna.gz' -o -iname '*.fa.gz' -o -iname '*.fna' -o -iname '*.fa' \) \
  -print0 > "$OUTDIR/fna.list0"

N=$(tr -cd '\0' < "$OUTDIR/fna.list0" | wc -c)
echo "[*] $GENUS: found $N genomes"
(( N == 0 )) && { echo "[ERROR] $GENUS: no FASTAs found"; exit 0; }
(( N < 5 ))  && { echo "[SKIP]  $GENUS: only $N genomes (<5)"; exit 0; }

# 2) Resolve to absolute real paths (dereference symlinks)
: > "$OUTDIR/fna.list"
while IFS= read -r -d '' f; do
  readlink -f "$f" >> "$OUTDIR/fna.list"
done < "$OUTDIR/fna.list0"

# 3) Medoid backbone using (Mash) 
command -v mash >/dev/null || { echo "[ERROR] mash not found on PATH"; exit 1; }
mash sketch -p "$THREADS" -o "$OUTDIR/genus" -l "$OUTDIR/fna.list" >/dev/null
mash dist   -p "$THREADS"   "$OUTDIR/genus.msh" "$OUTDIR/genus.msh" > "$OUTDIR/mash.dist"

BACKBONE=$(
  awk '{s[$1]+=$3;c[$1]++; s[$2]+=$3;c[$2]++}
       END{best="";m=1e9; for(k in s){avg=s[k]/c[k]; if(avg<m){m=avg; best=k}} print best}' "$OUTDIR/mash.dist"
)
[[ -z "$BACKBONE" ]] && { echo "[ERROR] $GENUS: failed to pick medoid backbone"; exit 1; }
echo "[*] $GENUS medoid backbone: $BACKBONE"

# 4) Others list to build the graph without rebuildign with the backbone again
grep -vF "$BACKBONE" "$OUTDIR/fna.list" > "$OUTDIR/others.list"
mapfile -t FILES < "$OUTDIR/others.list"
echo "[*] $GENUS: building with $(( ${#FILES[@]} + 1 )) genomes (threads=$THREADS)..."

# 5) Build graph
command -v minigraph >/dev/null || { echo "[ERROR] minigraph not on PATH"; exit 1; }
minigraph -cxggs -l 1000 -L 100 -t "$THREADS" "$BACKBONE" "${FILES[@]}" \
  > "$OUTDIR/${GENUS}.rgfa" 2> "$OUTDIR/build.log"

# 6) Quality check
SEG=$(grep -c '^S' "$OUTDIR/${GENUS}.rgfa" || true)
PATHS=$(grep -c '^P' "$OUTDIR/${GENUS}.rgfa" || true)
{
  echo "genus: $GENUS"
  echo "n_genomes: $(( ${#FILES[@]} + 1 ))"
  echo "segments(S): $SEG"
  echo "paths(P): $PATHS"
  (( PATHS < ((${#FILES[@]} + 1)/2) )) && echo "warning: likely collapsed (few P-lines)"
} | tee "$OUTDIR/qc.txt"

echo "[✓] $GENUS done → $OUTDIR/${GENUS}.rgfa"
echo "[i] Logs: $OUTDIR/build.log ; QC: $OUTDIR/qc.txt"
