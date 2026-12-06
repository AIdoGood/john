#!/usr/bin/env bash
# OCR a scanned PDF into one text file per page (p-001.txt ...) for hpo_extract.py.
# Needs poppler-utils (pdftoppm) and tesseract. Pages scanned upside down are re-read rotated
# when that yields more words.  Usage: bash ocr_records.sh records.pdf OUT_DIR
set -euo pipefail
PDF="$1"; OUT="$2"; mkdir -p "$OUT/txt" "$OUT/img"
N=$(pdfinfo "$PDF" | awk '/^Pages:/{print $2}')
for i in $(seq 1 "$N"); do
  p=$(printf "%03d" "$i")
  [[ -s "$OUT/txt/p-$p.txt" ]] && continue
  pdftoppm -r 200 -gray -f "$i" -l "$i" "$PDF" "$OUT/img/x"
  img=$(ls "$OUT"/img/x-*.pgm)
  tesseract "$img" "$OUT/txt/p-$p" >/dev/null 2>&1
  python3 - "$img" "$OUT/img/rot.png" <<'PY'
import sys
from PIL import Image
Image.open(sys.argv[1]).rotate(180, expand=True).save(sys.argv[2])
PY
  tesseract "$OUT/img/rot.png" "$OUT/img/rot" >/dev/null 2>&1
  # keep the rotated read only if it is clearly better (more dictionary-like words)
  # count words; grep finds none on blank/rotated pages, which must not stop the script (set -e + pipefail)
  a=$( { grep -oE '\b[a-z]{4,}\b' "$OUT/txt/p-$p.txt" || true; } | wc -l)
  b=$( { grep -oE '\b[a-z]{4,}\b' "$OUT/img/rot.txt" || true; } | wc -l)
  if (( b > a * 2 )); then cp "$OUT/img/rot.txt" "$OUT/txt/p-$p.txt"; echo "page $i: rotated"; fi
  rm -f "$OUT"/img/*
  if (( i % 20 == 0 )); then echo "$i / $N"; fi
done
echo "done: $OUT/txt"
