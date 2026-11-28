#!/bin/sh
# reference program on all case files (one process)
cd "$(dirname "$0")"
for d in data data2; do
  python3 -I ../rqft_ref.py < $d/diff_full.txt > $d/ref_full.out
  python3 -I ../rqft_ref.py --core < $d/diff_core.txt > $d/ref_core.out
done
python3 -I ../rqft_ref.py --core < data/exh_core.txt > data/ref_exh.out
echo done > data/ref.done
