#!/bin/sh
# my three evaluations on all case files (one process)
cd "$(dirname "$0")"
for d in data data2; do
  python3 atk_rqft.py --method all < $d/diff_full.txt > $d/mine_full.out
  python3 atk_rqft.py --core --method all < $d/diff_core.txt > $d/mine_core.out
done
python3 atk_rqft.py --core --method all < data/exh_core.txt > data/mine_exh.out
echo done > data/mine.done
