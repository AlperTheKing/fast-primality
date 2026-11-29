#!/bin/sh
# The commands that produced logs/ (4 worker processes each; about 6 minutes of wall time in all,
# about 15 minutes of CPU).  Everything is written inside this directory.
set -e
cd "$(dirname "$0")"
sh build.sh                                              # copies of ../../a4v2.c (logs/copy_*.diff) and the four harness binaries
python3 test_member.py full 4      > logs/member_full.log        # part 3: s_member / t_member
python3 test_lifted.py full 4      > logs/lifted_full.log        # parts 1, 2: lifted_scalar / lifted_torus
python3 test_ring.py all full 4    > logs/ring_full.log          # part 4: ring_accept, joint_member, scalar_accept in a4_decide's state
python3 test_ring.py large full 4  > logs/ring_large_full.log    # (large composites again, with the plan of base 2 kept for n = 5 mod 8)
NMAX=1500 AMAX=400 COUNT_MAX=1500 python3 test_ring.py small full 4 > logs/ring_small_counts.log   # counts against target/a4v2 count
python3 test_member.py sanfull 4   > logs/san_member.log         # the same under -fsanitize=address,undefined
python3 test_lifted.py san 4       > logs/san_lifted.log
NMAX=30000 AMAX=300 python3 test_ring.py all sanfull 4 > logs/san_ring.log
python3 mutants.py                 > logs/mutants.log            # do the tests notice a wrong membership function?
python3 mutants.py equivalent      > logs/mutants_equivalent.log # conditions believed redundant
