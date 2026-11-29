#!/bin/sh
# all odd composite non-square n below 10^7: plans that reach the random rounds (k = 1..12, modes A,S,J)
cd "$(dirname "$0")"
KS=1,2,3,4,5,6,7,8,9,10,11,12
: > scan10m_sqft3.txt
: > scan10m_nosqft3.txt
lo=3
while [ $lo -lt 10000000 ]; do
  hi=$((lo + 1999999)); [ $lo -eq 3 ] && hi=2000000
  ./plan_harness scan $lo $hi $KS ASJ notrial >> scan10m_sqft3.txt
  ./plan_harness scan $lo $hi $KS ASJ notrial nosqft3 >> scan10m_nosqft3.txt
  lo=$hi
done
echo done
