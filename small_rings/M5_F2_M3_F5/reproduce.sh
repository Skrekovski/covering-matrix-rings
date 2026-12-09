#!/bin/sh
# Reproduces kappa(M_4(F_2))=5, the 596 classes of minimum coverings of M_4(F_2),
# kappa(M_5(F_2))=6, the 105 classes of 9-coverings of M_2(F_5), and kappa(M_3(F_5))>=10.
set -e
cd "$(dirname "$0")"
mkdir -p bin logs out
for p in nf menum classify; do cc -O3 -o bin/$p $p.c; done
# 1. base lists for M_3(F_2): covering 4-sets (21 orbits) and 5-sets (2203 orbits)
bin/menum 2 3 4 > out/sets_m3f2_k4.txt 2> logs/menum_m3f2_k4.log
bin/menum 2 3 5 > out/sets_m3f2_k5.txt 2> logs/menum_m3f2_k5.log
# 2. kappa(M_4(F_2)) = 5: no covering with 4 members
bin/nf 2 4 4 out/sets_m3f2_k4.txt 4 > logs/m4f2_m4.log
# 3. all minimum (5-member) coverings of M_4(F_2): classes c=0 and c=1, then orbit classification
rm -f out/m4f2_m5_all_raw.txt
python3 mkcfg.py out/sets_m3f2_k4.txt 1 > out/cfg_m3f2_m5_c1.txt
CANON=1 OUT=out/m4f2_m5_all_raw.txt MAXMERGE=0 bin/nf 2 4 5 out/sets_m3f2_k5.txt 4 > logs/m4f2_m5_c0.log
CANON=1 OUT=out/m4f2_m5_all_raw.txt MAXMERGE=1 bin/nf 2 4 5 out/cfg_m3f2_m5_c1.txt 4 > logs/m4f2_m5_c1.log
bin/classify 2 4 out/m4f2_m5_all_raw.txt > out/m4f2_m5_classes.txt 2> logs/m4f2_m5_classify.log
# 4. kappa(M_5(F_2)) = 6: no covering with 5 members (base: the 596 classes)
sed 's/#.*//' out/m4f2_m5_classes.txt > out/sets_m4f2_k5.txt   # nf reads plain lines
bin/nf 2 5 5 out/sets_m4f2_k5.txt 5 > logs/m5f2_m5.log
# 5. positive control: a 6-member covering of M_5(F_2) is found and verified
STOP=1 MAXMERGE=1 bin/nf 2 5 6 cfg/cfg_m4f2_m6_c1.txt 5 0 50 > logs/m5f2_m6_posctrl.log
# 6. covering 9-sets of M_2(F_5): 105 orbits (and none with 8 members)
bin/menum 5 2 8 > out/sets_m2f5_k8.txt 2> logs/menum_m2f5_k8.log
bin/menum 5 2 9 > out/sets_m2f5_k9.txt 2> logs/menum_m2f5_k9.log
# 7. kappa(M_3(F_5)) >= 10: no covering with 9 members (base: the 105 classes)
LBOUND=1 bin/nf 5 3 9 out/sets_m2f5_k9.txt 9 > logs/m3f5_m9.log
grep -h 'DONE\|orbits\|COVERING' logs/*.log
