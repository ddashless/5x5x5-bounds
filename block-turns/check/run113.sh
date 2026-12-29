# The two repeats for 113. usage: bash run113.sh TABLES (folder with t2.bin, t3.bin, cov2.bits, t4s.bin, t5.bin, cov4.bin)
T=$1; mkdir -p logw
./w23 $T 21 check > logw/w23.cover; ./w45 $T 27 check > logw/w45.cover
while read -r d n; do for i in $(seq 0 $((n-1))); do ./w23 $T 21 $d 6 $i/$n > logw/w23.$d.$i-$n; done; done <<< $'13 1\n12 20\n9 10\n10 30\n11 60'
while read -r d n; do for i in $(seq 0 $((n-1))); do ./w45 $T 27 $d 5 $i/$n > logw/w45.$d.$i-$n; done; done <<< $'13 10\n12 30\n11 30\n10 10'
