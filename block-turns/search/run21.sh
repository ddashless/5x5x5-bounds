# Steps 2+3 within 21, only the classes that cov2.cpp says must be checked. Needs t23, fin23, t2.bin, t3.bin, cov2.bits. Parts with a log are skipped.
D=log21; W=tmp21; mkdir -p $W $D; export NC=64
# one DIST PART PARTS WORDS: full pass from shared ancestors, two retries of what is left with other labellings, then fin23
one(){ local d=$1 i=$2 n=$3 k=$1.$2-$3; [ -f $D/$k ] && return
  COV=cov2.bits LEFT=$W/left.$k LW=$4 ./t23 21 $d 6 $i/$n > $W/$k 2>/dev/null; grep -q "^T23.*complete" $W/$k && [ -f $W/left.$k ] || return
  local s=0; while [ -s $W/left.$k ] && [ $s -lt 2 ]; do cp $W/left.$k $W/todo.$k; LIST=$W/todo.$k LEFT=$W/left2.$k LW=$((s?300000:60000)) PAIR=$((s*20000)) SEED=$s ./t23 21 $d $d 0/1 > $W/r.$k 2>/dev/null; grep -q "^T23.*complete" $W/r.$k || return; echo "retry $s: $(grep ^T23 $W/r.$k)" >> $W/$k; mv $W/left2.$k $W/left.$k; s=$((s+1)); done
  if [ -s $W/left.$k ]; then LIST=$W/left.$k ./fin23 21 1000000 > $W/f.$k 2>/dev/null; grep -q "^FIN" $W/f.$k || return; cat $W/f.$k >> $W/$k; else echo "FIN T 21: x 0, open 0" >> $W/$k; fi
  echo "FINAL dist $d part $i/$n $(grep ^FIN $W/$k | tail -1)" >> $W/$k; cp $W/$k $D/$k; }
L=$(echo 13 0 1 20000; for i in $(seq 0 5); do echo 12 $i 6 20000; done; for i in $(seq 0 9); do echo 9 $i 10 8000; done; for i in $(seq 0 59); do echo 11 $i 60 8000; done; for i in $(seq 0 59); do echo 10 $i 60 8000; done)
while read -r a b c d; do one $a $b $c $d < /dev/null; done <<< "$L"
