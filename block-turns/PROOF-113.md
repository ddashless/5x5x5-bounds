# From 116 to 113

[PROOF.md](PROOF.md) has the steps and shows 12 + 22 + 29 + 33 + 20 = 116. Here steps 1 to 5 together are lowered from 63 to 60 moves.

**Status.** Both new searches were run in full, and separately written programs repeated both in full. Nobody outside has reviewed this, and nothing is checked in Lean. Step 1 (12) and step 7 (20) are published results that were not rerun.

## The idea

The last turn of step 1 that matters is a quarter turn of a wide block, Rw, Lw, Fw or Bw. Turning it the other way costs the same and also finishes step 1, but step 2 then starts from another position. So a position of step 2 can be left out of the search if the positions it can be exchanged for are all searched. The same works between steps 3 and 4 with the turns F and B.

## What was shown by search

H2 is the set of turns allowed in step 2, and H4 the set allowed in steps 4 and 5. Each search closes a pair of positions: x for the first step of the two, y for the second.

1. **Steps 2 and 3 within 21**, for every y, and for every x that `search/cov2.cpp` keeps or that is at most 8 moves from the end of step 2. The solutions used spend at most 19 moves on step 2. For a few pairs (x, y) this was shown in another way: for all four pairs that come from (x, y) by a half turn Rw2, Lw2, Fw2 or Bw2. Call these the *exchanged pairs*.
2. **Steps 4 and 5 within 27**, for every y, and for every x that `search/cov4.cpp` keeps or that is at most 9 moves from the end of step 4.
3. **Steps 2 and 3 within 22, and steps 4 and 5 within 29**, for every x and every y. This is in PROOF.md.

`cov2.cpp` leaves out x only if all four of x·Rw2, x·Lw2, x·Fw2 and x·Bw2 are kept. `cov4.cpp` leaves out x only if x·F2 and x·B2 are both kept. Both programs test this on every position at the end.

## Steps 1 to 5 take at most 60 moves

**From step 1 to step 2.** Take a solution of step 1 with at most 12 moves, and drop turns from its end for as long as they are in H2.

- If nothing is left, step 2 can start at once, and steps 2 to 5 take at most 22 + 29 = 51.
- Otherwise the last turn m is a quarter turn of Rw, Lw, Fw or Bw, and the half turn m² is in H2. If the position x reached is left out, or (x, y) is one of the exchanged pairs, use the reverse of m instead of m. The number of moves is the same, and the position becomes the old one followed by m², for which steps 2 and 3 are solved within 21.

So steps 1 to 3 take at most 12 + 21 = 33, with at most 19 of them in step 2.

**From step 3 to step 4.** Drop turns from the end of step 3 for as long as they are in H4.

- If something of step 3 is left, its last turn m is a quarter turn of F or B. If the position reached is left out, reverse m. The position becomes the old one followed by F2 or B2, which is kept. Steps 4 and 5 then take at most 27, together at most 33 + 27 = 60.
- If nothing of step 3 is left, steps 1 and 2 took at most 12 + 19 = 31, and steps 4 and 5 take at most 29. Together at most 60.

With step 6 (33) and step 7 (20) this gives 60 + 33 + 20 = **113**.

## The searches

One position from each symmetric set is searched.

**Steps 2 and 3 within 21** (`logs/cov2.out`, `logs/t23.21.log`). Up to 8 moves nothing has to be searched, because step 3 never needs more than 13 and 8 + 13 = 21.

| Distance in step 2 | Positions | Left out | Searched |
|---|---|---|---|
| 9 | 6,766,171 | 1,891,504 | 4,874,667 |
| 10 | 9,581,959 | 3,909,728 | 5,672,231 |
| 11 | 2,401,950 | 1,435,842 | 966,108 |
| 12 | 19,041 | 13,687 | 5,354 |
| 13 | 5 | 3 | 2 |

`search/t23.cpp` ran in 137 parts. What a part left open was tried again with other choices, and `search/fin23.cpp` finished the rest. Every part ends with 0 open. Exchanged pairs were used in 48 of these further passes.

**Steps 4 and 5 within 27** (`logs/cov4.out`, `logs/anc.27a.log`, `logs/anc.27b.log`). Up to 9 moves nothing has to be searched, because step 5 never needs more than 18.

| Distance in step 4 | Positions | Left out | Needed |
|---|---|---|---|
| 10 | 6,160,993 | 2,277,608 | 3,883,385 |
| 11 | 14,842,973 | 7,150,993 | 7,691,980 |
| 12 | 7,292,596 | 4,832,570 | 2,460,026 |
| 13 | 74,127 | 70,566 | 3,561 |

`search/anc6.cpp` closed all of them. At distances 10 and 11 it was run for all positions, also those that could be left out.

## Checks with separate code

`check/w23.cpp` and `check/w45.cpp` share no code with the programs above. They were written in the same project with the same AI system, so this is not an outside review. They read the finished tables, which PROOF.md describes and which were confirmed entry by entry, and the two lists of positions that are left out.

- Both first test the list with their own model of the cube: no position is left out together with one it can be exchanged for, and none that is nearer than 9 moves (step 2) or 10 moves (step 4) is left out (`check/logs/w23.cover`, `check/logs/w45.cover`).
- `w23.cpp` repeated steps 2 and 3 within 21 for all searched positions: 121 parts, 0 open (`check/logs/w23.21.log`). It uses at most distance + 4 moves for step 2, so at most 17. It uses exchanged pairs as well.
- `w45.cpp` repeated steps 4 and 5 within 27 for all needed positions: 80 parts, 0 open (`check/logs/w45.27.log`).

`python3 check_logs.py` checks that the parts in the logs are complete, that their counts add up to the numbers in the tables above, and that nothing is open.

## Running it

After the steps in PROOF.md, in the folder `search` with the tables `t2.bin`, `t3.bin`, `t4s.bin` and `t5.bin`:

    for x in cov2 cov4 t23 fin23 anc6; do g++ -O3 -march=skylake-avx512 -w $x.cpp -o $x -lpthread; done
    ./cov2; ./cov4                                  # write cov2.bin and cov4.bin
    python3 -c "import numpy as np; np.packbits(np.fromfile('cov2.bin','u1'),bitorder='little').tofile('cov2.bits')"
    bash run21.sh                                   # steps 2 and 3, logs in log21
    mkdir out27; export OUT=out27
    ./anc6 27 10 8,6,5 12000 1 0/1 4
    for i in $(seq 0 4); do ./anc6 27 11 9,7,5 12000 1 $i/5 4; done
    for i in $(seq 0 29); do COV=cov4.bin ./anc6 27 12 9,7,5 12000 1 $i/30 4; done
    for i in $(seq 0 9); do COV=cov4.bin ./anc6 27 13 9,7,5 12000 1 $i/10 4; done

The repeats are in `check/run113.sh`, after building `w23` and `w45` in the same way. The searches use random choices, so the numbers of words and of further passes can differ from the logs. The numbers of positions must be the same.

`cov2` and `cov4` were run again for this repo, and gave the same two lists as before:

    5de7a1d4c8a9fa8b367b4707e08055d933c6b818878e781943df8b9bd551e8ba  cov2.bits
    ac92de07663a0156d61d906c8ce3f50cef3d6bbab9c74a3393eca5fd719dfdf7  cov4.bin

`run21.sh` is a shorter form of the script that was used. In two parts, distance 12 part 0 and distance 13 part 0, an earlier form made four further passes instead of two.
