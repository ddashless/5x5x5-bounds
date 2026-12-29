# At most 116 outer block turns

This is the first part of the proof. [PROOF-113.md](PROOF-113.md) uses it and lowers the bound to 113.

**Status.** The searches for steps 2 to 6 were run in full, and separately written programs then confirmed each of them in full, see [Checks](#checks). Steps 1 and 7 are published results that were not rerun. Nobody outside has reviewed this, and nothing is checked in Lean.

## The steps

The steps are xyzzy's, from [this thread](https://www.speedsolving.com/threads/5x5x5-obtm-upper-bound.61270/).

`Uw` means the U face and the layer next to it. "Half" means that only half turns are used.

| Step | Allowed turns | Reached at the end |
|---|---|---|
| 1 | all 36 | U and D centres on the U and D faces |
| 2 | outer layers, Uw, Dw; Rw, Lw, Fw, Bw half | R/L centres on R and L, F/B centres on F and B, wing permutation even |
| 3 | outer layers; all wide turns half | middle edges unflipped, wings in two separate sets of 12 |
| 4 and 5 | U, D, R, L; F, B half; all wide turns half | all 12 edges paired |
| 6 | sequences of outer turns and wide half turns that leave every edge paired | centres solved |
| 7 | outer layers | solved |

Neighbouring steps are searched together. A position of the first step has many solutions, and each leaves a different position of the second step. A case is closed when one of them brings the total within the limit. So the sum is smaller than the two worst cases added up.

### Steps 2 and 3 within 22

- `search/t2.cpp` gives the exact distance of all 331,273,800 positions of step 2. Its counts match those in the thread. `search/t3.cpp` does the same for step 3, for each of the 2,048 ways to label the middle edges as flipped or not.
- Step 3 may start from any of these labellings, and `search/j23.cpp` picks a good one for each position of step 2. The best one never needs more than 13 moves. So only positions of step 2 at 10 moves or more have to be looked at.
- Those are 12,002,955 positions up to symmetry. Each is tried against all 2,704,156 placements of the wings.
- `logs/j23.22.log` has the 16 parts. They left 207 positions with something open. A longer run closed 206 of them (`logs/left22.out`), and another closed the last one (`logs/l1.out`).

### Steps 4 and 5 within 29

- `search/t4s.cpp` gives exact distances for step 4. `search/t5.cpp` gives upper bounds for all 479,001,600 positions of step 5, and `search/r5.cpp` lowers 176 of them from 18 to 17.
- `search/j45t.cpp` closes all 7,366,723 cases in 8 parts (`logs/j45t.29.log`). Two parts were stopped and started again, so their first lines appear twice.

### Step 6 within 33

- Each axis has 4,900 arrangements of its movable centre pieces, so three axes have 4,900^3 = 117,649,000,000.
- `search/mac.cpp` lists the sequences of up to 8 turns that keep all edges paired. `search/full.cpp` marks every position reached by joining them, one length at a time. A mark is set only when a sequence exists.
- `logs/full8.out`: all 117,649,000,000 are marked within 33 moves. 64 of them are not marked within 32.

## Checks

The programs in `check/` share no code with those in `search/`. They were written in the same project with the same AI system, so this is not an outside review. They read the finished tables of the search instead of building their own, but they do not trust them: each table is confirmed entry by entry first.

- **Tables:** `check/v23.cpp`, `check/v23b.cpp` and `check/v45.cpp` read the finished tables and confirm them: each entry has a move, or for step 5 a sequence, to a smaller entry. For step 5 this was done for one entry of each symmetric set, after testing that the entries of a set agree. In step 5, 11 entries first failed because the check used sequences that were too short. They passed with sequences of 9 turns (`check/logs/v45B17.out`).
- **Steps 4 and 5:** `v45.cpp` repeated the whole join for the limit of 29: all 7,366,723 cases in 32 parts, with 0 open (`check/logs/full45.log`). For the weaker limit of 30 it also ran without using symmetry, 5,084,017,920 pairs, with 0 open (`check/logs/v45C.out`).
- **Steps 2 and 3:** `v23b.cpp` repeated the whole join for the limit of 22: all 12,002,955 positions in 200 parts (`check/logs/full23.log`). Two positions were left with something open, 331260917 and 331273799. Longer runs with other random choices closed both (`one331260917.out`, `one331273799.out`). Earlier, smaller tests are in `v23C.out`, `v23left.out`, `v23left2.out` and `hard7.out`.
- **Step 6:** `search/ind5.py` rebuilt the list of sequences with its own model of the cube, and the lists agree. `check/c6.cpp` then went through the finished table of all positions, one row from each symmetric set: 7,420,496,300 entries, and 0 not confirmed (`check/logs/c6_full.out`). An entry is confirmed when a listed sequence leads to an entry that is smaller by at least the length of the sequence. The largest entry is 33.
- **Whole cubes:** 1,000 random cubes were solved through steps 2 to 5 and replayed on a separate sticker model. All ended with paired edges and with the centres on their own axes. The longest took 22 and 29 moves (`logs/e2e.log`; the sequences are in `logs/e2e.txt.gz`). Steps 1, 6 and 7 are not part of this test.

## Running it

This needs an x86 processor with AVX-512 and 15 GB of memory. The tables take about 4 GB and are not in this repo.

    cd search && mkdir res
    for x in mac t2 t3 t4s t5 r5 j23 j45t full e2e; do g++ -O3 -march=skylake-avx512 -w $x.cpp -o $x -lpthread; done
    ./mac 4 m4.bin                                  # sequences for step 6
    ./t2; ./t3; ./t4s
    ./t5 4 8 16 400000; ./r5 18
    for i in $(seq 0 15); do ./j23 22 2 1 $i/16 4; done
    LIST=../logs/left22.txt WANT=30 TRY=6 ./j23 22 2 1 0/1 4
    LIST=../logs/l1.txt WANT=300 TRY=6 ./j23 22 1 1 0/1 1
    for i in $(seq 0 7); do ./j45t 29 3 1 $i/8; done
    ./full m4.bin 6 8 40 4 27

The checks, in a folder with the tables (`v23b.cpp` is built as `v23c` and `v45.cpp` as `v45d`):

    QUIET=1 ./v23c TABLES 22 C 0 1 $i/200           # i = 0 to 199
    PART=$i/32 SYM=1 ./v45d TABLES 29 C             # i = 0 to 31
    SAVE=hi9.bin SAVELO=lo9.bin ./full m4.bin 6 8 40 4 27
    ./c6 m4.bin hi9.bin lo9.bin

The sha256 sums of the tables are below. The tables of steps 2, 3 and 4 hold exact distances, so a rebuild must match. `t5.bin` holds upper bounds, and whether a rebuild gives the same file was not tested. Whether 29 also holds without `r5` was not tested either.

    e730342b4535774e9ec8fea8e1d4019b6036f3abf8ea0e223b0607a37ea6716c  m4.bin   2844548 bytes
    310de0a50581d043d5e02819cb991a79bfc65a5213b7d5089950f867032c00fc  t2.bin   331273800
    cc987ad9f880b9779fd7a96ea2afd607ad6b35194de77e5d6e3fb1c9bcc4cb08  t3.bin   2769055744
    e673efe580595fd0ed7da6d56fdf1389f95cb713d9958f8e778a82b7bfbb1b19  t4s.bin  479001600
    e42d8bfd663fa881dd5c61571d7f6e58eac500efa36a94af8db15a12d1b2fc78  t5.bin   479001600

Three programs were changed after they had made their logs:

- The 16 parts in `j23.22.log` ran before the options LIST, TRY and WANT were added to `j23.cpp`. Without them it behaves as before.
- `full8.out` was made before `full.cpp` got options for saving and improving its table. The program as saved here gives the same count at every depth (`logs/full9.out`).
- `e5.h` was changed after the tables and the program for steps 4 and 5 were built. It now also accepts the longer list of turns that `e2e.cpp` uses. The turns it uses for steps 4 and 5 are the same.
