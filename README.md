# 5x5x5: every position can be solved in 113 outer block turns

One move turns an outer block of one or two layers by any amount (OBTM). There are 36 such moves.

| Metric | Bound | Previously listed | Here | Proof | In Lean 4 |
|---|---|---|---|---|---|
| Outer block turns (OBTM) | upper | 130 | **113** | [block-turns/PROOF-113.md](block-turns/PROOF-113.md), on top of [block-turns/PROOF.md](block-turns/PROOF.md) | no |

We have no new lower bound.

The 130 is by xyzzy, in [this thread](https://www.speedsolving.com/threads/5x5x5-obtm-upper-bound.61270/) on speedsolving.com. The way of splitting the solution into steps comes from there too.

**Status.** All searches for steps 2 to 6 were run in full and then confirmed in full with separately written code. This is a computer proof. Nobody outside has reviewed it. The programs and this text were written with an AI system. Nothing here is checked in Lean.

**32 of the 113 moves are other people's work and were not rerun here:** the first step (12, from a full table that qq280833822 reported in post 7 of the thread above; xyzzy confirmed its counts up to 6 moves) and the final 3x3x3 (20, [Rokicki, Kociemba, Davidson and Dethridge](https://www.cube20.org/)).

| Step | Listed | Here | Evidence |
|---|---|---|---|
| 1. U/D centres to the U and D faces | 12 | 12 | published |
| 2 and 3. Other centres to their own axis, edge pieces prepared | 13 + 13 | 21 | complete search of the positions that the argument needs. Repeated in full with separate code |
| 4 and 5. All edges paired | 13 + 18 | 27 | complete search of the positions that the argument needs. Repeated in full with separate code |
| 6. Centres solved, edges kept paired | 41 | 33 | complete search. Every entry of the finished table confirmed by separate code |
| 7. The rest, as a 3x3x3 | 20 | 20 | published |

12 + 21 + 27 + 33 + 20 = 113.

The 21 and the 27 do not hold for every position by themselves. They were shown for a chosen part of the positions, and a short argument shows that this part is enough: the last quarter turn before a step can be reversed, which leads to another position at no cost. Without that argument the searches give 22 and 29, so 116.

- [block-turns/PROOF.md](block-turns/PROOF.md) has the steps, the searches for 116 and their checks. [block-turns/PROOF-113.md](block-turns/PROOF-113.md) lowers the 116 to 113.
- `python3 check_logs.py`, run in `block-turns/`, checks in a second that the saved logs cover every case of steps 2 to 6 with nothing left open. It does not repeat the search.

## Credits

Names are the ones shown on the posts. None of these people took part in this work or has reviewed it.

- **xyzzy**: the definitions of all the steps, the previous bound of 130, and the idea of starting step 3 from a chosen set of flipped middle edges ([thread](https://www.speedsolving.com/threads/5x5x5-obtm-upper-bound.61270/), posts 1, 5, 9 and 10, 2016 to 2018). Here that choice is made separately for each position.
- **qq280833822**: the 12 for step 1 (post 7 of the same thread, October 2017).
- **Tomas Rokicki, Herbert Kociemba, Morley Davidson and John Dethridge**: the [20 for the 3x3x3](https://www.cube20.org/), which is step 7.
- **ananasclassic**: searching two phases together under one limit, in a [4x4x4 bound](https://www.speedsolving.com/threads/4x4x4-obtm-wtm-upper-bound-improved-from-55-to-54.97372/) that we had read before.
- Solving a puzzle in stages through smaller and smaller groups goes back to **Morwen Thistlethwaite** and **Herbert Kociemba**, on the 3x3x3.

Worked out here without a source: solving the centres of all three axes at once, searching from shared ancestors, and reversing the last turn before a step. We did not search the literature for these, and others may have used the same ideas before. All programs were made for this project. No code or tables were copied.
