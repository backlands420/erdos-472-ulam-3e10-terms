# Erdős #472 (Ulam's greedy prime sequence): exact computation of the first 3·10^10 terms from (3, 5)

This extends our verified repository erdos-472-ulam-1e10-terms (submission fhgvqx, VERIFIED) by a factor of 3.
Open problem; this is a finite, exact computation and does not settle whether the sequence is infinite.

q_1 = 3, q_2 = 5, and q_{n+1} = least prime of the form q_n + q_i − 1 (1 ≤ i ≤ n), candidates in order i = 1, 2, … (OEIS A389713).
s(n) is the index used.

## Result

The sequence does not terminate before 3·10^10 terms.

| N | q_N | S_N = max s(n), n < N | max gap (first at n) | decisions | FNV-1a-64 of q_3..q_N |
|---|---|---|---|---|---|
| 10^10 | 734,300,670,473 | 664 | 7560 (7,665,391,217) | 171,782,092,919 | c91e982c9b725f31 |
| **3·10^10** | **2,357,570,574,809** | **800** | **9678 (28,651,241,377)** | **541,742,113,031** | 52c3a4b9491af273 |

The 10^10 row is our earlier result; this run reproduces it exactly, and every row below 10^10 too.
Milestones every 10^9 terms from 10^10 to 3·10^10 are in `results/ulam_3e10.txt`. For example, q_{2·10^10} = 1,533,388,127,303 and q_{2.9·10^10} = 2,274,317,489,987.
The maximal gap 9678 = q_800 − 1 is first used at n = 28,651,241,377 (s(n) = 800 = S_N).

## Programs and checks

* `src/ulam.c` is the main program of the earlier repository. It does a segmented Eratosthenes sieve with worker threads.
  The only changes are milestone lines every 10^9 terms and a final line with the FNV hash. Run: `./ulam 30000000000 2600000000000 3` (77 min on 4 cores).
* `checks/ulamchk.c` is the earlier independent checker (bit-packed windows, single thread, deterministic Miller–Rabin on every 65,536-th decision), with the same final line added.
  Its full run to 3·10^10 is in `results/chk_3e10.txt`: it gives the identical final line (FNV 52c3a4b9491af273, q_N = 2,357,570,574,809, S_N = 800, max gap 9678 first at n = 28,651,241,377, 541,742,113,031 decisions) and the identical 10^8, 10^9 and 10^10 rows (284 min, one core).
* **Blind reviewer** (`checks/reviewer/`). A separate Claude instance wrote its own program from the definition. It checks the prefix values
  (q_10, q_100, q_1000, q_{10^6}) and then restarts from a given state (n, q_n). It reproduces three segments of 10^9 terms exactly.
  It also runs Miller–Rabin on the chosen candidate, and on every candidate skipped before it, every 2^20 steps. The three segments:
  * from the verified q_{10^10}: q_{1.1·10^10} = 812,597,383,693 (max gap in the segment 6660, max index 594);
  * from q_{2.8·10^10}: q_{2.9·10^10} = 2,274,317,489,987, with max gap 9678 and max index 800 (the overall maximum);
  * from q_{2.9·10^10}: q_{3·10^10} = 2,357,570,574,809 (max gap in the segment 6966, max index 621).

## Earlier work

* The Erdős Problem a Day report is exact to 10^7.
* mocca95/erdos-472-prime-sequences is exact to 10^9.
* Our earlier repository is exact to 10^10.

AI: Claude Opus (Anthropic, via Claude Code) ran both programs; a separate Claude instance reviewed blind with its own program. No human referee.

`checks/reviewer/` holds the reviewer's program only; its run logs are not included in this repository. `results/time_ulam.txt` is the timing of the main run.

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, with its own short Python script (Miller–Rabin with the first 12 prime bases): the first 10,000 terms
give q_10 = 31, q_100 = 631, q_1000 = 12,829, q_10000 = 190,669, as in both logs, and q_800 − 1 = 9678 (the maximal gap). All 21 milestones
in `results/ulam_3e10.txt` are prime and increasing. The final lines of `results/ulam_3e10.txt` and `results/chk_3e10.txt` agree field by field,
and so do all their rows from 10 to 10^10. `src/ulam.c` and `checks/ulamchk.c` differ from the earlier repository only by the milestone and final
print lines. It did not rerun either program.
