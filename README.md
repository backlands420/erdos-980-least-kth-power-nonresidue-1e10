# Erdős #980 — exact census of least k-th power nonresidues, k=2..12, extended from p<10^8 to p<10^10

Finite computational partial result for Erdős problem #980 (for k≥2 let n_k(p) be the least positive integer that is not a k-th power residue mod p; is Σ_{p<x, p≡1 mod k} n_k(p) ~ c_k x/log x? Yes: Erdős for k=2, Elliott in general; the problem is settled). This repository does **not** solve anything and claims no prize. It extends the exact table of David Balsa (erdos-980-least-kth-power-nonresidue-census, p<10^8) by a factor 100.

## Results (exact)

Checkpoints X = 10^3,…,10^10 for every k=2..12 (count, sum, maximum, first prime attaining the maximum, full distribution of n_k(p)) are in `data/results980_to_1e10.txt`. Rows X ≤ 10^8 are identical to Balsa's table. Headline rows at X = 10^10:

| k | #{p<10^10, p=1 mod k} | sum n_k(p) | mean | max | first p |
|---|---|---|---|---|---|
| 2 | 455,052,510 | 1,671,924,213 | 3.674135 | 101 | 7,979,490,791 |
| 3 | 227,523,123 | 613,054,703 | 2.694472 | 59 | 2,741,702,809 |
| 4 | 227,523,275 | 551,704,133 | 2.424825 | 41 | 2,548,495,849 |
| 5 | 113,761,519 | 262,023,278 | 2.303268 | 31 | 858,613,901 |
| 6 | 227,523,123 | 508,460,988 | 2.234766 | 29 | 1,785,200,041 |
| 7 | 75,840,762 | 166,181,130 | 2.191185 | 29 | 945,552,637 |
| 8 | 113,758,759 | 264,186,119 | 2.322337 | 23 | 200,893,081 |
| 9 | 75,841,588 | 162,231,484 | 2.139083 | 23 | 1,032,532,939 |
| 10 | 113,761,519 | 241,721,913 | 2.124813 | 23 | 2,859,731,111 |
| 11 | 45,504,543 | 95,980,997 | 2.109262 | 19 | 781,712,537 |
| 12 | 113,759,426 | 240,455,811 | 2.113722 | 19 | 3,530,892,121 |

k=2: sum*ln(10^10)/10^10 = 3.849748

The maximum 101 for k=2 first occurs at p = 7,979,490,791 (at 10^9 it was 83 at 131,486,759; at 10^8, 67). For k=2, Σ n_2(p)·ln X/X = 3.895651 (X=10^8) and 3.849748 (X=10^10).

## Method

`src/s980.c` (C, OpenMP): segmented sieve of primes up to X; for each prime p and each k in 2..12 with k | p−1, test a = 2,3,5,7,… in order (n_k(p) is prime) and stop at the first a with a^((p−1)/k) ≠ 1 mod p (Montgomery arithmetic, 128-bit products). `./s980 10000000000` takes about 3 min on 4 cores; `./s980 X LO` prints the summary for primes in [LO,X). `src/s980_32bit_check.c` is an earlier 32-bit Montgomery version (valid for X ≤ 2^30) used for a first run to 10^9; it gives the same rows as the 128-bit version up to 10^9.

## Verification

- Rows X ≤ 10^8 reproduce Balsa's table (counts, sums, maxima, first primes).
- The k=2 count at 10^10 is 455,052,510 = π(10^10) − 1 (π(10^10) = 455,052,511).
- A separate Claude instance, given only the definition, wrote its own program (validated against brute-force tables of k-th powers for all p<300) and reproduced 22 of 22 rows (count, sum, max, first prime at the max, numbers with n_k=2,3,5,7) on the windows [9·10^8, 9.1·10^8) and [5·10^9, 5.01·10^9) (review/blind_results.txt, data/windows_reference.txt).
- Not independently checked: the full cumulative sums and distributions for p<10^9 and p<10^10 (they rest on my program; the windows cover 0.2% of the range).

## Authorship

backlands420. Programs and text by Claude (Anthropic, via Claude Code); the submitter did not check the mathematics personally. No human referee. Not a priority claim: Balsa's census above is the previous table.

Second session (before publishing): every row for X = 10^3..10^6 (all k) recomputed by brute force (equal); every row's distribution checked to sum to its count and sum; n_k(p) recomputed directly at the maxima listed for 10^10 (equal). For k=2 the first primes attaining each maximum are already in OEIS (A000229, A147970) and are not claimed here.
