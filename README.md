# Bad pairs in cyclic binary sequences

Code and logs for the paper *Proof of the Bad-Pair Conjecture for Cyclic Binary Sequences up to Radius Thirty-One* by Deep Bhattacharjee.

## The conjecture

Colour the positions of a cycle of length `n` with two colours. For a radius `k`, a *bad pair* is a pair of positions at cyclic distance at most `k` that have the same colour. Let `a_k` be the least number of bad pairs per position, over all `n` and all colourings. Equivalently, `n·k − n·a_k` is the largest cut of the circulant graph `C_n^k`, asymptotically in `n`.

Dębski, Lonc and Rzążewski (Discrete Applied Mathematics 225 (2017) 51–63) conjectured that

```
a_k = z_k = min over k/2 <= t <= k+1 of ( C(t,2) + C(k+1-t,2) ) / t ,
```

which is the value reached by the periodic colouring `0^t 1^t 0^t 1^t ...`.

## What the paper proves

* The conjecture holds for every `k <= 31` (exact computer proof with a checkable certificate, `src/verify.c`).
* For every `k`: the bound holds for every colouring in which any two neighbouring runs have total length at least `k`.
* For every `k`: the conjecture reduces to one inequality for clusters of short runs. This inequality is proved for clusters of total length at most `k+1` and for clusters of at most four runs.

## Files

| File | What it does |
|---|---|
| `src/verify.c` | For one radius `k`: computes `z_k`, runs Bellman–Ford on the de Bruijn graph of `k`-bit words with integer edge weights `den·cost − num`, re-checks the resulting potential on every edge, and counts the bad pairs of `(0^t 1^t)^m` directly. |
| `src/check_identity.py` | Exact rational checks of the run identity, the cluster splitting and the polynomial form of the block functional, on random cyclic words. |
| `src/check_blocks.py` | Exact checks of the closed forms for blocks of 2, 3 and 4 runs (`k <= 30`), the discriminant used for 3-run blocks, and an exhaustive search over blocks of up to 6 runs (`k <= 12`). |
| `logs/verify_k1-31.log` | Output of `verify` for `k = 1, ..., 31`: every line ends with `RESULT: a_k = z_k` and `certificate_violations=0`. |
| `logs/check_identity.log`, `logs/check_blocks.log` | Outputs of the two Python checks. |

## How to run

```
gcc -O2 -o verify src/verify.c
for k in $(seq 1 31); do ./verify $k; done
python3 src/check_identity.py
python3 src/check_blocks.py
```

`verify` uses `4·2^k` bytes of memory: 8 GiB for `k = 31`. On one core, `k = 31` takes about three minutes. The Python checks use only the standard library.

## Results

| k | z_k | k | z_k | k | z_k | k | z_k |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 9 | 24/7 | 17 | 27/4 | 25 | 181/18 |
| 2 | 1/2 | 10 | 27/7 | 18 | 93/13 | 26 | 199/19 |
| 3 | 1 | 11 | 17/4 | 19 | 53/7 | 27 | 207/19 |
| 4 | 4/3 | 12 | 14/3 | 20 | 8 | 28 | 113/10 |
| 5 | 7/4 | 13 | 51/10 | 21 | 42/5 | 29 | 82/7 |
| 6 | 11/5 | 14 | 11/2 | 22 | 141/16 | 30 | 267/22 |
| 7 | 13/5 | 15 | 65/11 | 23 | 157/17 | 31 | 138/11 |
| 8 | 3 | 16 | 19/3 | 24 | 164/17 | | |

## Licence

MIT (see `LICENSE`).
