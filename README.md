# Bad pairs in cyclic binary sequences

Code, certificates and logs for the paper *Proof of the Bad-Pair Conjecture for Cyclic Binary Sequences up to Radius Thirty-Four* by Deep Bhattacharjee.

## The conjecture

Colour the positions of a cycle of length `n` with two colours. For a radius `k`, a *bad pair* is a pair of positions at cyclic distance at most `k` that have the same colour. Let `a_k` be the least number of bad pairs per position, over all `n >= 2k+1` and all colourings. Equivalently, `k − a_k` is the maximum-cut density of the powers of cycles `C_n^k`.

Dębski, Lonc and Rzążewski (Discrete Applied Mathematics 225 (2017) 51–63) conjectured that

```
a_k = z_k = min over k/2 <= t <= k+1 of ( C(t,2) + C(k+1-t,2) ) / t ,
```

the value reached by the periodic colouring `0^t 1^t 0^t 1^t ...`. They checked it for `k <= 5` and proved `a_k >= sqrt(2k(k-1)) - k`, which is within about `0.41` of `z_k`.

## What the paper proves

* `a_k = z_k` for every `k <= 34`: exact computer proof with a checkable integer certificate (`S1_exact_check`).
* `a_k >= z_k - δ_k` with `δ_k < 0.016` for every `35 <= k <= 100`: exact rational sum-of-squares certificates (`S4_sum_of_squares`).
* For every `k`: the bound holds for every colouring in which any two neighbouring runs have total length at least `k`; the general case reduces to one inequality for blocks of short runs, proved for blocks of total length at most `k+1` and for blocks of at most four runs (`S2_identity`, `S3_blocks` check the formulas).

## Files

| Folder | Contents |
|---|---|
| `S1_exact_check/` | `verify.c`: Bellman–Ford on the de Bruijn graph of `k`-bit words with integer weights `den·cost − num`; potentials kept equal on complementary words and stored in 12 bits; edge-by-edge re-check on the full graph; direct count for `(0^t 1^t)^m`. `verify_k1-34.log`: every line ends with `RESULT: a_k = z_k` and `certificate_violations=0`. |
| `S2_identity/` | Exact checks of the run identity, the cluster splitting and the polynomial form of the block functional, with log. |
| `S3_blocks/` | Exact checks for blocks of 2, 3 and 4 runs and an exhaustive search over blocks of up to 6 runs, with log. |
| `S4_sum_of_squares/` | `certificates/cert_KNNN.txt` for `35 <= k <= 100`, the exact checker `check_cert.py`, its log, and `find_certificates.py` (how the certificates were found; needs `numpy` and `cvxpy`). |

## How to run

```
gcc -O2 -o verify S1_exact_check/verify.c
for k in $(seq 1 34); do ./verify $k; done          # k = 34 needs 12 GiB and about 15 minutes
python3 S2_identity/check_identity.py
python3 S3_blocks/check_blocks.py
python3 S4_sum_of_squares/check_cert.py S4_sum_of_squares/certificates/cert_K*.txt
```

The checkers use only the C and Python standard libraries.

## Values of z_k for k <= 34

| k | z_k | k | z_k | k | z_k | k | z_k |
|---|---|---|---|---|---|---|---|
| 1 | 0 | 9 | 24/7 | 17 | 27/4 | 25 | 181/18 |
| 2 | 1/2 | 10 | 27/7 | 18 | 93/13 | 26 | 199/19 |
| 3 | 1 | 11 | 17/4 | 19 | 53/7 | 27 | 207/19 |
| 4 | 4/3 | 12 | 14/3 | 20 | 8 | 28 | 113/10 |
| 5 | 7/4 | 13 | 51/10 | 21 | 42/5 | 29 | 82/7 |
| 6 | 11/5 | 14 | 11/2 | 22 | 141/16 | 30 | 267/22 |
| 7 | 13/5 | 15 | 65/11 | 23 | 157/17 | 31 | 138/11 |
| 8 | 3 | 16 | 19/3 | 24 | 164/17 | 32 | 298/23 |
|  |  |  |  | 33 | 107/8 | 34 | 331/24 |

## Licence

MIT (see `LICENSE`).
