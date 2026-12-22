"""S4. Exact check of the sum-of-squares certificates (Lemma on sums of squares).

Usage: python3 check_cert.py certs/cert_K*.txt

Certificate file format:
  K <radius k>
  v <v_0> ... <v_k>                 (rational numbers)
  t <p> <q> <b0> <b1> <b2> <w>      (a triangle: positions 0, p, p+q of a window,
                                     signs b0, b1, b2 in {1,-1}, rational weight w >= 0)

For every cyclic binary sequence of length n >= 2k+1 and every window s of k+1
consecutive terms (as +-1 values), (v.s)^2 >= 0 and (b0 s_0 + b1 s_p + b2 s_{p+q})^2 >= 1.
Summed over the n windows these give  Bad_k >= Lambda * n  with
  Lambda = k/2 - |v|^2 - 2*sum(w) - sum_d |1/2 - mu_d|,
where mu_d is the total coefficient that the certificate puts on distance d.
The program computes Lambda exactly (rational arithmetic), compares it with
z_k = min_{k/2 <= t <= k+1} (C(t,2) + C(k+1-t,2))/t and prints delta_k = z_k - Lambda."""
import sys
from fractions import Fraction as F
def tau(m): return m*(m-1)//2 if m > 1 else 0
worst = F(0)
for path in sys.argv[1:]:
    lines = open(path).read().split('\n')
    k = int(lines[0].split()[1]); v = [F(x) for x in lines[1].split()[1:]]
    assert len(v) == k+1
    mu = [F(0)]*(k+1); W = F(0); m = 0
    for i in range(k+1):
        for j in range(i+1, k+1): mu[j-i] += 2*v[i]*v[j]
    for ln in lines[2:]:
        if not ln.strip(): continue
        _, p, q, b0, b1, b2, w = ln.split(); p, q, b0, b1, b2 = map(int, (p, q, b0, b1, b2)); w = F(w)
        assert w >= 0 and p >= 1 and q >= 1 and p+q <= k and {b0, b1, b2} <= {1, -1}
        mu[p] += 2*b0*b1*w; mu[q] += 2*b1*b2*w; mu[p+q] += 2*b0*b2*w; W += w; m += 1
    res = sum(abs(F(1, 2)-mu[d]) for d in range(1, k+1))
    Lam = F(k, 2)-sum(x*x for x in v)-2*W-res
    z = min(F(tau(t)+tau(k+1-t), t) for t in range(1, k+2) if 2*t >= k)
    delta = z-Lam; worst = max(worst, delta)
    print('k=%d triangles=%d |v|^2=%.9f 2W=%.9f sum|1/2-mu_d|=%.2e Lambda=%.9f z_k=%s=%.9f delta_k=%.6f  RESULT: a_k >= z_k - %.6f'
          % (k, m, float(sum(x*x for x in v)), float(2*W), float(res), float(Lam), z, float(z), float(delta), float(delta)+5e-7))
print('largest delta_k over the files checked: %.6f' % float(worst))
