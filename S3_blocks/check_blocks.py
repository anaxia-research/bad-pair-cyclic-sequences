"""S3. Exact checks for blocks of short runs (blocks with at most four runs).
 (a) closed forms for blocks with 2, 3, 4 runs and their nonnegativity, k <= 30;
 (b) the discriminant used for 3-run blocks, exact values for 3 <= k <= 31
     (it is below -24 for 4 <= k <= 31; the paper uses k <= 12);
 (c) exhaustive enumeration of all blocks with at most 6 runs for k <= 12:
     the least value of X over blocks with at least 2 runs is 2."""
from fractions import Fraction as F
def tau(m): return m*(m-1)//2 if m > 1 else 0
def data(k):
    W = lambda s: tau(k+1-s) if s < k else 0
    z = min(F(tau(t)+tau(k+1-t), t) for t in range(1, k+2) if 2*t >= k)
    eps = lambda x: x*x - (k+1+z)*x + F(k*(k+1), 2)
    return W, z, eps
def X(C, k):
    W, z, eps = data(k); tot = sum(eps(x) for x in C)
    for i in range(len(C)):
        s = C[i]
        for j in range(i+1, len(C)):
            s += C[j]
            if s >= k: break
            tot -= 2*(-1)**(j-i+1)*W(s)
    return tot
mins = {2: None, 3: None, 4: None}
for k in range(3, 31):
    W, z, eps = data(k)
    for a in range(1, k-1):
        for b in range(1, k-a):
            x2 = X([a, b], k); assert x2 == (k-z)*(a+b) - 2*a*b and x2 > 0
            for c in range(1, k-b):
                p = a+b+c-k; x3 = X([a, b, c], k)
                assert x3 == eps(a+c) + (k-z)*b - 2*tau(max(p, 0)) and x3 >= 0
                if mins[3] is None or x3 < mins[3][0]: mins[3] = (x3, k, (a, b, c))
                for d in range(1, k-c):
                    q = b+c+d-k; L = a+b+c+d; x4 = X([a, b, c, d], k)
                    if L >= k: assert x4 == eps(a+c) + eps(b+d) + 2*b*c - 2*tau(max(p, 0)) - 2*tau(max(q, 0))
                    else: assert x4 == (k-z)*L - 2*(a*b + a*d + c*d)
                    assert x4 >= 2
                    if mins[4] is None or x4 < mins[4][0]: mins[4] = (x4, k, (a, b, c, d))
print("(a) closed forms hold and X>0 for 2, 3, 4 runs, k=3..30; least 3-run value", mins[3], "least 4-run value", mins[4])
print("(b) discriminant -9k^2+18kz+z^2-14z+25 for k=3..31:")
for k in range(3, 32):
    W, z, eps = data(k); D = -9*k*k + 18*k*z + z*z - 14*z + 25
    print("   k=%d z=%s Delta=%s" % (k, z, D))
best = {}
def rec(cur, k):
    if len(cur) >= 2:
        x = X(cur, k)
        if k not in best or x < best[k][0]: best[k] = (x, tuple(cur))
    if len(cur) == 6: return
    for r in range(1, k-1):
        if cur and cur[-1] + r > k-1: continue
        rec(cur + [r], k)
for k in range(3, 13):
    rec([], k)
print("(c) least X over blocks with 2..6 runs:", {k: (str(v[0]), v[1]) for k, v in best.items()})
