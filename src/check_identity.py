"""S2. Brute-force checks of the run identity, the cluster splitting and the
polynomial form of the block functional, in exact rational arithmetic, on random cyclic words."""
import random
from fractions import Fraction as F

def tau(m): return m*(m-1)//2 if m > 1 else 0

def setup(k):
    W = lambda s: tau(k+1-s) if s < k else 0
    g = lambda t: tau(t) + tau(k+1-t)
    z = min(F(g(t), t) for t in range(1, k+2) if 2*t >= k)
    return W, z

def bad(b, k):
    n = len(b); return sum(1 for x in range(n) for j in range(1, k+1) if b[x] == b[(x+j) % n])

def runs_of(b):
    n = len(b); s = next(i for i in range(n) if b[i] != b[i-1])
    c = b[s:] + b[:s]; r = [1]
    for i in range(1, n):
        if c[i] == c[i-1]: r[-1] += 1
        else: r.append(1)
    return r

def h(r, k): return sum(r-d for d in range(1, min(k, r-1)+1))

def identity_rhs(r, k):
    W, z = setup(k); rho = len(r); tot = sum(h(x, k) + W(x) for x in r); D = 0
    for i in range(rho):
        s = r[i]
        for l in range(2, rho):
            s += r[(i+l-1) % rho]
            if s >= k: break
            D += (-1)**l * W(s)
    return tot - 2*D

def X_block(C, k):
    W, z = setup(k); eps = lambda x: x*x - (k+1+z)*x + F(k*(k+1), 2)
    tot = sum(eps(x) for x in C)
    for i in range(len(C)):
        s = C[i]
        for j in range(i+1, len(C)):
            s += C[j]; tot -= 2*(-1)**(j-i+1)*W(s)
    return tot

def P_poly(C, k):
    W, z = setup(k); eps = lambda x: x*x - (k+1+z)*x + F(k*(k+1), 2)
    m = len(C); O = sum(C[0::2]); E = sum(C[1::2]); L = O + E
    if m % 2: P = eps(O) + (k-z)*E
    else: P = (k-z)*L - 2*sum(C[i]*C[j] for i in range(0, m, 2) for j in range(i+1, m, 2))
    corr = 0
    for i in range(m):
        s = C[i]
        for j in range(i+1, m):
            s += C[j]; corr += 2*(-1)**(j-i+1)*tau(max(s-k, 0))
    return P + corr

random.seed(1)
cnt = 0
for k in range(3, 13):
    W, z = setup(k)
    for trial in range(300):
        n = random.randint(2*k+1, 6*k)
        p = random.choice([0.15, 0.3, 0.5])
        b = [random.random() < 0.5]
        for _ in range(n-1): b.append(b[-1] if random.random() > p else not b[-1])
        if len(set(b)) < 2: continue
        r = runs_of(b)
        assert bad(b, k) == identity_rhs(r, k), (k, r)
        # cluster splitting: Bad - z n = sum of X over clusters (word with a long neighbouring sum)
        rho = len(r)
        if rho >= 2 and any(r[i] + r[(i+1) % rho] >= k for i in range(rho)):
            st = next(i for i in range(rho) if r[i-1] + r[i] >= k)
            rr = r[st:] + r[:st]; clusters = [[rr[0]]]
            for x in rr[1:]:
                if clusters[-1][-1] + x <= k-1: clusters[-1].append(x)
                else: clusters.append([x])
            tot = 0
            for C in clusters:
                if len(C) == 1: tot += h(C[0], k) + W(C[0]) - z*C[0]
                else: tot += X_block(C, k)
            assert bad(b, k) - z*n == tot, (k, r)
        cnt += 1
    for trial in range(300):
        m = random.randint(1, 8); C = [random.randint(1, k+1) for _ in range(m)]
        assert X_block(C, k) == P_poly(C, k), (k, C)
print("S2: identity, splitting and polynomial form confirmed on", cnt, "random words and 3000 random blocks (k = 3..12)")
