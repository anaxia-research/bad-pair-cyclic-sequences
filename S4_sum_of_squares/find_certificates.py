"""S4 (generator). Finds the sum-of-squares certificates numerically.

For each radius K given on the command line it solves the semidefinite program
  minimise tr(G) + 2*sum(w)  subject to  2*sum_i G[i,i+d] + 2*sum_j w_j c_d(T_j) = 1/2  (1 <= d <= K),
  G positive semidefinite, w >= 0,
over all triangles T = (p, q, signs) with p, q >= 1, p + q <= K, takes v = sqrt(lambda_max) * (top
eigenvector of G), rounds v and the weights to rationals with denominator 10^12 (weights below 1e-10
are dropped) and writes certificates/cert_KNNN.txt. Requires numpy and cvxpy (solver CLARABEL).
The certificates are then checked exactly by check_cert.py; this program is not needed for the proof."""
import sys, numpy as np, cvxpy as cp, time
from fractions import Fraction as F
def tau(m): return m*(m-1)//2 if m>1 else 0
for K in [int(a) for a in sys.argv[1:]]:
    t0=time.time(); n=K+1
    shapes=[(x,y,sg) for x in range(1,K) for y in range(1,K-x+1) for sg in [(1,1,1),(1,-1,-1),(1,1,-1),(1,-1,1)]]
    coef=np.zeros((K,len(shapes)))
    for g,(x,y,sg) in enumerate(shapes):
        coef[x-1,g]+=2*sg[0]*sg[1]; coef[y-1,g]+=2*sg[1]*sg[2]; coef[x+y-1,g]+=2*sg[0]*sg[2]
    P=cp.Variable((n,n),PSD=True); lam=cp.Variable(len(shapes),nonneg=True)
    cons=[2*cp.sum(cp.diag(P,d))+coef[d-1]@lam==0.5 for d in range(1,K+1)]
    prob=cp.Problem(cp.Minimize(cp.trace(P)+2*cp.sum(lam)),cons); prob.solve(solver='CLARABEL')
    w,V=np.linalg.eigh(P.value); v=V[:,-1]*np.sqrt(max(w[-1],0)); v*=np.sign(v.sum())
    D=10**12
    with open('certificates/cert_K%03d.txt'%K,'w') as f:
        f.write('K %d\n'%K)
        f.write('v '+' '.join('%d/%d'%(round(x*D),D) for x in v)+'\n')
        for (x,y,sg),l in zip(shapes,lam.value):
            q=round(l*D)
            if q>=100: f.write('t %d %d %d %d %d %d/%d\n'%(x,y,sg[0],sg[1],sg[2],q,D))
    z=min(F(tau(t)+tau(K+1-t),t) for t in range(1,K+2) if 2*t>=K)
    print('K %d SDP bound %.6f z_K %.6f gap %.5f rank-check top2 eig %.2e %.2e time %.0fs'%(K,K/2-prob.value,float(z),float(z)-(K/2-prob.value),w[-1],w[-2],time.time()-t0),flush=True)
