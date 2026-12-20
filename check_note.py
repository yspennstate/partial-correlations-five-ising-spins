import itertools, numpy as np
from fractions import Fraction as Fr
rng = np.random.default_rng(5)
def ising(n, J, h=None):
    st = np.array(list(itertools.product([-1,1], repeat=n)), float)
    E = np.einsum('si,ij,sj->s', st, np.triu(J,1), st)
    if h is not None: E = E + st @ h
    w = np.exp(E); return st, w/w.sum()
# 1. kappa formula and decomposition on random 7-site graphs, W = {a,b,1,2,3}
worst = 0; bad = 0; mink = 1e9; cnt = 0
for trial in range(200):
    n = 7; J = rng.exponential(0.5, (n,n)) * (rng.random((n,n)) < 0.7); J = np.triu(J,1); J = J + J.T
    st, p = ising(n, J)
    R = [0,1,2]; a, b = 3, 4
    G = (st*p[:,None]).T @ st
    W = [a,b]+R
    Ginv = np.linalg.inv(G[np.ix_(W,W)])
    if Ginv[0,1] > 1e-12: bad += 1
    # cubic coefficient of f_a = E[s_a | s_R]
    lam = [i for i in range(n) if i not in R]
    Jl = J[np.ix_(lam,lam)]
    def m(h, x):
        s2, p2 = ising(len(lam), Jl, h); return float((s2[:,lam.index(x)]*p2).sum())
    v = [J[r, lam] for r in R]
    for x in (a,b):
        kap_direct = sum(s1*s2*s3*m(s1*v[0]+s2*v[1]+s3*v[2], x) for s1 in (-1,1) for s2 in (-1,1) for s3 in (-1,1))/8
        H = lambda w: m(v[2]+w, x) + m(v[2]-w, x)
        kap_H = (H(v[0]+v[1]) - H(v[0]-v[1]))/4
        worst = max(worst, abs(kap_direct-kap_H)); mink = min(mink, -kap_direct); cnt += 1
        if kap_direct > 1e-13: bad += 1
print("ising: cases", cnt, "formula mismatch", worst, "violations", bad, "min(-kappa)", mink)
# 2. spin-1 example, exact rationals for the weights via floats in high precision is unnecessary: use mpmath-free float then exact check of sign with Fractions of exp? use float128-free: plain float
a_w = 4.2
J = np.zeros((4,4)); J[0,1]=0.319; J[0,3]=0.355; J[1,2]=3.561; J[2,3]=3.549; J = J+J.T
st = np.array(list(itertools.product([-1,0,1], repeat=4)), float)
E = np.einsum('si,ij,sj->s', st, np.triu(J,1), st)
w = np.exp(E) * np.prod(np.where(st==0, a_w, 1.0), axis=1); p = w/w.sum()
C = (st*p[:,None]).T @ st
Ci = np.linalg.inv(C)
print("spin-1 a=4.2: Cinv[0,2] =", Ci[0,2], " normalised", Ci[0,2]/np.sqrt(Ci[0,0]*Ci[2,2]), " cond", np.linalg.cond(C))
a_w = 4.0
w = np.exp(E) * np.prod(np.where(st==0, a_w, 1.0), axis=1); p = w/w.sum()
C = (st*p[:,None]).T @ st; Ci = np.linalg.inv(C)
print("spin-1 a=4.0: Cinv[0,2] =", Ci[0,2], " normalised", Ci[0,2]/np.sqrt(Ci[0,0]*Ci[2,2]))
