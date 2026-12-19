# Numerical check of the (smoothed) Hardy-Voronoi expansion used in the derivation:
#   E(x) ~ (x^{1/4}/pi) * sum_{n>=1} r2(n) n^{-3/4} cos(2 pi sqrt(n x) - 3 pi/4)
# and of the exact Poisson identity  E(x) = sqrt(x) * sum r2(n) J1(2 pi sqrt(n x))/sqrt(n)
# (conditionally convergent; we use a Gaussian-type damping/averaging to compare).
import numpy as np, math
from scipy.special import j1
M = 2_000_000
r2 = np.zeros(M+1, dtype=np.int64)
A = math.isqrt(M)
a = np.arange(-A, A+1)
for b in range(-A, A+1):
    s = a*a + b*b
    s = s[s <= M]
    np.add.at(r2, s, 1)
n = np.arange(1, M+1); w = r2[1:].astype(float)
cum = np.cumsum(r2)
def E_exact(x):  # x real
    return cum[int(math.floor(x))] - math.pi*x
print("x, exact E(x), J1 series (N terms=2e6), cos-asymptotic series")
for x in [1000.5, 12345.5, 99999.5, 500000.5, 1234567.5]:
    sq = np.sqrt(n*x)
    sJ = math.sqrt(x)*np.sum(w*j1(2*np.pi*sq)/np.sqrt(n))
    sC = x**0.25/np.pi*np.sum(w*n**-0.75*np.cos(2*np.pi*sq-0.75*np.pi))
    print(f"{x:>12}  {E_exact(x):10.3f}  {sJ:10.3f}  {sC:10.3f}")
# how short can the sum be?  truncation at n<=T: error ~ x^{1/2}/T^{1/2}
x = 1234567.5
print("truncation study at x=%.1f, exact E=%.3f, x^(1/3)=%.1f" % (x, E_exact(x), x**(1/3)))
for T in [10, 100, int(x**(1/3)), 1000, 10**4, 10**5, 10**6]:
    sq = np.sqrt(n[:T]*x)
    sJ = math.sqrt(x)*np.sum(w[:T]*j1(2*np.pi*sq)/np.sqrt(n[:T]))
    print(T, round(sJ,3))
