# Erdős #398 and the Gauss Circle Problem

Notes on computational and theoretical approaches to Erdős problem #398 (Brocard’s problem: are \(n=4,5,7\) the only solutions of \(n!+1=m^2\)?) and related work on the Gauss circle problem.

## Gauss circle problem

Write \(N(R)\) for the number of integer points with \(|k|\le R\), and \(E(R)=N(R)-\pi R^2\). Gauss’s unit-square argument gives \(E=O(R)\). The standard derivation of the better bound \(E=O(R^{2/3})\) (Sierpiński’s exponent) goes:

1. Smooth. Take a smooth bump \(\rho\ge 0\) supported in the unit disc with \(\int\rho=1\), and set \(\rho_\varepsilon(x)=\varepsilon^{-2}\rho(x/\varepsilon)\). Then \(\chi_{(R-\varepsilon)}\ast\rho_\varepsilon\le\chi_R\le\chi_{(R+\varepsilon)}\ast\rho_\varepsilon\) pointwise.
2. Poisson summation. \(\sum_k(\chi_R\ast\rho_\varepsilon)(k)=\pi R^2+R\cdot\sum_{k\neq 0}J_1(2\pi R|k|)/|k|\cdot\hat\rho(\varepsilon k)\).
3. Bound each term. Since \(|J_1(t)|\ll t^{-1/2}\) and \(\hat\rho\) decays rapidly, each term is \(\ll R^{1/2}|k|^{-3/2}\cdot\min(1,(\varepsilon|k|)^{-2})\). Summing over \(k\) gives \(O(R^{1/2}\varepsilon^{-1/2})\).
4. Sandwich and balance. \(E(R)\ll R\varepsilon+R^{1/2}\varepsilon^{-1/2}\). Choosing \(\varepsilon=R^{-1/3}\) gives \(E(R)=O(R^{2/3})\).

Step 3 is where it stops: it discards the oscillation of \(J_1\). Keeping it gives, with \(x=R^2\),

\[
E(x)\approx\frac{x^{1/4}}{\pi}\sum_{n\ge 1}r_2(n)\,n^{-3/4}\cos(2\pi\sqrt{nx}-3\pi/4).
\]

Every exponent below \(2/3\) comes from proving cancellation in this sum. From memory (not checkable here), the record radius exponents are \(131/208\approx 0.6298\) (Huxley) and \(517/824\approx 0.6274\) (Bourgain–Watt); Hardy showed \(1/2\) itself is impossible. I can’t beat these.

### Numerics

I computed \(E(x)\) exactly for every \(x\) up to \(2^{32}\approx 4.3\cdot 10^9\); the code agrees with a brute-force count of \(N(10^6)=3\,141\,549\).

| Range of \(x\) | max \(E\) | min \(E\) | extreme of \(\lvert E\rvert/x^{1/4}\) | extreme of \(\lvert E\rvert/x^{1/3}\) |
|----------------|-----------|-----------|---------------------------------------|---------------------------------------|
| \(2^{20}\)–\(2^{21}\) | 188.4 | −280.7 | 7.60 | 2.28 |
| \(2^{24}\)–\(2^{25}\) | 432.4 | −562.0 | 7.60 | 1.81 |
| \(2^{28}\)–\(2^{29}\) | 848.2 | −1228.2 | 9.24 | 1.81 |
| \(2^{31}\)–\(2^{32}\) | 1499.1 | −2351.8 | 9.30 | 1.47 |

**Fitted exponent.** The extreme values grow like \(x^{0.279}\) over \(2^{20}\)–\(2^{32}\), i.e. radius exponent about 0.56, and the fit drifts down as the range widens. This is consistent with the conjectured \(1/2\) but proves nothing.

**Mean square.** \(\int_0^X E^2\,dx/X^{3/2}\) settles at 1.6940, so \(E\) is typically of size \(R^{1/2}\), consistent with the known mean-square law.

**Series check.** At \(x=1\,234\,567.5\) the exact error is 52.81 and the series above gives 52.97 with \(2\cdot 10^6\) terms.

## Erdős #398

I'm going from memory that #398 is Brocard’s problem: are \(n=4,5,7\) the only solutions of \(n!+1=m^2\)? I have no internet access here, so I could not confirm the numbering or whether its status has changed recently. If you have a specific claimed proof in mind, send it and I'll check it line by line.

### Conditional proof (Overholt’s argument via abc)

Apply abc to \(1+n!=m^2\). The radical is at most \(m\cdot\prod_{p\le n}p<m\cdot 4^n\). With \(\varepsilon=1/2\) this gives \(m^2\le K\cdot m^{3/2}\cdot 8^n\), so \(n!<m^2\le K^4\cdot 4096^n\), which fails for large \(n\). So there are finitely many solutions, but with no computable bound.

### Where an unconditional proof stalls

Since \(m\) is odd, write \(m=2u+1\), so \(n!/4=u(u+1)\). Every odd prime power in \(n!\) must then fall entirely into \(u\) or \(u+1\) (for \(n=7\): \(1260=35\cdot 36\)). I know of no unconditional tool that rules out such a split, and I did not find one.

### Computation

I checked every \(n\le 10^9\) by testing whether \(n!+1\) is a quadratic residue modulo 40 primes just above \(10^9\). Only \(n=4,5,7\) survive. A non-residue is a rigorous certificate that \(n!+1\) is not a square, so this is a proof for that range, assuming the code is correct. The rejection counts halve at each test as expected, and the hardest non-solution fell at test 29 of 40. This reproduces a known result (Berndt–Galway, 2000); I recall later searches reaching far higher.

## Files

- `gauss.go` — exact computation of the Gauss circle error up to large \(X\)
- `gauss_results.txt` — output of the \(2^{32}\) run
- `voronoi.py` — numerical check of the Hardy–Voronoi expansion
- `brocard.go` — search for Brocard solutions up to \(10^9\) via quadratic non-residues
- `brocard_results.txt` — output of the \(10^9\) run

Output from Grok

--------

Claude Fable 5.2 output

I'll start by checking what the sandbox offers, since both parts benefit from actual computation alongside the derivations.

which gcc cc clang python3; python3 -c "import numpy, scipy, sympy, mpmath; print(numpy.__version__, scipy.__version__, sympy.__version__, mpmath.__version__)"; nproc; free -g | head -2
/usr/local/bin/python3
2.2.6 1.16.1 1.12 1.3.0
1
               total        used        free      shared  buff/cache   available
Mem:               4           0           4           0           0           4
Thinking 7s
python3 -c "
for m in ['numba','gmpy2','cython','Cython','primesieve','flint','cffi','llvmlite','pythran','jax','torch']:
    try:
        __import__(m); print(m,'OK')
    except Exception as e: print(m,'no')
"; which tcc g++ gfortran rustc go java node julia 2>/dev/null; python3 --version
numba no
gmpy2 no
cython no
Cython no
primesieve no
flint no
cffi OK
llvmlite OK
pythran no
jax no
torch no
/opt/rust/bin/rustc
/usr/local/go/bin/go
/usr/bin/node
Python 3.11.17
Thinking
mkdir -p /tmp/w && cd /tmp/w
cat > h.rs <<'E'
fn main(){ println!("hi rust"); }
E
/opt/rust/bin/rustc -O h.rs 2>&1 | tail -3; ./h
cat > h.go <<'E'
package main
import "fmt"
func main(){ fmt.Println("hi go") }
E
export HOME=/tmp GOCACHE=/tmp/gocache; /usr/local/go/bin/go build -o hgo h.go 2>&1 | tail -3; ./hgo

error: aborting due to 1 previous error

hi go
bash: line 5: ./h: No such file or directory
Thinking 1m, 26s
cd /tmp/w
cat > brocard.go <<'E'
package main

// Search for n <= N with n!+1 a perfect square (Brocard / Erdos #398).
// For K primes p_j > N we maintain n! mod p_j (Montgomery form) and reject n
// as soon as n!+1 is a quadratic NON-residue mod some p_j.  A true square
// can never be rejected; a non-square survives all K tests w.p. ~2^-K.
import (
	"fmt"
	"math/big"
	"os"
	"strconv"
	"time"
)

const K = 40

func main() {
	N, _ := strconv.ParseUint(os.Args[1], 10, 64)
	var p, fM, nM, oneM [K]uint64
	var pinv [K]uint32
	// K primes just above max(N, 1e9), all < 2^31
	c := N + 1
	if c < 1000000000 {
		c = 1000000000
	}
	if c%2 == 0 {
		c++
	}
	for j := 0; j < K; c += 2 {
		if new(big.Int).SetUint64(c).ProbablyPrime(0) { // BPSW: exact below 2^64
			p[j] = c
			j++
		}
	}
	if p[K-1] >= 1<<31 {
		panic("prime too large")
	}
	for j := 0; j < K; j++ {
		// -p^{-1} mod 2^32 by Newton
		x := uint32(p[j])
		inv := x
		for i := 0; i < 5; i++ {
			inv *= 2 - x*inv
		}
		pinv[j] = -inv
		oneM[j] = (1 << 32) % p[j]
		fM[j] = oneM[j] // 0! = 1
		nM[j] = 0
	}
	redc := func(t uint64, j int) uint64 {
		m := uint32(t) * pinv[j]
		u := (t + uint64(m)*p[j]) >> 32
		if u >= p[j] {
			u -= p[j]
		}
		return u
	}
	var hist [K + 1]uint64 // hist[i] = #n rejected at test i (0-based); hist[K] = survivors
	start := time.Now()
	step := N / 10
	if step == 0 {
		step = 1
	}
	for n := uint64(1); n <= N; n++ {
		for j := 0; j < K; j++ {
			a := nM[j] + oneM[j]
			if a >= p[j] {
				a -= p[j]
			}
			nM[j] = a
			m := uint32(fM[j]*a) * pinv[j]
			u := (fM[j]*a + uint64(m)*p[j]) >> 32
			if u >= p[j] {
				u -= p[j]
			}
			fM[j] = u
		}
		j := 0
		for ; j < K; j++ {
			v := fM[j] + oneM[j] // Montgomery form of n!+1
			if v >= p[j] {
				v -= p[j]
			}
			if v == 0 {
				continue // n!+1 = 0 mod p: cannot reject
			}
			// Euler criterion: v^((p-1)/2)
			e := (p[j] - 1) / 2
			r := oneM[j]
			b := v
			for e > 0 {
				if e&1 == 1 {
					r = redc(r*b, j)
				}
				b = redc(b*b, j)
				e >>= 1
			}
			if r != oneM[j] {
				break // non-residue -> n!+1 is not a square
			}
		}
		hist[j]++
		if j == K {
			fmt.Printf("SURVIVOR n=%d (passes all %d residue tests)\n", n, K)
		}
		if n%step == 0 {
			fmt.Fprintf(os.Stderr, "progress n=%d  %.1fs\n", n, time.Since(start).Seconds())
		}
	}
	fmt.Printf("N=%d K=%d primes %d..%d  time %.1fs\n", N, K, p[0], p[K-1], time.Since(start).Seconds())
	fmt.Println("rejected-at-test histogram (first 12):", hist[:12])
	mx := 0
	for i := 0; i < K; i++ {
		if hist[i] > 0 {
			mx = i
		}
	}
	fmt.Printf("deepest rejection happened at test #%d (1-based); survivors=%d\n", mx+1, hist[K])
}
E
export HOME=/tmp GOCACHE=/tmp/gocache; /usr/local/go/bin/go build -o brocard brocard.go && ./brocard 10000000
SURVIVOR n=4 (passes all 40 residue tests)
SURVIVOR n=5 (passes all 40 residue tests)
SURVIVOR n=7 (passes all 40 residue tests)
N=10000000 K=40 primes 1000000007..1000000801  time 4.5s
rejected-at-test histogram (first 12): [5001688 2499871 1250314 623646 312375 155889 78199 39216 19458 9675 4910 2386]
deepest rejection happened at test #28 (1-based); survivors=3
progress n=1000000  0.5s
progress n=2000000  1.0s
progress n=3000000  1.4s
progress n=4000000  1.8s
progress n=5000000  2.3s
progress n=6000000  2.7s
progress n=7000000  3.2s
progress n=8000000  3.7s
progress n=9000000  4.2s
progress n=10000000  4.5s
Thinking 1s
cd /tmp/w
nohup ./brocard 1000000000 > brocard_1e9.out 2> brocard_1e9.err &
echo started
cat > gauss.go <<'E'
package main

// Exact computation of the Gauss circle error  E(x) = N(x) - pi*x,
// N(x) = #{(a,b) in Z^2 : a^2+b^2 <= x}, for ALL x up to X (segmented r2 sieve).
// On [n,n+1) E is linear decreasing, so extremes are E(n) and E((n+1)^-).
import (
	"fmt"
	"math"
	"os"
	"strconv"
)

func isqrt(v int64) int64 {
	if v < 0 {
		return -1
	}
	s := int64(math.Sqrt(float64(v)))
	for s*s > v {
		s--
	}
	for (s+1)*(s+1) <= v {
		s++
	}
	return s
}

func main() {
	X, _ := strconv.ParseInt(os.Args[1], 10, 64)
	const S = int64(1 << 22)
	seg := make([]uint16, S)
	type rec struct {
		maxE, minE       float64
		argmax, argmin   int64
		intE2            float64
	}
	recs := make([]rec, 64)
	for i := range recs {
		recs[i].maxE = math.Inf(-1)
		recs[i].minE = math.Inf(1)
	}
	var N int64 = 0
	totalInt := 0.0
	for L := int64(0); L <= X; L += S {
		H := L + S - 1 // inclusive
		if H > X {
			H = X
		}
		for i := range seg {
			seg[i] = 0
		}
		// pairs a >= b >= 0 with L <= a^2+b^2 <= H
		amin := isqrt((L+1)/2)
		if amin*amin*2 < L {
			amin++
		}
		amax := isqrt(H)
		for a := amin; a <= amax; a++ {
			a2 := a * a
			var bmin int64 = 0
			if L > a2 {
				bmin = isqrt(L - a2)
				if bmin*bmin < L-a2 {
					bmin++
				}
			}
			bmax := isqrt(H - a2)
			if bmax > a {
				bmax = a
			}
			if bmin > bmax {
				continue
			}
			b := bmin
			if b == 0 {
				if a == 0 {
					seg[0-L] += 1
				} else {
					seg[a2-L] += 4
				}
				b = 1
			}
			top := bmax
			if top == a {
				top = a - 1
			}
			idx := a2 + b*b - L
			for ; b <= top; b++ {
				seg[idx] += 8
				idx += 2*b + 1
			}
			if bmax == a && a > 0 && bmin <= a {
				seg[2*a2-L] += 4
			}
		}
		for n := L; n <= H; n++ {
			N += int64(seg[n-L])
			if n == 0 {
				continue
			}
			ep := float64(N) - math.Pi*float64(n)
			em := ep - math.Pi
			j := 63 - leadingZeros(uint64(n))
			r := &recs[j]
			if ep > r.maxE {
				r.maxE = ep
				r.argmax = n
			}
			if em < r.minE {
				r.minE = em
				r.argmin = n + 1
			}
			r.intE2 += (ep*ep*ep - em*em*em) / (3 * math.Pi)
		}
	}
	fmt.Printf("X=%d  N(X)=%d\n", X, N)
	fmt.Println("j  range=[2^j,2^(j+1))  maxE  argmax  minE  arginf  sup|E|/x^(1/4)  sup|E|/x^(1/3)  cumInt(E^2)/x^(3/2)")
	for j := 0; j < 64; j++ {
		r := recs[j]
		if math.IsInf(r.maxE, -1) {
			continue
		}
		totalInt += r.intE2
		hi := math.Pow(2, float64(j+1))
		if float64(X) < hi {
			hi = float64(X) + 1
		}
		s4 := math.Max(r.maxE/math.Pow(float64(r.argmax), 0.25), -r.minE/math.Pow(float64(r.argmin), 0.25))
		s3 := math.Max(r.maxE/math.Pow(float64(r.argmax), 1.0/3), -r.minE/math.Pow(float64(r.argmin), 1.0/3))
		fmt.Printf("%d %.4f %d %.4f %d %.4f %.4f %.5f\n", j, r.maxE, r.argmax, r.minE, r.argmin, s4, s3, totalInt/math.Pow(hi, 1.5))
	}
}

func leadingZeros(x uint64) int {
	n := 0
	for x&(1<<63) == 0 {
		x <<= 1
		n++
	}
	return n
}
E
export HOME=/tmp GOCACHE=/tmp/gocache; /usr/local/go/bin/go build -o gauss gauss.go && time ./gauss 1000000 | tail -25
# brute-force cross-check of N(x) for small x
python3 -c "
import math
def N(x):
    r=math.isqrt(x); return sum(2*math.isqrt(x-a*a)+1 for a in range(-r,r+1))
print(N(10**6), N(10**6)-math.pi*10**6)
"
started
X=1000000  N(X)=3141549
j  range=[2^j,2^(j+1))  maxE  argmax  minE  arginf  sup|E|/x^(1/4)  sup|E|/x^(1/3)  cumInt(E^2)/x^(3/2)
0 1.8584 1 -1.2832 2 1.8584 1.8584 0.32003
1 2.7168 2 -3.5664 4 2.5218 2.2467 0.98072
2 5.2920 5 -4.1327 8 3.5390 3.0948 1.46619
3 5.5841 10 -5.2655 16 3.1402 2.5919 1.34449
4 7.3186 26 -9.5398 25 4.2663 3.2626 1.64317
5 10.4956 53 -8.9380 49 3.8899 2.7941 1.56208
6 10.2567 90 -11.7345 97 3.7391 2.5539 1.48280
7 13.8673 234 -15.3893 144 4.4425 2.9361 1.56220
8 17.8231 425 -22.1061 481 4.7204 2.8214 1.65762
9 27.3896 986 -25.0794 841 4.8878 2.7519 1.68830
10 28.2925 1700 -32.0969 1844 4.8980 2.6174 1.64482
11 35.5850 3400 -42.8485 3961 5.4011 2.7081 1.68787
12 43.7006 5525 -51.5554 7921 5.4649 2.5863 1.68224
13 48.4097 9701 -63.0225 15121 5.6833 2.5486 1.69163
14 59.0665 17225 -79.7969 31681 5.9812 2.5219 1.68764
15 74.4419 64181 -97.8429 58081 6.3026 2.5265 1.69386
16 84.6076 121252 -123.1111 114244 6.6964 2.5372 1.69123
17 110.6021 233546 -151.2206 201601 7.1365 2.5790 1.69412
18 137.2724 457317 -172.9216 459649 6.6411 2.2406 1.69262
19 167.2415 905130 -212.6956 776161 7.1659 2.3144 1.69468
3141549 -43.65358979301527

real	0m0.072s
user	0m0.035s
sys	0m0.000s
Thinking 0s
cd /tmp/w
nohup ./gauss 10000000000 > gauss_1e10.out 2> gauss_1e10.err &
sleep 45; cat brocard_1e9.err | tail -2; cat gauss_1e10.out | head -3

Done

Thinking 1s
cd /tmp/w
cat > voronoi.py <<'E'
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
E
python3 voronoi.py; tail -1 brocard_1e9.err; head -2 gauss_1e10.out
x, exact E(x), J1 series (N terms=2e6), cos-asymptotic series
      1000.5       5.837       5.804       5.820
     12345.5      12.468      12.524      12.514
     99999.5      15.305      16.231      16.224
    500000.5       7.102       8.873       8.868
   1234567.5      52.812      52.973      52.971
truncation study at x=1234567.5, exact E=52.812, x^(1/3)=107.3
10 47.801
100 56.696
107 59.294
1000 52.494
10000 57.501
100000 55.664
1000000 53.603
Thinking 1s
cd /tmp/w; sleep 150; tail -1 brocard_1e9.err; cat gauss_1e10.out | tail -16; ps aux | grep -E "brocard|gauss" | grep -v grep | wc -l
0
Thinking 0s
cd /tmp/w; ls -la; cat brocard_1e9.err brocard_1e9.out gauss_1e10.err gauss_1e10.out 2>&1 | tail
total 5956
drwxr-xr-x 2 root root    4096 Dec 19 18:38 .
drwxrwxrwt 4 root root    4096 Dec 19 18:37 ..
-rwxr-xr-x 1 root root 2220022 Dec 19 18:37 brocard
-rw-r--r-- 1 root root    2592 Dec 19 18:37 brocard.go
-rw-r--r-- 1 root root       0 Dec 19 18:37 brocard_1e9.err
-rw-r--r-- 1 root root     129 Dec 19 18:37 brocard_1e9.out
-rwxr-xr-x 1 root root 1939944 Dec 19 18:37 gauss
-rw-r--r-- 1 root root    2815 Dec 19 18:37 gauss.go
-rw-r--r-- 1 root root       0 Dec 19 18:37 gauss_1e10.err
-rw-r--r-- 1 root root       0 Dec 19 18:37 gauss_1e10.out
-rw-r--r-- 1 root root    2528 Dec 19 18:35 h.4i44fri3z4m4qxyc4zhmxuawl.rcgu.o
-rw-r--r-- 1 root root      62 Dec 19 18:35 h.go
-rw-r--r-- 1 root root    3128 Dec 19 18:35 h.h.ab5cc244f45fa47a-cgu.0.rcgu.o
-rw-r--r-- 1 root root      34 Dec 19 18:35 h.rs
-rwxr-xr-x 1 root root 1895260 Dec 19 18:35 hgo
-rw-r--r-- 1 root root    1415 Dec 19 18:38 voronoi.py
SURVIVOR n=4 (passes all 40 residue tests)
SURVIVOR n=5 (passes all 40 residue tests)
SURVIVOR n=7 (passes all 40 residue tests)
Thinking 3s
cd /tmp/w; (time ./gauss 1000000000) 2>&1 | tail -18
16 84.6076 121252 -123.1111 114244 6.6964 2.5372 1.69123
17 110.6021 233546 -151.2206 201601 7.1365 2.5790 1.69412
18 137.2724 457317 -172.9216 459649 6.6411 2.2406 1.69262
19 167.2415 905130 -212.6956 776161 7.1659 2.3144 1.69345
20 188.3822 1764425 -280.7161 1860490 7.6008 2.2824 1.69319
21 254.9580 3823306 -336.8763 4112656 7.4807 2.1026 1.69356
22 318.3407 7646609 -423.0148 7441954 8.0990 2.1667 1.69299
23 367.9870 15675545 -474.0090 15657472 7.5354 1.8947 1.69354
24 432.3652 30727658 -561.9740 29953729 7.5963 1.8095 1.69379
25 480.8865 34307381 -692.3087 62204769 7.7955 1.7473 1.69392
26 585.6237 113005576 -1004.5497 133055770 9.3533 1.9677 1.69383
27 682.0983 257133029 -1108.7291 260467205 8.7274 1.7361 1.69390
28 848.2182 496731610 -1228.1568 311875200 9.2418 1.8110 1.69390
29 997.1412 968670820 -1630.0500 933851529 9.3246 1.6677 1.69395

real	0m29.369s
user	0m29.099s
sys	0m0.087s
Thinking 3s
cd /tmp/w
python3 - <<'E'
s = open('brocard.go').read()
s = s.replace('''import (
	"fmt"''', '''import (
	"encoding/gob"
	"fmt"''')
s = s.replace('''	N, _ := strconv.ParseUint(os.Args[1], 10, 64)''', '''	N, _ := strconv.ParseUint(os.Args[1], 10, 64)
	limit, _ := strconv.ParseFloat(os.Args[2], 64) // seconds per invocation
	stateFile := os.Args[3]''')
s = s.replace('''	var hist [K + 1]uint64 // hist[i] = #n rejected at test i (0-based); hist[K] = survivors
	start := time.Now()''', '''	var hist [K + 1]uint64 // hist[i] = #n rejected at test i (0-based); hist[K] = survivors
	start := time.Now()
	n0 := uint64(1)
	var surv []uint64
	type State struct {
		Next     uint64
		P, FM, NM [K]uint64
		Hist     [K + 1]uint64
		Surv     []uint64
	}
	if f, err := os.Open(stateFile); err == nil {
		var st State
		if gob.NewDecoder(f).Decode(&st) != nil || st.P != p {
			panic("bad state")
		}
		f.Close()
		n0, fM, nM, hist, surv = st.Next, st.FM, st.NM, st.Hist, st.Surv
	}
	save := func(next uint64) {
		f, _ := os.Create(stateFile + ".tmp")
		gob.NewEncoder(f).Encode(State{next, p, fM, nM, hist, surv})
		f.Close()
		os.Rename(stateFile+".tmp", stateFile)
	}''')
s = s.replace("for n := uint64(1); n <= N; n++ {", "for n := n0; n <= N; n++ {")
s = s.replace('''			fmt.Printf("SURVIVOR n=%d (passes all %d residue tests)\\n", n, K)
		}''', '''			surv = append(surv, n)
		}
		if n&0xFFFFF == 0 && time.Since(start).Seconds() > limit {
			save(n + 1)
			fmt.Printf("checkpoint: done through n=%d, survivors so far %v\\n", n, surv)
			return
		}''')
s = s.replace('''		if n%step == 0 {
			fmt.Fprintf(os.Stderr, "progress n=%d  %.1fs\\n", n, time.Since(start).Seconds())
		}
''', '')
s = s.replace('''	step := N / 10
	if step == 0 {
		step = 1
	}
''','')
s = s.replace('''	fmt.Printf("N=%d K=%d primes''', '''	save(N + 1)
	fmt.Println("FINISHED. survivors:", surv)
	fmt.Printf("N=%d K=%d primes''')
open('brocard2.go','w').write(s)
E
export HOME=/tmp GOCACHE=/tmp/gocache; /usr/local/go/bin/go build -o brocard2 brocard2.go || exit 1
# test: checkpointed run must reproduce the uninterrupted 1e7 histogram
rm -f t.state; ./brocard2 10000000 1 t.state; ./brocard2 10000000 1 t.state; ./brocard2 10000000 100 t.state
rm -f b9.state; ./brocard2 1000000000 100 b9.state
checkpoint: done through n=3145728, survivors so far [4 5 7]
checkpoint: done through n=6291456, survivors so far [4 5 7]
FINISHED. survivors: [4 5 7]
N=10000000 K=40 primes 1000000007..1000000801  time 1.7s
rejected-at-test histogram (first 12): [5001688 2499871 1250314 623646 312375 155889 78199 39216 19458 9675 4910 2386]
deepest rejection happened at test #28 (1-based); survivors=3
checkpoint: done through n=236978176, survivors so far [4 5 7]
Thinking 0s
cd /tmp/w; ./brocard2 1000000000 150 b9.state
checkpoint: done through n=586153984, survivors so far [4 5 7]
cd /tmp/w; sleep 1; echo ok
ok
cd /tmp/w; ./brocard2 1000000000 160 b9.state
checkpoint: done through n=945815552, survivors so far [4 5 7]
cd /tmp/w; ./brocard2 1000000000 160 b9.state | tee brocard_final.txt; (time timeout 170 ./gauss 4294967295 > gauss_2e32.out) 2>&1 | grep real; tail -6 gauss_2e32.out
FINISHED. survivors: [4 5 7]
N=1000000000 K=40 primes 1000000007..1000000801  time 24.2s
rejected-at-test histogram (first 12): [500024419 249984242 124999988 62493211 31250792 15627934 7810113 3906483 1951646 976452 487754 243680]
deepest rejection happened at test #29 (1-based); survivors=3
real	1m52.883s
26 585.6237 113005576 -1004.5497 133055770 9.3533 1.9677 1.69383
27 682.0983 257133029 -1108.7291 260467205 8.7274 1.7361 1.69390
28 848.2182 496731610 -1228.1568 311875200 9.2418 1.8110 1.69390
29 997.1412 968670820 -1630.0500 933851529 9.3246 1.6677 1.69393
30 1215.1814 2008153888 -1848.4068 2041411684 8.6959 1.4571 1.69393
31 1499.1410 3900164266 -2351.8224 4082823361 9.3039 1.4715 1.69396
Thinking 3s
cd /tmp/w; python3 - <<'E'
import numpy as np
rows=[l.split() for l in open('gauss_2e32.out').read().splitlines()[2:]]
j=np.array([int(r[0]) for r in rows]); mx=np.array([float(r[1]) for r in rows]); mn=np.array([-float(r[3]) for r in rows])
sup=np.maximum(mx,mn)
for lo in (8,12,16,20):
    m=(j>=lo)
    s,c=np.polyfit(j[m]+0.5,np.log2(sup[m]),1)
    print(f"fit over 2^{lo}..2^32: sup|E| ~ x^{s:.4f}  (radius exponent {2*s:.4f})")
print(open('gauss_2e32.out').read().splitlines()[0])
for r in rows[19:]: print(r)
E
mkdir -p /tmp/out && cp gauss.go brocard2.go voronoi.py gauss_2e32.out brocard_final.txt /tmp/out/ && mv /tmp/out/brocard2.go /tmp/out/brocard.go && mv /tmp/out/gauss_2e32.out /tmp/out/gauss_results.txt && mv /tmp/out/brocard_final.txt /tmp/out/brocard_results.txt && cp /tmp/out/* $OUTPUT_DIR/ && ls /tmp/out
fit over 2^8..2^32: sup|E| ~ x^0.2922  (radius exponent 0.5844)
fit over 2^12..2^32: sup|E| ~ x^0.2883  (radius exponent 0.5765)
fit over 2^16..2^32: sup|E| ~ x^0.2842  (radius exponent 0.5685)
fit over 2^20..2^32: sup|E| ~ x^0.2790  (radius exponent 0.5581)
X=4294967295  N(X)=13493036165
['19', '167.2415', '905130', '-212.6956', '776161', '7.1659', '2.3144', '1.69345']
['20', '188.3822', '1764425', '-280.7161', '1860490', '7.6008', '2.2824', '1.69319']
['21', '254.9580', '3823306', '-336.8763', '4112656', '7.4807', '2.1026', '1.69356']
['22', '318.3407', '7646609', '-423.0148', '7441954', '8.0990', '2.1667', '1.69299']
['23', '367.9870', '15675545', '-474.0090', '15657472', '7.5354', '1.8947', '1.69354']
['24', '432.3652', '30727658', '-561.9740', '29953729', '7.5963', '1.8095', '1.69379']
['25', '480.8865', '34307381', '-692.3087', '62204769', '7.7955', '1.7473', '1.69392']
['26', '585.6237', '113005576', '-1004.5497', '133055770', '9.3533', '1.9677', '1.69383']
['27', '682.0983', '257133029', '-1108.7291', '260467205', '8.7274', '1.7361', '1.69390']
['28', '848.2182', '496731610', '-1228.1568', '311875200', '9.2418', '1.8110', '1.69390']
['29', '997.1412', '968670820', '-1630.0500', '933851529', '9.3246', '1.6677', '1.69393']
['30', '1215.1814', '2008153888', '-1848.4068', '2041411684', '8.6959', '1.4571', '1.69393']
['31', '1499.1410', '3900164266', '-2351.8224', '4082823361', '9.3039', '1.4715', '1.69396']
brocard.go
brocard_results.txt
gauss.go
gauss_results.txt
voronoi.py
Thinking 32s

Neither request can be met as stated: I did not improve the best known Gauss circle exponent, and as far as I know Erdős #398 has no proof to look at. Both are open research problems; below is what I could actually derive and compute.

Gauss circle problem

Write N(R) for the number of integer points with |k| ≤ R, and E(R) = N(R) − πR². Gauss's unit-square argument gives E = O(R). The standard derivation of the better bound E = O(R^(2/3)) (Sierpiński's exponent) goes:

Smooth. Take a smooth bump ρ ≥ 0 supported in the unit disc with ∫ρ = 1, and set ρ_ε(x) = ε⁻²ρ(x/ε). Then χ_(R−ε) ∗ ρ_ε ≤ χ_R ≤ χ_(R+ε) ∗ ρ_ε pointwise.
Poisson summation. Σ_k (χ_R ∗ ρ_ε)(k) = πR² + R·Σ_(k≠0) J₁(2πR|k|)/|k| · ρ̂(εk).
Bound each term. Since |J₁(t)| ≪ t^(−1/2) and ρ̂ decays rapidly, each term is ≪ R^(1/2)|k|^(−3/2)·min(1, (ε|k|)⁻²). Summing over k gives O(R^(1/2) ε^(−1/2)).
Sandwich and balance. E(R) ≪ Rε + R^(1/2) ε^(−1/2). Choosing ε = R^(−1/3) gives E(R) = O(R^(2/3)).

Step 3 is where it stops: it discards the oscillation of J₁. Keeping it gives, with x = R²,

E(x) ≈ (x^(1/4)/π) · Σ r₂(n) n^(−3/4) cos(2π√(nx) − 3π/4).

Every exponent below 2/3 comes from proving cancellation in this sum. From memory (not checkable here), the record radius exponents are 131/208 ≈ 0.6298 (Huxley) and 517/824 ≈ 0.6274 (Bourgain–Watt); Hardy showed 1/2 itself is impossible. I can't beat these.

Numerics. I computed E(x) exactly for every x up to 2³² ≈ 4.3·10⁹; the code agrees with a brute-force count of N(10⁶) = 3,141,549.

Range of x	max E	min E	extreme of abs(E) ÷ x^(1/4)	extreme of abs(E) ÷ x^(1/3)
2²⁰–2²¹	188.4	−280.7	7.60	2.28
2²⁴–2²⁵	432.4	−562.0	7.60	1.81
2²⁸–2²⁹	848.2	−1228.2	9.24	1.81
2³¹–2³²	1499.1	−2351.8	9.30	1.47
Fitted exponent. The extreme values grow like x^0.279 over 2²⁰–2³², i.e. radius exponent about 0.56, and the fit drifts down as the range widens. This is consistent with the conjectured 1/2 but proves nothing.
Mean square. ∫₀^X E² dx / X^(3/2) settles at 1.6940, so E is typically of size R^(1/2), consistent with the known mean-square law.
Series check. At x = 1,234,567.5 the exact error is 52.81 and the series above gives 52.97 with 2·10⁶ terms.
Erdős #398

I'm going from memory that #398 is Brocard's problem: are n = 4, 5, 7 the only solutions of n! + 1 = m²? I have no internet access here, so I could not confirm the numbering or whether its status has changed recently. If you have a specific claimed proof in mind, send it and I'll check it line by line.

Conditional proof (Overholt's argument via abc). Apply abc to 1 + n! = m². The radical is at most m·∏_(p≤n) p < m·4ⁿ. With ε = 1/2 this gives m² ≤ K·m^(3/2)·8ⁿ, so n! < m² ≤ K⁴·4096ⁿ, which fails for large n. So there are finitely many solutions, but with no computable bound.

Where an unconditional proof stalls. Since m is odd, write m = 2u + 1, so n!/4 = u(u+1). Every odd prime power in n! must then fall entirely into u or u+1 (for n = 7: 1260 = 35·36). I know of no unconditional tool that rules out such a split, and I did not find one.

Computation. I checked every n ≤ 10⁹ by testing whether n! + 1 is a quadratic residue modulo 40 primes just above 10⁹. Only n = 4, 5, 7 survive. A non-residue is a rigorous certificate that n! + 1 is not a square, so this is a proof for that range, assuming the code is correct. The rejection counts halve at each test as expected, and the hardest non-solution fell at test 29 of 40. This reproduces a known result (Berndt–Galway, 2000); I recall later searches reaching far higher.

Files
gauss.go
gauss_results.txt
voronoi.py
brocard.go
brocard_results.txt
