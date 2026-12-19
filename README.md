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
