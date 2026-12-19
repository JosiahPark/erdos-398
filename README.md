# Brocard’s Problem and the Gauss Circle Problem

## Research note — theoretical and computational investigations

This note consolidates the Grok and Claude Fable 5.2 material in the original repository transcript. The two problems are independent; no implication between them is claimed. Neither is solved here. The identification of Brocard’s problem with Erdős problem 398 in the original transcript was tentative and is not verified.

## 1. Brocard’s problem

Find positive integers \(n,m\) satisfying \(n!+1=m^2\). The known solutions are \((4,5),(5,11),(7,71)\).

### 1.1 Conditional finiteness

Assume the abc conjecture with exponent \(1+\varepsilon=3/2\). Since \(1,n!,m^2\) are pairwise coprime, and the product of primes up to \(n\) is bounded by \(4^n\),

\[
m^2\le K\operatorname{rad}(n!m^2)^{3/2}
\le K(m4^n)^{3/2}.
\]

Consequently \(m^2\le K^4 4096^n\), contradicting factorial growth for sufficiently large \(n\). This is the conditional finiteness argument attributed to Overholt, not a proof that the three known solutions exhaust all possibilities.

### 1.2 Factorization obstruction

For \(n\ge4\), write \(m=2u+1\). Then

\[
u(u+1)=n!/4,\qquad \gcd(u,u+1)=1.
\]

Each prime power in \(n!/4\) must belong entirely to one factor. For \(n=7\), the split is \(1260=35\cdot36\). Excluding all such consecutive coprime factorizations for larger \(n\) remains unresolved.

### 1.3 Modular search

For each of 40 primes \(p>10^9\), maintain \(f_n=n!\bmod p\) by the recurrence \(f_n=n f_{n-1}\bmod p\), starting with \(f_0=1\). Reject \(n\) if \(f_n+1\ne0\bmod p\) and Euler’s criterion gives \((f_n+1)^{(p-1)/2}\not\equiv1\bmod p\). A genuine integer square cannot be rejected. Passing every test is not sufficient to establish squareness.

The original Claude transcript reports a completed checkpointed run through \(10^9\), using primes 1000000007 through 1000000801. Only 4, 5 and 7 survived, and all three are directly verified. The deepest rejection was test 29. The first three rejection counts were 500024419, 249984242 and 124999988. These are reported results, not independently rerun in this editorial revision.

## 2. Gauss circle problem

Define \(N(R)=\#\{k\in\mathbb Z^2:|k|\le R\}\) and \(E_R(R)=N(R)-\pi R^2\). The elementary unit-square argument gives \(E_R(R)=O(R)\). We distinguish radius \(R\) from squared radius \(x=R^2\), writing \(E(x)=E_R(\sqrt{x})\).

### 2.1 Smoothing and Poisson summation

Let \(\rho\) be a nonnegative smooth function supported in the unit disk with integral one, and put \(\rho_\delta(y)=\delta^{-2}\rho(y/\delta)\). The disk indicators satisfy

\[
\chi_{R-\delta}*\rho_\delta\le\chi_R\le\chi_{R+\delta}*\rho_\delta.
\]

With Fourier convention \(e^{-2\pi i k\cdot y}\), Poisson summation gives

\[
\sum_k(\chi_R*\rho_\delta)(k)=\pi R^2+
R\sum_{k\ne0}\frac{J_1(2\pi R|k|)}{|k|}\widehat\rho(\delta k).
\]

The Bessel bound and rapid Fourier decay bound the nonzero terms in absolute value by \(O(R^{1/2}\delta^{-1/2})\), using annular lattice counting. The sandwich therefore yields

\[
E_R(R)=O(R\delta+R^{1/2}\delta^{-1/2}).
\]

Choosing \(\delta=R^{-1/3}\) proves the classical \(O(R^{2/3})\) estimate.

### 2.2 Oscillatory expansion

Writing \(r_2(n)=\#\{k\in\mathbb Z^2:|k|^2=n\}\), the leading Bessel asymptotic produces the formal oscillatory expression

\[
\frac{x^{1/4}}{\pi}\sum_{n\ge1}r_2(n)n^{-3/4}
\cos(2\pi\sqrt{nx}-3\pi/4).
\]

This requires appropriate truncation or summation interpretation, including boundary conventions at lattice radii. It is not an absolutely convergent error formula. Improved bounds require cancellation beyond the absolute-value estimate. Historical radius exponents cited in the transcript are Huxley’s \(131/208\) and Bourgain–Watt’s \(517/824\); current record status is not independently checked here.

### 2.3 Numerical results

The reported segmented lattice enumeration reached \(X=2^{32}-1\), with \(N(\sqrt X)=13493036165\). At squared radius \(10^6\), direct enumeration agrees with the reported count 3141549.

| Squared-radius range | Maximum error | Infimum error | Reported normalized extreme, x^(1/4) | Reported normalized extreme, x^(1/3) |
|---|---:|---:|---:|---:|
| 2^20–2^21 | 188.3822 | -280.7161 | 7.6008 | 2.2824 |
| 2^24–2^25 | 432.3652 | -561.9740 | 7.5963 | 1.8095 |
| 2^28–2^29 | 848.2182 | -1228.1568 | 9.2418 | 1.8110 |
| 2^31–2^32 | 1499.1410 | -2351.8224 | 9.3039 | 1.4715 |

The normalized values are evaluated at the raw-error extrema, not necessarily the true maxima of the normalized error. The reported log-linear fitted squared-radius exponents are 0.2922, 0.2883, 0.2842 and 0.2790 for lower cutoffs 2^8, 2^12, 2^16 and 2^20 respectively. The final radius exponent is approximately 0.5581. These fits do not establish an asymptotic bound.

The reported normalized mean square approaches 1.69396. The integral is computed interval by interval using the linearity of \(E(x)\) between consecutive integers; the original implementation omits the initial interval [0,1), a negligible asymptotic contribution.

At \(x=1234567.5\), the exact-count error is reported as 52.812, compared with 52.973 from the two-million-term Bessel sum and 52.971 from the cosine approximation.

## 3. Reproducibility and limitations

The recovered source files are [brocard.go](brocard.go), [gauss.go](gauss.go) and [voronoi.py](voronoi.py). The recovered Brocard program is the initial uninterrupted version; the checkpoint modification and full reported outputs are preserved in the [original transcript](archive/original-transcript.md). Build the Go programs separately, since each defines its own main function. The Python experiment requires NumPy and SciPy.

No new proof of either open problem is claimed. The numerical experiments and literature attributions require independent verification before publication. The original transcript is retained for provenance.
