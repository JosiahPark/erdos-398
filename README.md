# Erdős #398 · Brocard’s problem

**[Read the research note (PDF)](Research_Note.pdf)** · [LaTeX source](Research_Note.tex) · [Original transcript](archive/original-transcript.md)

[Brocard’s problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/398.lean) asks whether the equation

```math
n!+1=m^2,\qquad n,m\in\mathbb Z_{>0},
```

has any solutions beyond $(4,5)$, $(5,11)$ and $(7,71)$. The archived search through $n=10^9$ reports exactly these three. A finite search leaves larger values of $n$ untested.

The second part of the note studies the [Gauss circle problem](#gauss-circle-problem) independently.

## Brocard’s problem

### Consecutive factors

For $n\ge 4$, the square is odd. Writing $m=2u+1$ gives

```math
u(u+1)=\frac{n!}{4},\qquad \gcd(u,u+1)=1.
```

Each prime power in the factorization of $n!/4$ must go entirely into one of the two factors. For example, $7!/4=1260=35\cdot36$ gives $m=71$.

### Conditional finiteness

Let $\operatorname{rad}(a)$ denote the product of the distinct primes dividing $a$. Assume the $abc$ inequality with exponent $3/2$ and constant $K$. The terms in $1+n!=m^2$ are pairwise coprime. Since $\prod_{p\le n}p\le 4^n$,

```math
m^2\le K\operatorname{rad}(n!\,m^2)^{3/2}
   \le K\bigl(m\,4^n\bigr)^{3/2}.
```

Dividing by $m^{3/2}$ and taking fourth powers gives $n!+1\le K^4\,4096^n$. Factorial growth allows only finitely many solutions under this assumption. The argument gives no explicit cutoff without a value for $K$.

### Modular search

[brocard.go](brocard.go) updates $f_n\equiv n f_{n-1}\pmod p$ from $f_0=1$ for each of 40 primes above $10^9$. By Euler’s criterion, a single prime rules out $n$ if

```math
(f_n+1)^{(p-1)/2}\equiv -1\pmod p.
```

A zero residue passes that test. Any survivor still needs a direct square check. The archive reports that the first prime eliminated 500,024,419 candidates and that the last rejection occurred at test 29 in the sequence of primes. The PDF gives the full search parameters.

**Related work.** [Florent Tariolle’s preprint](https://arxiv.org/abs/2612.26449) reports a Lean proof of the classification. This repository documents a separate calculation and does not verify that proof.

## Gauss circle problem

Let $R$ be the radius of a closed disk centered at the origin and $x=R^2$ its squared radius. Write

```math
N(R)=\#\{k\in\mathbb Z^2:\lVert k\rVert\le R\},
\qquad E(x)=N(\sqrt{x})-\pi x.
```

### Smoothing and Poisson summation

Let $\chi_R$ be the disk indicator and let $\rho$ be a smooth, nonnegative function supported in the unit disk with integral one. For $\rho_\delta(y)=\delta^{-2}\rho(y/\delta)$ and $0<\delta<R$,

```math
\chi_{R-\delta}\ast\rho_\delta\le\chi_R
\le\chi_{R+\delta}\ast\rho_\delta.
```

With Fourier kernel $e^{-2\pi i k\cdot y}$, Poisson summation gives

```math
\sum_{k\in\mathbb Z^2}(\chi_R\ast\rho_\delta)(k)
=\pi R^2+R\sum_{k\ne0}
\frac{J_1(2\pi R\lVert k\rVert)}{\lVert k\rVert}
\widehat{\rho}(\delta k).
```

The area change costs $O(R\delta)$ and the nonzero frequencies contribute $O(R^{1/2}\delta^{-1/2})$ in absolute value. Balancing them with $\delta=R^{-1/3}$ gives the classical bound

```math
N(R)-\pi R^2=O(R^{2/3}),\qquad E(x)=O(x^{1/3}).
```

### Oscillations and numerical results

Let $r_2(n)$ count ordered pairs of integers whose squares sum to $n$. Grouping frequencies by squared length and using the leading Bessel asymptotic gives the finite approximation

```math
C_T(x)=\frac{x^{1/4}}{\pi}\sum_{n=1}^{T}
\frac{r_2(n)}{n^{3/4}}
\cos\left(2\pi\sqrt{nx}-\frac{3\pi}{4}\right).
```

At $x=1{,}234{,}567.5$, the direct count gives $E(x)\approx52.812$. With two million terms, [voronoi.py](voronoi.py) reports 52.973 for the Bessel sum and 52.971 for the cosine sum. The PDF discusses truncation and boundary values.

[gauss.go](gauss.go) groups squared radii into intervals $[2^j,2^{j+1})$. For each row, $S_\alpha$ is the larger absolute error after dividing by $x^\alpha$ at the two **raw** extrema. The normalized error may peak elsewhere.

| $j$ | $\max E$ | $\inf E$ | $S_{1/4}$ | $S_{1/3}$ |
|---:|---:|---:|---:|---:|
| 20 | 188.3822 | −280.7161 | 7.6008 | 2.2824 |
| 24 | 432.3652 | −561.9740 | 7.5963 | 1.8095 |
| 28 | 848.2182 | −1228.1568 | 9.2418 | 1.8110 |
| 31 | 1499.1410 | −2351.8224 | 9.3039 | 1.4715 |

At $X=2^{32}-1$, the count is $N(\sqrt X)=13{,}493{,}036{,}165$. The [PDF](Research_Note.pdf) includes the fitted exponents and mean square. These finite observations give no asymptotic bound.

## Reproducing the calculations

Run the Go files separately because each defines its own `main` function. These example commands use smaller limits than the archived runs. The Python script requires NumPy and SciPy.

```sh
go run brocard.go 1000000
go run gauss.go 1000000
python3 voronoi.py
```

To use the archived limits, pass `1000000000` to `brocard.go` and `4294967295` to `gauss.go`. The [Grok and Claude Fable 5.2 transcript](archive/original-transcript.md) contains the checkpoint changes and original outputs. The checked-in Brocard program runs without checkpoints. The full experiments have not been rerun for this edition.

Build the [PDF](Research_Note.pdf) from [Research_Note.tex](Research_Note.tex) with two passes of `pdflatex Research_Note.tex`.
