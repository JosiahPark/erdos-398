# Erdős #398 · Brocard’s problem

**[Read the research note (PDF)](Research_Note.pdf)** · [LaTeX source](Research_Note.tex) · [Search transcript](archive/original-transcript.md)

[Brocard’s problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/398.lean) asks whether the equation

```math
n!+1=m^2,\qquad n,m\in\mathbb Z_{>0},
```

has any solutions beyond $(4,5)$, $(5,11)$ and $(7,71)$. The archived search through $n=10^9$ reports exactly these three. A finite search leaves larger values of $n$ untested.

## Consecutive factors

For $n\ge 4$, the square is odd. Writing $m=2u+1$ gives

```math
u(u+1)=\frac{n!}{4},\qquad \gcd(u,u+1)=1.
```

Each prime power in the factorization of $n!/4$ must go entirely into one of the two factors. For example, $7!/4=1260=35\cdot36$ gives $m=71$.

## Conditional finiteness

The radical of a positive integer is the product of its distinct prime divisors.

```math
\mathrm{rad}(a)=\prod_{p\mid a}p.
```

In particular, $\mathrm{rad}(n!)\le 4^n$ and $\mathrm{rad}(m^2)\le m$. Assume the $abc$ inequality with exponent $3/2$ and constant $K$. Since the terms of $1+n!=m^2$ are pairwise coprime, we get

```math
m^2\le K\,\mathrm{rad}(n!\,m^2)^{3/2}
   \le K\bigl(m\,4^n\bigr)^{3/2}.
```

Dividing by $m^{3/2}$ and taking fourth powers gives $n!+1\le K^4\,4096^n$. Factorial growth allows only finitely many solutions under this assumption. The argument gives no explicit cutoff without a value for $K$.

## Modular search

[brocard.go](brocard.go) updates $f_n\equiv n f_{n-1}\pmod{p}$ from $f_0=1$ for each of 40 primes above $10^9$. By Euler’s criterion, a single prime rules out $n$ if

```math
(f_n+1)^{(p-1)/2}\equiv -1\pmod{p}.
```

A zero residue passes that test. Any survivor still needs a direct square check. The archive reports that the first prime eliminated 500,024,419 candidates and that no candidate needed more than 29 tests to be rejected. The PDF gives the full search parameters.

**Related work.** [Florent Tariolle’s preprint](https://arxiv.org/abs/2612.26449) reports a Lean proof of the classification. This repository documents a separate calculation and does not verify that proof.

## Reproducing the search

Run a smaller check with Go installed.

```sh
go run brocard.go 1000000
```

For the full search through $10^9$, use `go run brocard.go 1000000000`. The checked-in program runs continuously. The [search transcript](archive/original-transcript.md) preserves the checkpoint changes and reported output. The full search has not been rerun for this edition.

To rebuild the [PDF](Research_Note.pdf), run `pdflatex Research_Note.tex` twice.
