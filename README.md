# Erdős #398 · Brocard’s problem

| Research note | PDF | LaTeX | Computation |
|---|---|---|---|
| I · Brocard’s problem | [Note I](Research_Note.pdf) | [Source](Research_Note.tex) | [Go search](brocard.go) · [Transcript](archive/original-transcript.md) |
| II · An independent search and an explicit *abc* criterion | [Note II](Research_Note_II.pdf) | [Source](Research_Note_II.tex) | [C++ verification](verification/README.md) · [Run log](verification/audit.log) |

**Note I** by Josiah Park with Claude Fable 5.2 · 19 December 2026
**Note II** by Josiah Park with Astra 6.3 · 19 December 2026

[Brocard’s problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/398.lean) asks whether the equation

```math
n!+1=m^2,\qquad n,m\in\mathbb Z_{>0},
```

has any solutions beyond $(4,5)$, $(5,11)$ and $(7,71)$. The original Go search and an independent C++ implementation both found exactly these three solutions for $1\le n\le 10^9$. The argument for larger indices depends on an explicit bound on the $abc$ constant.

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

## What would exclude larger solutions?

Suppose a uniform $K>0$ satisfies the following inequality for all coprime positive integers $a,b$ with $a+b=c$.

```math
c\le K\,\mathrm{rad}(abc)^{3/2}.
```

Any solution with $n>10^9$ would force $K>2^{4n}$. Therefore **a bound of $K\le 2^{4\cdot10^9}$ would suffice** to extend the computation to a complete classification. [Note II](Research_Note_II.pdf) proves this implication and leaves the bound on $K$ as a hypothesis.

## Modular search

[brocard.go](brocard.go) updates $f_n\equiv n f_{n-1}\pmod{p}$ from $f_0=1$ for each of 40 primes above $10^9$. By Euler’s criterion, a single prime rules out $n$ if

```math
(f_n+1)^{(p-1)/2}\equiv -1\pmod{p}.
```

A zero residue passes that test. Any survivor still needs a direct square check. The first prime eliminated 500,024,419 candidates.

### Independent verification

The [C++ search](verification/audit.cpp) excluded 999,999,997 indices. The 29th prime eliminated the last extra candidate. All twelve rejection counts in the [original transcript](archive/original-transcript.md) match the [independent run log](verification/audit.log). Direct evaluation verifies the three survivors.

```math
4!+1=5^2,\qquad 5!+1=11^2,\qquad 7!+1=71^2.
```

**Related work.** [Florent Tariolle’s preprint](https://arxiv.org/abs/2612.26449) reports a Lean proof of the classification. This repository documents a separate calculation and does not verify that proof.

## Reproducing the searches

### Original Go search

Run a smaller check with Go installed.

```sh
go run brocard.go 1000000
```

For the full search through $10^9$, use `go run brocard.go 1000000000`. The checked-in program runs continuously. The [search transcript](archive/original-transcript.md) preserves the checkpoint changes and reported output.

### Independent C++ search

- [audit.cpp](verification/audit.cpp) performs the full scan using ordinary modular multiplication and eight disjoint blocks.
- [primes.inc](verification/primes.inc) lists the 40 available test primes in order. The scan stops once three candidates remain.
- [check.py](verification/check.py) checks the prime list, the log totals, the twelve comparison counts and the exact identities. Run `python3 verification/check.py` from this directory. To repeat the full search, follow the [macOS build instructions](verification/README.md).

## Building the PDFs

Run each command twice to resolve cross-references.

```sh
pdflatex Research_Note.tex
pdflatex Research_Note_II.tex
```
