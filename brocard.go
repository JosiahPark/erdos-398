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
