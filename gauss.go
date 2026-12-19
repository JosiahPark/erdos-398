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
