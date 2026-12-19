# Erdős #398 · Archived search transcript

These excerpts preserve the Brocard calculations from the [original Grok and Claude Fable 5.2 transcript](https://github.com/JosiahPark/erdos-398/blob/e096a1a6c4b6b8ece69fa16fe1377195bb71f87d/archive/original-transcript.md). The [research note](../Research_Note.pdf) gives the edited account. The results below are the original run logs.

## Final output through $10^9$

```text
FINISHED. survivors: [4 5 7]
N=1000000000 K=40 primes 1000000007..1000000801  time 24.2s
rejected-at-test histogram (first 12): [500024419 249984242 124999988 62493211 31250792 15627934 7810113 3906483 1951646 976452 487754 243680]
deepest rejection happened at test #29 (1-based); survivors=3
```

## Uninterrupted run through $10^7$

The original Go source is [brocard.go](../brocard.go).

```text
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
```

## Checkpoint changes

The following excerpt shows how the original run added checkpoint support to a separate copy of the Go program.

```python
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
```

## Checkpointed run through $10^7$ and progress through $10^9$

```text
checkpoint: done through n=3145728, survivors so far [4 5 7]
checkpoint: done through n=6291456, survivors so far [4 5 7]
FINISHED. survivors: [4 5 7]
N=10000000 K=40 primes 1000000007..1000000801  time 1.7s
rejected-at-test histogram (first 12): [5001688 2499871 1250314 623646 312375 155889 78199 39216 19458 9675 4910 2386]
deepest rejection happened at test #28 (1-based); survivors=3
checkpoint: done through n=236978176, survivors so far [4 5 7]
checkpoint: done through n=586153984, survivors so far [4 5 7]
checkpoint: done through n=945815552, survivors so far [4 5 7]
```

## Original mathematical notes

### Conditional proof (Overholt’s argument via abc)

Apply abc to $1+n!=m^2$. The radical is at most $m\cdot\prod_{p\le n}p<m\cdot 4^n$. With $\varepsilon=1/2$ this gives $m^2\le K\cdot m^{3/2}\cdot 8^n$, so $n!<m^2\le K^4\cdot 4096^n$, which fails for large $n$. So there are finitely many solutions, but with no computable bound.

### Where an unconditional proof stalls

Since $m$ is odd, write $m=2u+1$, so $n!/4=u(u+1)$. Every odd prime power in $n!$ must then fall entirely into $u$ or $u+1$ (for $n=7$: $1260=35\cdot 36$). I know of no unconditional tool that rules out such a split, and I did not find one.

### Computation

I checked every $n\le 10^9$ by testing whether $n!+1$ is a quadratic residue modulo 40 primes just above $10^9$. Only $n=4,5,7$ survive. A non-residue is a rigorous certificate that $n!+1$ is not a square, so this is a proof for that range, assuming the code is correct. The rejection counts halve at each test as expected, and the hardest non-solution fell at test 29 of 40. This reproduces a known result (Berndt–Galway, 2000); I recall later searches reaching far higher.
