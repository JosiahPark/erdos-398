"""Validate the archived rerun and the precise parameters of the independent scan."""
from math import factorial, isqrt
from pathlib import Path
import re

root = Path(__file__).resolve().parent
primes = [p for p in range(1_000_000_007, 1_000_000_802, 2)
          if all(p % d for d in range(2, isqrt(p) + 1))]
assert len(primes) == 40
assert (root / 'primes.inc').read_text().splitlines() == [
    f"if(remaining>3)run<{p}>({i});" for i, p in enumerate(primes, 1)]
expected = [500024419, 249984242, 124999988, 62493211, 31250792, 15627934,
            7810113, 3906483, 1951646, 976452, 487754, 243680]
rows = (root / 'audit.log').read_text().splitlines()
assert len(rows) == 32
left = 10**9
for index, row in enumerate(rows[:-3], 1):
    j, p, eliminated, remaining = map(int, row.split())
    assert (j, p) == (index, primes[index-1])
    if j <= len(expected):
        assert eliminated == expected[j-1]
    assert 0 <= eliminated <= left and left - eliminated == remaining
    left = remaining
assert left == 3 and eliminated > 0 and j == 29
assert rows[-3:] == ['survivor 4', 'survivor 5', 'survivor 7']
for n, m in [(4, 5), (5, 11), (7, 71)]:
    assert factorial(n) + 1 == m*m
    assert all(pow(m*m, (p-1)//2, p) == 1 for p in primes)
print("All prime, accounting, histogram and survivor checks passed.")
