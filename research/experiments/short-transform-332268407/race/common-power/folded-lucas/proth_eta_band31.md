# Extending the trial sieve through 31 bits

There are **61,845,875 proven composites**, **473 unresolved special
cases** and **5,262,516 eligible candidates** in the 67,108,864-label
batch. The completed interval contributed 167,090 new exclusions from
the preceding eligible list and ten from the special cases. The
[quartic identity](proth_eta_quartic.md) resolved one additional case
separately, bringing the combined increment to 167,101.

[Replay](proth_eta_band31.py) · [Prime loop](proth_eta.cpp) ·
[178,659 witnesses](proth_eta_band31.u32le)

## Accounting without overlaps

For \(n_t=1+2^{332192807}(2+3t)\), the [30-bit sieve](proth_eta_band.md)
left 5,438,811 trial survivors, including 485 set aside. Apply the
new interval to that entire population. The disjoint totals are

| First applicable outcome | Labels |
|---|---:|
| Factor below \(2^{30}\) | 61,670,053 |
| Prime divisor between \(2^{30}\) and \(2^{31}\) | 175,810 |
| Algebraic identity only, labels 1,568,424 and 47,601,666 | 2 |
| [Smooth-order factor](proth_eta_smooth.md) above the interval only | 10 |
| Unresolved square cases | 473 |
| Eligible | 5,262,516 |

The earlier 24 smooth-order exclusions include 14 labels hit in the
completed interval. In all, 8,710 of the 175,810 positions had known
factors before this computation. Among the distinct positions, 172,986
had one prime in the interval, 2,799 had two, and 25 had three. Every
one of the 8,030 previously saved [pairs](proth_eta_binary.md)
in the initial subinterval reappeared.

## Exact verification and GPU reuse

Each prime \(q\) in this interval can hit only one label. The
segmented sieve solves \(3t=-2-2^{-332192807}\bmod q\), lifting the
residue in a 64-bit word to allow values up to \(3q-1\).
The loop took 15.424 elapsed seconds on a low-priority Mac process.
An independent prime-count and sum calculation gave 50,697,537 primes
with sum 81,507,897,728,041,027. The file stores little-endian
32-bit pairs \((t,q)\) sorted by strictly increasing \(q\).

The replay verifies every prime with FLINT and powers forward modulo
\(q^2\) at the real exponent. Every recorded valuation was one.
If \(\tau(n_t)/2\) were odd, all remaining prime powers would have even
exponent, so \(n_t/q\) and \(q n_t\) would be squares. Since
\(n_t=17\bmod24\), this requires \(q=17\bmod24\). For each of the
22,465 records in that residue class the replay found a quadratic
nonresidue witness modulo a prime at most 59. Thus every recorded
position has even full [histogram parity](proth_eta_histogram.md).

The earlier [T4 signed-coefficient grid](../../signed-words/sieve.zlib)
contains an independent overlap. Translate its positive columns by
\(h=(2c+1-8192)2^s\) at shifts \(0\le s<28\), keeping
\(h=2\bmod3\) and trial survivors. All 1,853 status bits matched,
including 52 marked positions and all five stored first-row minimum
factors. The check uses the archived bytes.

* Witness SHA-256 is `96fcf9418ff6b61d89be68f4c4ee4952b04f109f0fcd45c2ef1f5594bf83cabc`.
* Selection bitmap SHA-256 is `8d8d99e6d5d53bbb9feead867c96cdb60accfdcbc2996058ed4dd8511e9413f8`.

## Cost and probability

After resolving the [44 special cases](proth_eta_products.md),
the [conditional calculation](proth_eta_histogram.md) gives 0.5062324
for a recoverable batch with at least one clean prime, subject to its
density and dependence assumptions and computation of all 256 bits.
The large-factor contribution remains open.

For individual tests the rough-number estimate is
\(e^\gamma 31/332192807\approx1.66208\cdot10^{-7}\) per position.
Using independent trials and 2,256,001 seconds per test gives
4,170,349 tests for 50% odds, about **298,336 T4 GPU-years** before
additional verification. The faster direct Mersenne benchmark remains
110,663 T4 GPU-years. The 31-bit sieve does not reduce that benchmark.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_band31.py
~~~

Add --rebuild to regenerate every record and compare the bytes.
