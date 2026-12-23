# Can early comparisons of powers and ratios replace the long return?

On the [360-step Proth grid](grid_return_supply.md), **30 known composites**
that passed the screen through 4,096 give every answer a prime would give
for the signed comparisons below. The result covers over \(3.53\cdot10^{18}\)
pairs of expressions up to step 332,192,806. A small experiment also
checked the comparisons directly. After a screen through 257 it retained
all 71 primes and all 282 remaining composites. The
[deeper screen](#extending-the-product-grid) removes the full-size examples.

[Comparison replay](grid_return_mixed.py) · [Native sieve](grid_return_rows.cpp) · [Sieve replay](grid_return_rows.py) · [Survivor mask](grid_return_rows.bits)

## Which observations were available?

Take \(n=1+2^m d,\ m=332192810,\ k=360,\ H=2^k-1\), with
\(d\mid H,\ d=1\bmod 3\) as in the construction. Put \(T=m-4\).
Use the following residues and their first and third powers and inverses
of both powers.
\[
 x_i=3^{2^i}\quad(0\le i\le T),\qquad
 y_i=x_{i+k}/x_i=x_i^H\quad(0\le i\le T-k).
\]
Each observation compares two such expressions for equality or equality
up to a minus sign. Comparisons with either sign of 1 are allowed.
There are \(4(2(m-3)-k)=2,657,541,016\) expressions. At a prime they are
all distinct up to sign and none is \(1\) or \(-1\).

Indeed, since 3 is a nonsquare at a prime in this grid,
\(2^m\mid\operatorname{ord}_n(3)\).
Each expression has exponent \(e=c2^i\), for
\(c\in\{\pm1,\pm3,\pm H,\pm3H\}\). A signed equality between
distinct expressions would require \(2^{m-1}\mid e-e'\).
For unequal indices \(v_2(e-e')=\min(i,i')\). At equal indices
the two signed coefficients within either family differ by a number
of valuation at most two. Across the two families this valuation is
at most k, but then \(i\le T-k\). All cases give
\(v_2(e-e')\le m-2\), a contradiction. The same reasoning with
\(e'=0\) covers the two constants.

## Full-size counterexamples

For a sufficient condition let a prime \(q=2r+1\) divide n with
r prime and \(3^r=1\bmod q\). Let \(u=(r-1)/4\) be even with
\[
 \operatorname{ord}_r(2)=u,\qquad u/2>m+k,\qquad
 1,3^u,H^u,(3H)^u\ \text{pairwise distinct modulo }r .
\]
Modulo q, the order of 3 is r. Negative equalities are impossible
in a subgroup of odd order. Equality of two powers requires their
exponents to agree modulo r. Raising the exponents to u separates
the four absolute coefficient choices. Within one choice,
\(2^{|i-j|}=\pm1\bmod r\) requires a positive gap of at least
\(u/2\) or a zero gap with matching signs. No exponent vanishes.
Consequently all the comparisons give the same answers as at a
prime, even when the next comparison depends on previous answers.

One example with 100,000,052 digits is
\[
 \begin{aligned}
 d&=4253983608956819862850195088354336456960087683660675,\\
 q&=5395281587,\quad r=2697640793,\quad u=674410198 .
 \end{aligned}
\]
Here \(u=2\cdot7\cdot11^2\cdot398117\), and the four residues are
\(1,2389151174,2697640792,308489619\). The replay checks the order
by testing u and u divided by each distinct prime divisor.

I sieved the first 15 million values \(r=17\bmod24\) starting at
2,660,000,000 for simultaneous primality of r and \(2r+1\).
Of 242,793 prime pairs, 13,081 passed the order and coefficient
conditions. Matching row residues with the inverse column residues
found 103 distinct composites. Direct evaluation and primorial
gcds confirmed that 29 passed through 4,096 and 25 passed through
65,536. Trial division independently checked the auxiliary prime pairs
and the order conditions for all 103 matches.

The [original composite](grid_return_supply.md#a-full-size-false-lead)
with \(d=1934255625131953123\) makes 30 at the first cutoff.
The respective orders of 3 at its divisors 5,903, 6,871 and
1,331,864,399 are 2,951, 6,870 and 665,932,199. A signed equality
forces congruent exponents modulo the odd part of each order.
Modulo 13 the presence of H is detected by a zero residue.
Modulo 229 the presence of a factor 3 distinguishes the other two
choices since \(229\nmid H,\ 2^{76}=1,\ 3^{76}\ne1\bmod229\)
and 76 is even. Finally 2 has odd order 332,966,099 modulo
665,932,199. This exceeds every index gap and excludes a change
of sign in the exponent.

## Small direct experiment

With \(k=24,\ 29\le m\le88,\ d\mid2^{24}-1,\ 2^m d=1\bmod3\)
there are 960 distinct n. For each, I generated the residues and all
inverses and cubes, folding z and \(-z\) to their smaller representative.
FLINT and the full signed return agreed on 71 primes and 889 composites.
Of those composites, 884 also had the prime comparison pattern.
An independent run started all eight signed exponent sequences
separately and squared forward. Both runs identified only
\(d=1,\ m\in\{30,38,42,54,78\}\) as exceptions. Each is divisible by 5.

## Cost of using these comparisons alone

This calculation concerns a random ordering of the original
15,251,426 survivors through 4,096. Suppose a test commits to a
candidate until it sees an equality inconsistent with a prime or
reaches step T. Charge only T sequential squares for each of the
30 composites above. Grant instant recognition of every other
candidate, including every prime. At a hypothetical 5.20 ms per
square, one year pays for 18 such composites. The 19th ends the
search. The other candidates have 31 equally likely gaps in the
order of the 30 composites. On average
\(19(15251426-30)/31=9347629.81\) other candidates precede the 19th.

Under the [independent rough-number model](grid_return_supply.md#performance-check)
with per-candidate chance p, \(1-(1-p)^x\) is concave. Substituting
this average gives an upper bound of 45.27% in that model. The
analogous figure at 6.6899224 ms is 37.87%. These estimates assume
a serial search and extrapolated timings. A test using the known
divisors, inspecting other residue information or changing the
selection order falls outside the calculation. The current mask
already excludes all 30 examples.

## Extending the product grid

The screen through 65,536 removed **3,792,075 additional candidates**.
After removing the 25 further known composites above, **11,459,326**
positions still need primality tests. This list is specific to the
Proth construction. [Saved positions](grid_return_rows.bits)

For each odd prime p, the row and column products must satisfy
\(a=(-2^{-m})b^{-1}\bmod p\) to be excluded. A zero product is safe
at p. Split 6,144 rows into \(96\times64\) products and 8,192 columns
into \(64\times128\) products. Only the two small column axes need
inverses. Group the columns in lists by the resulting residue. Each
row visits exactly its list, clearing packed bits only at actual
matches. The earlier Python version used one full-width mask operation
per eligible row and prime.

| Pass | Earlier Python CPU seconds | New CPU seconds |
|---|---:|---:|
| Through 4,096, first run | 6.285 | 0.218 |
| Through 4,096, second run | 5.915 | 0.205 |
| From 4,097 through 65,536 | — | 0.533 and 0.561 |

The two runs give about **28.8×** for this stage on this machine.
They include forming the small tables and invoking the compiled loop.
They exclude compilation, building the prime list and checking the
result. No full-size primality test is included.

At 4,096 the two implementations agreed on all 50,331,648 bits.
I ranked the rows by survivor count there, breaking ties by increasing
multiplier. The same rows continued through 65,536.

| Rows | Survived through 4,096 | Survived through 65,536 | Retained |
|---|---:|---:|---:|
| Densest 614 | 2,014,632 | 1,513,810 | 75.1408% |
| Other 5,530 | 13,236,794 | 9,945,541 | 75.1356% |

The difference is 0.0052 percentage points. The product of \(1-1/p\)
over the new primes gives 75.1421%. These measurements describe
survival of further trial division. They give no evidence for
ranking the survivors by primality.

At 65,536 the full mask agreed with a transposed pass that instead
inverted the row products. Direct primorial gcds checked 1,024
sampled entries. The resulting 11,459,351 positions include 25 of
the known examples. Removing those gives the saved mask. The row
and column orders are those of make_grid in [the original replay](grid_return_supply.py),
each increasing separately. Each row is 1,024 bytes. A surviving
column j sets bit \(j\bmod8\) in byte \(\lfloor j/8\rfloor\) of its
row with bit zero least significant. A separate reader counted all
set bits, located the 30 excluded examples on these sorted axes and
checked 2,500 additional positions. The 6,291,456-byte file has SHA-256
0f9521209c497842bdce1503bc2274722155c32dce13b0026ac8f8a24b184d6b.

The rough-integer model at this cutoff gives one chance in 11,654,133
per survivor and 8,078,029 tests at 50% under independence. That would
allow **3.904 seconds per test** for a year including overhead.
Even the [dense write estimate](grid_return_supply.md#performance-check)
for just those tests exceeds 11,039 T4-years. These projections depend
on the probability and computation models. The underlying 332-million-step
powering problem remains open.

Two alternative approaches considered here are [sparse square-root
ladders](grid_return_sparse.md) and [a single binomial coefficient
for the entire prime count](grid_return_binom.md). The first hits a
restriction at order eight. The second gives an exact formula with
an unresolved coefficient evaluation.

## Offline replay

Run in this directory with a C++17 compiler and the cached Python environment.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_mixed.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_rows.py
~~~
