# Do overlapping positions or early ternary digits improve the search?

Trial division through **524,288** eliminated **536,597** additional
100-million-digit composites. It left **9,651,516 unresolved**. Two
passes agreed on every bit. The strongest row overlaps predicted only
a 0.0099 percentage point difference in survival. A comparison of
base-three digits distinguished primes reliably at the end of the
usual power calculation. Moving it one squaring earlier lost real primes
on reduced examples.

[Replay](grid_return_window.py) · [Saved mask](grid_return_window.bits) · [Ordinary prime grid](grid_scan_sanity.md#a-fourth-sample-beyond-the-32-bit-address-range)

## Overlays on the prize-size grid

Each bit represents a candidate \(n=1+2^m d\), with \(m=332192810\)
and \(d\) a product of a row and column label in the [Proth grid](grid_return_supply.md).
I took the [10,188,143 positions](grid_return_blocks.md) left at 262,144,
cleared the [30 further exclusions](grid_return_spectrum.md) and compared
all 18,871,296 unordered row pairs. In each row I chose the partner with
the most common set bits, taking the smaller row index on ties. A candidate
counts once in its own row. The next 20,390 sieving primes gave these results.

| At 262,144 plus exclusions | Entered | Survived through 524,288 | Fraction |
|---|---:|---:|---:|
| Also set in best partner | 3,303,728 | 3,129,945 | 94.7398% |
| Other positions | 6,884,385 | 6,521,571 | 94.7299% |
| Total | 10,188,113 | 9,651,516 | 94.7331% |

The leading pair, zero-based rows 6,118 and 6,143, shared 818 positions.
Both members survived in 743 of those columns. Randomly distributing
each row's observed removals within that row, independently between
rows, gives 3,129,715.74 expected survivors in the matched group with
standard deviation 333.71. The observed excess of 229.26 is 0.69 of
that reference standard deviation. Actual strikes can be dependent.
This comparison uses small-divisor survival as its outcome. Primality
is still unknown for the survivors.

The [ternary selection](grid_return_derivative.md) with
\(3^{11}\mid 2n-1\) lost 13 of 167 remaining positions, compared to
8.80 expected in a uniform subset. The [first differing digit](grid_return_collect.md)
at \(d=7\) still identifies an unresolved candidate.

The [sieve](grid_return_rows.cpp) inverted opposite axes on its two passes.
The replay checks 144 samples by direct substitution. An independent
check used all 43,390 primes up to the new cutoff, evaluating each d
in 32-bit chunks. It agreed on 128 old exclusions, 128 new exclusions
and 128 survivors. The mask has 6,144 sorted rows of 1,024 bytes each,
least significant bit first. Its SHA-256 is
70006086869aafb3f5eaf07759170856ac2d4ec3e9f321b7d0696e729c9d5c23.

For comparison, the independent rough-integer model gives
\(1/u=(m\ln2)\prod_{q\le524288}(1-1/q)\approx9,815,238\)
over primes q. This gives 6,803,405 tests for 50% modeled discovery
odds, down from 7,181,456. A 365-day budget allows **4.64 seconds per
test** including overhead. Both the prime density and independence are
unverified for this structured family. The [Mersenne estimate](grid_census.md)
uses different candidates and a measured GPU step time.

## Comparing two base-three positions

Put \(H=2^{360}-1,\ E=H2^{m-1}\). For a uniformly chosen nonzero
residue x compare the first r base-three digits of \(x/n\) with those
of \([3^E x]_n/n\), using least residues. Put \(W=3^r\). A match means
the two integer digit blocks sum to \(W-1\).

At a prime \(a=3^E\bmod n=-1\bmod n\), so every comparison matches.
At a composite, \(a+1\) is a unit. Otherwise some prime factor q would
have \(2^m\mid q-1\) by the order of 3, which is [impossible](grid_return_cycle.md).
A match forces the distance of \((a+1)x/n\) from an integer below
\(1/W\). As multiplication by \(a+1\) permutes the nonzero residues,
the false pass probability is at most
\(2\lfloor n/W\rfloor/(n-1)\le2/W\). With 41 digits the union bound
over the new mask is below \(5.3\cdot10^{-13}\). Computing a by direct
powering already gives the exact sign test, so reading fewer output
digits provides no saving in that implementation.

I checked all nonzero starts at 7 small primes and 11 composites for
1, 2 and 4 digits. At lag \(E/2\) the one-digit match rate at the
primes ranged from 32.14% to 50%, overlapping the composite range
of 33.33% to 34.38%. For these small tests \(H=4095\).
On eight larger examples with \(m=2048\) and the original H, median
CPU times over nine runs were 18.74 ms for direct Proth tests, 19.30 ms
for the 41-digit probe and 19.14 ms for one digit 20 squarings early.
Those timings apply only to the reduced examples.

## How much can random starting positions reveal?

The next bound concerns a specific observation rule. Each query uses
a fresh **hidden** uniform residue x, now including zero. Before the draw
choose either a block of up to 209,590,000 consecutive base-three digits
or a pair of single digits separated by \(E/2^h\) places for \(1\le h\le20\).
Any starting position is allowed since multiplication by 3 permutes
residues. For a block of length L, equally spaced points place either
\(\lfloor n/3^L\rfloor\) or \(\lceil n/3^L\rceil\) in each interval.
Its relative error from uniform is at most \(3^L/n<2^{-519}\).

For the separated pair let \(q\mid n\) be prime and
\(a=3^{E/2^h}\bmod q\). Let S be the sum of the partial quotients of
\(a/q\). The relative error of each of the nine pair probabilities
from \(1/9\) is at most \((18S+3)/q\). To see this, condition on x
modulo \(n/q\). The two fractional coordinates now have the form
\((j/q+\alpha,aj/q+\beta)\) modulo one for all \(0\le j<q\).
The first third-interval selects a consecutive run of length within
one of \(q/3\), allowing wraparound. Greedily splitting its length
into convergent denominators uses at most S blocks by the denominator
recurrence. In each block of length b the second coordinates differ
from a shifted b-point regular grid by less than \(1/b\) in one direction,
by the convergent error bound. An interval count thus differs from
\(b/3\) by at most two. The total count differs from \(q/9\) by at
most \(2S+1/3\). The replay also checks 50 full histograms.

For a prime \(p=n\) we have \(a^{2^h}=-1\bmod p\). For each convergent
\(r/s\) before the last let \(b=as-pr\ne0\). Then
\(p\mid b^{2^h}+s^{2^h}\), so \(s|b|\ge(p/2)^{1/2^h}>2^{316}\).
The next partial quotient is at most \(p/(s|b|)\). Denominators double
at least every two steps, so there are fewer than \(2^{30}\) quotients.
Consequently \((18S+3)/p<2^{-281}\). Among the new sieving primes,
10,170 satisfy \((18S+3)/q\le1/64\) at all 20 lags. They exclude
263,195 distinct positions. The remaining 10,220 primes eliminate
273,402 further positions.

### A bounded selection experiment

Take those 263,195 known composites and replace one uniformly chosen
slot with a hypothetical prime of this family. Only the digit answers
above are available. Even with up to 1,024 adaptive queries per slot,
the chance of selecting that slot in a list of 14 is below **0.0437%**.
This claim excludes fixed or reused starts, known seed values, direct
access to the numbers and other kinds of arithmetic.

For a fixed replaced slot compare the answer distribution P with its
original distribution Q. Relative to the uniform law U, P has density
at most \(1+2^{-281}\), and Q has density \(1+v\) with
\(|v|\le\delta=1/64\) and mean v zero. Convexity gives
\[
 E_Q[(P/Q)^8]\le(1+2^{-281})^8
  \frac{(1-\delta)^{-7}+(1+\delta)^{-7}}{2}=R .
\]
The same bound holds conditional on each history. Divide the accumulated
likelihood ratio to power eight by R for every query to the replaced
slot. Its expectation cannot increase, as other slots have identical
conditional laws. Under the all-composite law the hidden index is
independent of the transcript. Hölder's inequality on their joint law
bounds success by \((R^{1024}(14/263195)^7)^{1/8}<0.000437\).
The replay checks the arithmetic with interval bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_window.py
~~~
