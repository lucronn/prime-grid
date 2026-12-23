# Where deeper trial division stops paying

The [24-bit screen](grid_strip_lift.md) left **15,797,851** possible
primes. In the independent rough-cofactor model below, reaching 50%
with 13 final tests requires a complete screen through
**\(2^{9684210}\)**. At that depth the expected pool has about 39
survivors. Explicitly visiting even the split primes would take over
\(2^{9684186}\) visits.

Two exact properties of the signed grid limit this strategy.
Every prime above \(2^{55}\) can strike **at most one label**.
Combining \(k\) split primes on a full period still needs at least
\(2k\) arithmetic strips for their exclusions. These claims apply
to the real family. All discovery probabilities below refer to
random replacement integers. [Calculation and checks](grid_strip_limit.py)

## Projected return

A depth \(b\) means excluding every prime divisor through \(2^b\).
Each row grants that screen for free. The test count is a necessary
count under the model. The last column uses a projected 2,256,001
seconds per full test and 365 days per year, rounding down. That rate
extrapolates a Mersenne benchmark to these inputs. There is no measured
prize-size Lucas time. [Planning assumptions](proth_interval_budget.md)

| Depth \(b\) | Expected pool, outward bounds | Tests for 50%, at least | Chance in 13 tests below | T4-years above |
|---:|---:|---:|---:|---:|
| 24 | 15,797,851 | 5,382,811 | 0.00016741% | 385,071 |
| 32 | 11,835,014–11,861,774 | 4,038,384 | 0.00022314% | 288,895 |
| 40 | 9,469,396–9,488,030 | 3,231,180 | 0.00027888% | 231,149 |
| 64 | 5,919,311–5,929,079 | 2,019,808 | 0.00044613% | 144,491 |
| 80 | 4,735,622–4,743,089 | 1,615,905 | 0.00055764% | 115,597 |
| 85 | 4,457,089–4,464,051 | 1,520,863 | 0.00059249% | 108,798 |
| 128 | 2,959,881–2,964,314 | 1,009,981 | 0.00089219% | 72,251 |
| 1,024 | 369,994–370,530 | 126,251 | 0.007138% | 9,031 |
| 1,000,000 | 378–380 | 129 | 6.751% | 9 |

At the current depth, fitting even the lower test count in one year
with 1,000 seconds of setup and 564,000 seconds of checking would
allow **5.754 seconds per test**. Holding test cost fixed instead
gives the following thresholds. The 13-slot row assumes the earlier
564,000-second verification estimate can be achieved. A full repeat
reserves 2,256,001 seconds for verification. Each allowance spreads
all remaining time over the entire pool in a single complete pass.

| Final tests | First depth reaching 50% | Expected survivors | Average screen allowance |
|---:|---:|---:|---:|
| 13 | 9,684,210 | 39.12–39.18 | 0.10400 s per input |
| 12 | 10,468,162 | 36.19–36.25 | 0.13970 s per input |

These thresholds price a hypothetical complete filter. A selective
calculation of [parity answers](grid_translate_family.md) would
have a different cost structure.

## Exact limits on sharing

Write \(A=2^{166096393},\ Q=2^{55},\ J=\lfloor\sqrt Q\rfloor=189812531\)
and \(n_j=A^2 Q-(1+Aj)^2\) with \(|j|\le J\) and
\(j=3,5,9,11\bmod12\). Each eligible label is odd.
If a prime \(p>J\) hits two labels, write them as \(v\pm u\),
\(1\le u\le J\). Their difference in values is \(4Au(1+Av)\)
up to sign. Hence \(1+Av=0\bmod p\) and \(p\mid Q-u^2\).
The latter is positive and smaller than \(2^{55}\). This proves
the single-label claim. [Shared factors](grid_sphere_mirror.md)

Fix a class \(j=f+12i\). Each split prime \(p>3\),
\(p=1,7\bmod8\), forbids two residues of \(i\). For any \(k\)
such primes, let a strip mean one arithmetic progression contained
in the union of their forbidden sets over the integers. Each strip
must fix a forbidden residue at some prime dividing its step.
Otherwise the fixed residues are allowed, and for every other prime
one can choose an allowed progression index by the Chinese remainder
theorem. This would give an allowed point on the strip.

For each of the \(2k\) forbidden residues choose a point having just
that one violation, again by CRT. A strip covering it must fix that
particular residue. Thus any full-period cover requires at least
\(2k\) strips, achieved individually. Conversely every progression
of allowed labels has step divisible by all the primes and covers
just one residue modulo their product. An allowed-set cover requires
\(\prod_p(p-2)\) strips. These are bounds for exact progression
covers on full periods. A bounded interval can have empty strips,
and implicit computations can use other representations.

For \(x\ge2^{35}\) an enumeration of the additional split primes
visits at least
\[
 \frac{x}{\log x}\left(\frac12-\frac1{80\log x}\right)-2^{24}-191
\]
primes. Sum the explicit log-weight bounds in the classes 1 and 7
modulo eight and divide by \(\log x\). We use the weaker error
constant \(1/160\) for each class.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

At 70 bits this exceeds a year of reading one byte per prime at
320 GB/s. At 80 bits, even one visit per operation at the T4's
advertised 260 trillion INT4 operations per second takes over a year.
At 128 bits the split-prime count
exceeds \(2^{120}\), and at 1,024 bits it exceeds \(2^{1013}\).
This concerns direct enumeration regardless of whether most primes
have a root in range. [T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Independent rough-cofactor model

Keep the actual 15,797,851 trial labels. For each let
\(X\le n_j<2X\) be its dyadic interval, \(X\) a power of two.
Independently replace \(n_j\) by a uniform integer in that interval
congruent to 7 modulo 24 and free of primes through \(Z=2^{24}\)
and the 191 [mirror primes](grid_sphere_mirror.tsv). A further screen
on these random integers checks all ordinary primes through \(2^b\).
This extends the [earlier rough-cofactor model](grid_translate_family.md)
on the trial pool. The fixed grid has special split factors and
correlated residues. The model makes no distributional assertion
about \(2^{-R}\bmod p\) or any fixed label.

Let \(M(x)=\prod_{p\le x}p/(p-1)\) and \(M_b\) include all primes
through \(2^b\) and the mirror primes once. For \(x\ge Z\),
\[
 M(x)=e^\gamma\log x(1+\delta),\qquad
 \lvert\delta\rvert<0.2/\log^2 x .
\]
The replay multiplies the additional mirror factors exactly up
to interval rounding. [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

The number of possible replacements after screening is
\[
       C_b(X)=\frac{X}{8M_b}(1+\varepsilon_b),\qquad
       |\varepsilon_b|<5\cdot10^{-12},
       \quad 24\le b\le11200000 .                         \tag{1}
\]
The proof below also applies to any subset of the new primes with
the corresponding product. In particular survival from the current
pool is \(C_b(X)/C_{24}(X)\), close to \(24/b\).
Put \(E=332192841,\ L=(E-29)\log 2,\ H=E\log 2\).
The family size bounds give \(L\le\log X<\log(2X)\le H\).
The explicit log-weight bound in class 7 modulo 24 at \(X,2X\)
gives prime count between
\(X(1-3/(20L))/(8H)\) and \(X(1+3/(20L))/(8L)\).
Divide by (1) to obtain the conditional rates. An upper rate \(r\)
gives the necessary count
\(\lceil-\log 2/\log(1-r)\rceil\) even granting enough survivors.
[Progression bound](https://arxiv.org/pdf/1802.00085#page=5)

### Proof of the screening estimate

Take all primes from 5 through \(Z\) and all mirror primes by exact
inclusion-exclusion. Split the other primes into at most 19 groups
whose upper bit depths are \(b,b/2,b/4,\ldots\), stopping at 24.
Each lower depth is at least half its upper depth. Thus in each
group \(\sum 1/p\le\log(M(\text{upper})/M(\text{lower}))<0.7\)
where the arguments are the two prime cutoffs.

In group \(i\) write \(I_i\) for avoiding all its primes, \(U_i\)
for inclusion-exclusion through degree 14, and \(D_i\) for the
degree-14 term. Bonferroni gives \(0\le I_i\le U_i\) and
\(U_i-I_i\le D_i\). Hence
\[
 0\le\prod U_i-\prod I_i\le \sum_i D_i\prod_{j\ne i} U_j .
\]
For the main term, use independent divisibility with probability
\(1/p\), exactly the CRT density. Each \(D_i\) has mean at most
\(0.7^{14}/14!\). The group survival product is above \(e^{-0.7}\)
by the same Mertens ratio. Writing
\(d=e^{0.7}0.7^{14}/14!\), the relative loss is at most
\(19d(1+d)^{18}<4\cdot10^{-12}\).

For the interval correction each squarefree term of modulus \(m\)
has count \(X/(24m)\) within one, by CRT. In a group with upper
depth \(u\), the terms have distinct products at most \(2^{14u}\).
Each truncation, including the initial exact factors, therefore
has at most \(2^{28b+Z+191}\) terms. Counting the upper sum and
all 19 corrections costs fewer than \(2^{28b+Z+191+5}<X/2^{200}\)
units of absolute error. Since \(M_b<2^{24}\), this establishes (1).

### Finite pool and exact depth crossing within the model

Conditional on which labels survive, their primalities are independent.
If every survival chance is bounded above by \(s\) and every surviving
prime rate by \(r\), the success probability in \(h\) tests is at most
\[
 F(s,r)=1-(1-r)^h-
   \sum_{k=0}^{h-1}\binom{N}{k}s^k(1-s)^{N-k}
                    \left[(1-r)^k-(1-r)^h\right],
 \quad N=15797851 .
\]
This follows by coupling survivor counts with a binomial variable
and testing at most the smaller of the count and \(h\). Lower bounds
on both rates give a lower bound when testing that many labels.
The formula accounts for the chance of having fewer than \(h\) choices.

For a sharp upper bound use \(L=(E-10)\log 2\) for the bulk. This
is valid for \(|j|<\lfloor\sqrt{2^{55}-2^{45}}\rfloor=189719826\)
by substitution. At most 61,804 eligible labels are outside.
If \(r_0\) is the bulk upper rate and \(r_1\) the previous upper rate,
the correction to \(F(s,r_0)\) is at most \(61804s(r_1-r_0)\) by
the expected number of edge survivors. Screening deeper only removes
composites, so the following consecutive depths locate the first
crossings. The precision is internal to this model.

| Tests | Prior depth | Success below | Next depth | Success above |
|---:|---:|---:|---:|---:|
| 13 | 9,684,209 | 0.499999987 | 9,684,210 | 0.500000011 |
| 12 | 10,468,161 | 0.499999998 | 10,468,162 | 0.500000018 |

### Choosing the queried primes adaptively

Grant two arbitrary prime queries per operation, each revealing
proper divisibility across the entire replacement pool. This counts
one query for a modulus used across all labels.
For one year's peak T4 INT4 count take \(K=16398720000000000000000\).
There are more than \(K\) additional ordinary primes through \(2^{80}\)
by \(\pi(x)>x/\log x\). For \(K=2^{79}\) use \(2^{85}\) instead.
[Dusart, Theorem 6.9](https://arxiv.org/pdf/1002.0442#page=9)

Fix a transcript before testing a fresh label with no known divisor.
For each replacement the transcript constrains only that replacement,
because query choices are fixed given earlier answers and the search
seed. Thus independence across labels persists. Among the queried
primes at most \(2^{160}\), (1) applies to any chosen set. Its inverse
survival product is at most the product through the stated 80 or 85
bits by ordering the primes. All larger queries together exclude at
most \(K(2^{-160}+24/X)\) in units of \(X/24\), less than \(2^{-65}\)
of the remaining mass. No primality event is excluded by a proper
divisor query. Using the rate cap divided by \(1-2^{-65}\) on every
fresh attempt still gives the test lower bounds in the 80- and
85-bit rows, respectively. This grants a generous query count in
the random replacement model. Information from a collective prime
test falls outside that calculation.

## Independent checks

Four segments of 32,768 labels each use one residue class apiece,
near the negative endpoint, negative midpoint, zero and positive
endpoint. Direct roots of \(2^E\) and lifted roots of two agreed
at every index. At depths 8, 12 and 16 the combined survivor counts
were 48,242, 32,623 and 24,577. The actual 16-to-24-bit survival
fraction over the full grid with mirror exclusions was
\(15797851/23684516=0.667012\) rounded. The replay also verifies
that all 45 eligible unlisted partners of the mirror roots already
had a small factor. Exhaustive seven-label controls checked the
finite-pool formula. The replay took 0.089 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --offline --python 3.12 --with python-flint==0.9.0 --with numpy==2.5.5 python -B -u grid_strip_limit.py
~~~
