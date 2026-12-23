# Reusing rational quadratic maps on the actual two-list grid

## Protocol before the census · December 21, 2026

Use the [audited shift-four axes](gfn_shift_four.md#inventory-and-the-shared-calculation).
At \(D=xy,\ B=16D,\ N=B^{2^{23}}+1\), ask how many distinct rows
can share a single quadratic map with rational inputs. Then ask
whether especially reusable maps predict fewer later small divisors.
Use one offline low-priority M4 thread, the existing progression
join through 40 bits and zero target primality labels. Historical
exponents and deeper bands stay out of this study.

* For **every** degree-two rational map \(B=A(t)/C(t)\) of integral
  coefficient height at most \(2^{159}\), try to bound the supply
  below the smaller [funded quota](gfn_discovery_survival.md#joint-support-and-revised-50-price)
  of 1,562,267 even before screening. Apply the additive large
  sieve to the D interval, charging all bad primes using the
  resultant. Use moduli \(1,3,p,3p\) with \(p\ge5\), optimize
  integer cutoffs through 100,000 with weights rounded down to
  \(10^{-9}\), and check the image bound on small finite fields.
* For \(D=a t^2\) with arbitrary rational a and t, grant all
  dyadic rescalings of a for free. Group the distinct primitive
  32-bit survivors by odd squarefree kernel. Count the exact
  maximum supply for a dictionary chosen even after observing
  the rows, through both 32 and 40 bits. Include the selected
  first 3,600,000 rows at 40 bits. Independently reconstruct
  maximal classes by enumerating every admissible odd square
  multiplier on the full interval. Check sampled kernels by
  factoring D directly and verify both archived survivor hashes.
* The **one primary rule** ranks 32-bit survivors by decreasing
  multiplicity of their kernel there. Pick 1,562,267 rows.
  At the cutoff sample ties uniformly using NumPy PCG64 with
  seed 202612219136. Training cost is zero. Lock this selection
  using only the 32-bit survivors. Outcomes are the archived
  first hits between 32 and 40 bits. This is a new predictor
  on an existing complete census, with no fresh prime labels.
* Match every selected count in 32 equal-rank ascending D bins
  crossed with the seven values of \(v_2(D)\). Compare the
  40-bit survivor count with the exact expectation under uniform
  draws without replacement within strata. Show a random draw
  and the central 95% range of 4,095 shuffled controls using
  PCG64 seed 202612219137. Also show the 32–36-bit lift and
  36–40-bit lift conditional on reaching 36 bits in the same
  selected rows, matching their surviving stratum counts.
  Compare with drawing the **original** stratum quotas at 36
  bits wherever feasible, flagging any shortfall.
* Advance only if the overall survival lift is at least 1.01,
  both subband lifts exceed one, the one-sided shuffled p-value
  including ties and the observed trial is below .01, and the
  rule beats the expected 40-bit survivors of the deeper draw.
  This single gate concerns finite-band selection. Require
  independent evidence on a new range and proof-cost accounting
  before changing a discovery budget. Recheck whether physical
  screening already recovers the entire apparent gain.

## One arbitrary rational quadratic map

**At most 1,147,756 distinct grid bases** can occur on one map
under the height bound. This is 73.47% of the nominal paid quota
before any primality or small-divisor test. The bound also applies
to one degree-two outer function of a more complicated rational
map, provided that outer function satisfies the height condition.

Write A and C as coprime homogeneous binary quadratics of height
at most \(H=2^{159}\). Their nonzero resultant R satisfies
\(|R|\le(\sqrt3 H)^4=9\cdot2^{636}\) by the four rows of the
Sylvester determinant. At most 88 distinct primes \(p\ge5\)
divide R, since the first 89 such primes already exceed this
bound in product. For every other \(p\ge5\), the reduction is
a degree-two morphism of projective lines. Reduce a primitive
pair for the rational input at p. Since \(A=16DC\) on this pair,
the denominator is nonzero modulo p by good reduction. Thus the
residue of D lies in the finite image, rescaled by \(16^{-1}\).

Every nonempty fiber on the rational projective points has two
rational points counting multiplicity. A quadratic with a rational
root has its other root rational. There are at most two double
fibers, since the derivative numerator in homogeneous coordinates
is a nonzero binary quadratic in these characteristics. Counting
the \(p+1\) inputs gives at most \((p+3)/2\) image points, even
including infinity. The [driver](gfn_discovery_rational_panel.py)
tested 138,658 ordered ratios up to independent scalings at
\(p=5,7,11,13,17\). It enumerated distinct projective coefficient
triples and rejected common rational zeros. A common irreducible
quadratic would force proportionality. The finite maximum was
4, 5, 7, 8 and 10 respectively, attaining the bound every time.
Bad primes need a separate allowance. For instance
\((T^2+p)/T\) maps the nonzero residues onto all \(p-1\) nonzero
residues modulo p after cancellation, exceeding the bound for
\(p\ge7\).

Let S be any set of distinct such D in the actual interval
\([52\,097\,788\,600,56\,583\,591\,575]\) of width
\(W=4\,485\,802\,975\). For each good prime take an allowed set
of \(\nu_p\le(p+3)/2\) residues. At 3 take both nonzero residues
regardless of R, since each axis omits multiples of three.
The mean-zero function
\[
 f_p(d)=\frac p{\nu_p}{\bf1}_{d\bmod p\ {\rm allowed}}-1
\]
has mean square and value on S both equal to
\(w_p=p/\nu_p-1\). Multiplying these functions over a squarefree
modulus m gives the product of the weights for both quantities.
By the Chinese remainder theorem all Fourier frequencies of that
product have exact denominator m, since each factor has zero mean.
Cauchy–Schwarz and Parseval bound the sum of squares of exponential
sums on S over those frequencies below by
\(|S|^2\prod_{p\mid m} w_p\). Include the constant frequency at
\(m=1\). Different reduced fractions of denominator at most Q
have spacing at least \(Q^{-2}\). The
[additive large sieve](https://doi.org/10.1112/S0025579300004708)
therefore gives
\[
 |S|\,G(Q)\le W+Q^2,
\]
using interval length \(W+1\) and the length-minus-one form.
The weaker numerator \(W+1+Q^2\) yields the same integer bound.

Use \(m=1,3,p,3p\). Put
\(u_p=10^{-9}\lfloor10^9(p-3)/(p+3)\rfloor\) for \(p\ge5\).
Each bad prime can cost at most \(1+1/2\) in these two sums.
Consequently a valid lower bound for the summed weights is
\[
 G(Q)=\frac32+\sum_{5\le p\le Q}u_p
       +\frac12\sum_{5\le p\le Q/3}u_p-\frac32\cdot88 .
\]
The smallest ratio through 100,000 with positive denominator is
at \(Q=59\,811\), giving \(2\cdot10^9G=14\,050\,292\,863\,521\).
The ratio is 1,147,756.673021. Only prime and triple-prime
cutoffs can decrease the ratio. This argument bounds the size
of a single image. It allows higher prime density within that
image and different maps for different rows.

## Exact supply with free dyadic rescaling

For \(D=a t^2\), changing a rational t changes every odd-prime
valuation by an even integer. Allowing a to vary by powers of
two gives exactly one class, indexed by
\[
 \kappa(D)=\prod_{p\ {\rm odd},\ v_p(D)\ {\rm odd}}p,\qquad
 D=2^e\kappa(D)u^2,\quad u\ {\rm odd}.
\]
Conversely every value in this class has such a representation.
This covers every fixed scalar times a square of a rational
function, including all rational linear fractional changes inside
the square. Granting the full rational line for t enlarges any
restricted input list. In particular, it covers all positive
even powers at zero offset. Each progression prime \(q=1+2^{24}k\)
sees the same quadratic sign throughout a class because two is a
square. A strike requires the sign \((-1)^k\), by raising
\((16D)^{2^{23}}\equiv-1\) to k. The
[conditional sign law](gfn_sign_prefix.md#conditional-law-and-variance)
still requires the higher powers for the actual strike.

The program assigns one generating pair per distinct D and uses
\(\kappa(xy)=\kappa(x)\kappa(y)/\gcd(\kappa(x),\kappa(y))^2\).
It verifies 1,024 random entries by direct factorization. Sorting
class sizes in descending order gives the exact largest union for
any fixed dictionary size, including a dictionary picked after
all outcomes. The two right columns give the fewest classes
needed to span the two paid quotas even before later screening.

| Population | Rows | Classes | Singletons | Largest | Maps for 1,562,267 | Maps for 1,578,064 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32-bit survivors | 4,590,366 | 4,213,704 | 3,972,262 | 233 | 1,185,605 | 1,201,402 |
| 40-bit survivors | 3,717,087 | 3,450,734 | 3,279,206 | 185 | 1,295,914 | 1,311,711 |
| First 3,600,000 at 40 bits | 3,600,000 | 3,348,366 | 3,185,318 | 174 | 1,310,633 | 1,326,430 |

The minimum counts for 3,600,000 rows are 3,223,338, 3,333,647
and 3,348,366 respectively. Kernel 91 attains all three maxima.
There are 1,569 possible integers \(91\cdot2^eu^2\) across the
interval for \(0\le e\le6\) and odd positive u. An alternate
implementation computed each axis by a largest-prime-factor
sieve, checked divisibility by every possible first axis key
until a complementary key was found, and rejected perfect powers
of the odd part with GMP. This gave 259 grid members, all
primitive. It tested every progression index with GMP primality
and direct modular powers of each remaining \(16D\). Counts
at 32, 36 and 40 bits were 233, 209 and 185. The 40-bit
endpoint \(D=56\,032\,534\,376\) for the selected panel left
174. This independent arithmetic check covers the extreme class.
The full histogram uses one implementation.

## Finite-band result

The rule took all 618,104 nonsingletons and 944,163 random
singletons. The full grid had 4,126,276 survivors at 36 bits.
In each stratum let h be the selected count, n the available
count and l the later survivors. The matched expectation is
\(\sum h l/n\). For the second subband all three counts refer
to those entering at 36 bits. The cumulative comparison uses
the original selection at 32 bits.

| Band | Selected survivors | Matched expectation | Lift |
| --- | ---: | ---: | ---: |
| 32–36 | 1,404,425 | 1,404,299.88 | 1.00008910 |
| 36–40 conditional | 1,265,016 | 1,265,153.67 | .99989118 |
| 32–40 primary | 1,265,016 | 1,265,042.16 | **.99997932** |

The first shuffled control gave 1,264,913. The central 95%
range was [1,264,277.35, 1,265,776.30] with one-sided
\(p=.5217285\). These are independent hypergeometric draws
within the 224 strata conditional on their observed totals.
They describe random allocation on the fixed grid. Interpreting
the tail as a null test of the ranking requires within-stratum
exchangeability. Shared divisors and repeated kernels can induce
dependence. The full census differences themselves are exact
for the fixed selection. The ranking recalls 34.0325% of the
40-bit survivors and leaves 2,452,071 out. All of those remain
unresolved. No inference on prime recall follows.

Every stratum supported drawing the original quota after the
36-bit screen. That deeper draw expects **1,407,343.67**
survivors at 40 bits, 142,327.67 more than the rule. The common
32-bit screen has 24 progression primes, followed by 289 and
4,569 in the two bands. The full 4,882-prime compiled join took
1.96825 wall seconds including direct confirmation of its hits.
The predictor alone cost .54576 CPU seconds for features with
sample checks and .35246 for ranking. Training cost was zero.
The separate cost of just the 289-prime increment was unmeasured.

The gate failed. Even the ranked list surviving only to 40 bits
is already 297,251 short of the nominal paid quota. The
[funded campaign](gfn_discovery_survival.md#joint-support-and-revised-50-price)
uses 3,600,000 measured survivors at that depth, then 3,129,803
at 46 bits, with a conditional mean supply floor of 1,673,666.78
at \(k<13\cdot2^{56}\). Its actual shallow sieve already
removes every strike counted in the outcome. Credit **0% savings,
1×**. Retain 112,524.691365 / 113,642.000729 T4-years for a
modeled 50% discovery and proof chance at nominal / .99 density,
including generation, all screening and transfers, full tests,
retry protection, recovery, proof, independent replay and audit.
The model uses extrapolated density and deeper supply. The next
distinct test would bound the joint image of a small dictionary
of quadratic maps with different branch points, where the shared
zero-offset kernel argument no longer applies.

## Reproduction

Run from the project root with the sibling shared join header.
Append `--check-key` to run the independent extreme-class check.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --with google-colab-cli==0.8.1 --python 3.12 python -B -u \
  gfn_discovery_rational_panel.py
~~~

The main run took 4.84 CPU / 5.03 elapsed seconds on one M4
thread, peak RSS 519,815,168 bytes. The separate extreme check
took .92 CPU / .92 elapsed seconds, peak 74,481,664 bytes.
No GPU, cloud, full target test or new training labels. The
audited 32-bit, 40-bit and first-strike digests all matched.
SHA-256 of the 32-bit kernel array in ascending D order as
little-endian uint64, then of the byte selection mask

~~~text
3888c4a005d739364951361d39759c0facf3e8eaa1ebcf0696822130567b7d94
22207b8fb646b513cf25cd590c4dd50bb7db6fe8ea7ed3882ef78c1b31c398f4
~~~
