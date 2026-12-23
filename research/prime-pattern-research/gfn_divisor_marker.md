# Divisor-count tests for the two smooth GFN lists

## Protocol · December 21, 2026

The [earlier cubic marker](quadratic_line_cubes.md) counts positive ordered
triples up to rotation. The [binary version](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
also admits higher powers of two. Here use the actual smooth GFN lists at
[shift one](gfn_disjoint_grid.md) and [shift four](gfn_shift_four.md).
Do small exact checks only. All 40-bit survivors remain unlabeled.

A prime-researcher pilot on integers 5 modulo 12 through 40,000
used Eisenstein divisor sums and a multiplicative-to-additive
map modulo 12,289. A second pilot proposed testing
\(T_r(N)\equiv r\bmod r^2\), where \(T_r\) counts ordered
factorizations into r positive terms. Its independent exponent
scan predicts that omitting 3 from the primes through 23 suffices,
and that no seven of those arities suffice given only the sum
bound. These are design data.

* Recheck all 12,289 residues and the rotation identity by literal
  convolution. On the fresh interval \(40000<n\le80000\) with
  \(n=5\bmod12\), score the binary, ternary and joint tests.
  Retain all n for the unweighted tests. Use the character only
  where defined with nonzero total. Compute true labels by an
  independent prime sieve. Compare against random selection at
  equal survivor counts, report misses and repeated-power errors.
  Keep the next interval in reserve. These are arithmetic identities,
  with no learned features or extrapolated small-number rates.
* Check a full period and its repeat for every local rule, use an
  exact congruence sieve on positive exponents through 8,329,820 and
  test the proposed minimality witnesses by direct binomial arithmetic.
  Reject at one discrepancy. Seek a proof with no perfect-power premise.
* Price a single binary pass at the actual 40-bit inventories, with an
  explicit model for repeated powers, a one-candidate proof and replay
  budget, and the full campaign comparison. Require an implementable
  coefficient extraction at the resulting price for a time saving.
  No discount for an oracle.
* Next try extracting the binary bit from a Lambert series restricted
  to the progression of possible divisors. Test whether repeated
  power-of-two sections cancel the long periods. Require an exact
  denominator calculation and independent finite rank checks before
  ruling out any recurrence. General nonlinear and list-specific methods
  require their own analysis.

## Exact tests using small residues

Let \(N=B^{2^{23}}+1\) be a member of either screened list.
Every prime divisor q has \(q=1+2^{24}k\) by the order of B.
The [40-bit census](gfn_shift_four.md) leaves only \(q>2^{40}\).
The proven width ceiling gives
\[
 N=\prod q^{e_q},\qquad \sum e_q <333192839/40,
 \qquad \sum e_q\le E=8329820 .
\]
The unordered list of exponents is unknown. We use it to prove a
criterion for coefficients, never as an input to a proposed predictor.

For prime r put \(T_r(N)=\#\{(a_1,\ldots,a_r):a_i>0,\ \prod a_i=N\}\).
A prime always has \(T_r=r\). The local coefficient for exponent
\(e=rk+t,\ 0\le t<r\), is
\[
 C_r(e)=\binom{e+r-1}{r-1}=\prod_{j=1}^{r-1}(e+j)/j .
\]
For \(t=0\) this is one modulo r. Otherwise the numerator at
\(j=r-t\) is \(r(k+1)\). The remaining residues are precisely
the nonzero ones except t, giving \(C_r(e)/r=(k+1)/t\bmod r\).
Therefore the product \(T_r(N)=\prod C_r(e_q)\) is r modulo
\(r^2\) **exactly when one exponent is nonzero modulo r** and
that exponent satisfies \(k+1=t\bmod r\). Any composite passing
requires some exponent at least r. Otherwise only one exponent
can occur and it equals one.

**Two sufficient tests.** Take \(p=4091,\ q=4093\), both prime.
Since \(E<p^2\), for either r the exceptional exponent has
\(k<r\) and must be \(1+(r+1)k\) with \(0\le k\le r-2\).
No positive exponent can be divisible by both primes. If one
exponent is exceptional for both tests, it is the only exponent.
The next possible value after one is
\(1+\operatorname{lcm}(4092,4094)=8376325>E\).
If distinct exponents are exceptional, the one for q equals
\(1+4094k\) and is divisible by 4091. This requires
\(k=2727\bmod4091\), hence an exponent of at least 11,164,339.
This proves the converse with no premise on perfect powers.

**Eight smaller tests.** Among primes through 23 omit just three.
An independent bit-packed enumeration and the [periodic sieve](gfn_divisor_marker.py)
give the same 13 locally possible positive exponents

~~~text
1 68530 1610345 1654905 2021790 2171890 4230620
5465460 6021400 6097070 6277505 7590044 8183630
~~~

Only 1 and 7,590,044 can be exceptional for five. The latter
is even and needs an odd partner. One conflicts at five and
the next odd option 1,610,345 exceeds the remaining allowance.
With exponent one present, any other exponent would be divisible
by every test prime, exceeding E. To test minimality, omit in
turn each prime other than three from the full nine. The driver
contains eight pairs of exponents, each of sum at most E, and
rechecks each pair by direct binomials for all nine arities.
The only failed test in each case is the omitted one. Hence no
seven suffice **using only this exponent bound**. This does
not assert that a particular pair occurs in the physical lists.

## Small panel and erroneous passes

For the ternary test take \(\ell=12289\) and
\(\omega=2^{4096}=6240\bmod\ell\).
Define \(\lambda(d)\) on units by \(d^{4096}=\omega^{\lambda(d)}\).
It is additive under multiplication. Smooth bases are units, and
\(B^{2^{23}}\) takes values \(1,6240,6048\), giving total codes
\(1,2,1\) for N. Each occurs for 4,096 of the nonzero input
residues, counting each base power separately. The exceptional
zero base residue gives zero code. For any unit n with nonzero
code, n is a noncube. Every triple has a free orbit under rotation.
Summing over the last coordinate of each orbit proves
\[
  \sum_{abc=n}\lambda(c)=\lambda(n)T_3(n)/3\bmod3 .
\]
This transfers the [older orbit identity](quadratic_line_cubes.md)
to the entire smooth base strip. It requires a weighted coefficient
at n. The total character alone says nothing about primality here.

The prime-researcher pilot used \(A(n)=\sum_{d\mid n^2}\chi_{-3}(d)\)
and \(J(n)=\sum_{d\mid n}\chi_{-3}(d)\lambda(d)\) modulo three,
requiring \(A=1,\ J=-\lambda(n)\). On 2,233 integers 5 modulo
12 through 40,000 with nonzero total code, the tests retained
all 713 primes and 14 of 190 composites with a repeated factor.
All 1,330 squarefree composites failed. Replacing A with
\(\sum_{abc=n}\chi_{-3}(c)\) lowered the 14 to ten. The
input \(3773=7^3\cdot11\) defeats both pairs. These pilot
panels served only to generate the next test.

In the next 3,334 rows, direct convolutions for pairs and
triples used every positive last coordinate. An Eratosthenes
sieve gave 918 primes and 2,416 composites. The character identity
agreed on all 2,246 applicable rows. All prime recalls were one.

| Tests | Selected | Composites | Uniform expected primes at equal count | Enrichment |
| --- | ---: | ---: | ---: | ---: |
| 2 | 1,068 | 150 | 294.07 | 3.1217× |
| 3 | 940 | 22 | 258.82 | 3.5468× |
| 2 and 3 | 918 | 0 | 252.77 | 3.6318× |

Every false binary pass had a square divisor and every false
ternary pass had a cube divisor. The joint zero does not extend
to \(5\cdot7^6=588245\), where the counts are 14 and 84. The
full arithmetic census has no sampling error. It supplies no
estimate of physical error rates. Keep 80,001 through 120,000
unused for another test.

## Cost of a possible evaluator

Only the binary bit is needed for the following sensitivity.
For the [sign-preserving model](gfn_sign_prefix.md), assume a
strike probability at most \(1/k\) at each viable prime
\(q=1+2^{24}k,\ k\ge65536\). Add the assumption that each
subsequent lift has conditional probability at most \(1/q\).
Simplicity of a root gives this ratio among uniform lifts.
The fixed bases need that extra distributional assumption.
Summing over all integer k bounds per-row square and cube
incidence by
\[
  \delta=1/(2^{24}\cdot65535)<9.096\cdot10^{-13},
  \qquad \delta^2/2<4.137\cdot10^{-25}
\]
respectively, using the integrals of \(x^{-2}\) and \(x^{-3}\).
Charge any square across the full census as a failure. A
binary pass at a composite then costs at most \(M\delta\) in
probability on M rows. No assumption of independent errors
across rows is needed for this charge.

Start with \(p=1.781072417990198\cdot40r/333192839\) per
survivor. The [one-gate replacement proof](gfn_prime_dependence.md)
bounds the difference in the hit event from the independent
product by \(g/65535\) under fresh, calibrated lifts. Use the
full minor bounds \(g=256,225\) for shifts one and four.
This charges the event difference once, in addition to the
square allowance and [short-list debits](gfn_direct_rank.md)
of .004091771761 including the allowance over .5. The event
model starts after 40 bits and assumes independence across
progression primes and any terminal thinning. The assumed
marginals and incident laws after selection need validation.

| Shift | Actual M | r | Independent gross | Conservative net | Sufficient prefix |
| --- | ---: | ---: | ---: | ---: | ---: |
| One | 3,814,565 | 1 | .557638 | .549636 | 3,317,200 |
| One | | .99 | .554015 | .546013 | 3,350,707 |
| One | | .977469 | .549433 | .541432 | 3,393,663 |
| Four | 3,717,087 | 1 | .548321 | .540792 | 3,312,705 |
| Four | | .99 | .544717 | .537188 | 3,346,166 |
| Four | | .978070 | .540379 | .532851 | 3,386,983 |

The final sensitivity on each grid preserves .99 times the
32-bit expectation through the actual 32-to-40-bit losses.
Each prefix pays the full-list error bound. With just
independent first and second factorial moments, the gross
Bonferroni bounds at .99 are .481466 and .477280. These are
attainable using counts on zero, one and two with uniform
placements. Matching through order four gives lower bounds
.551499 and .542499. The numerical premise matters.

Take a single passing row, stop on a dispute, and pay for
one [deterministic order proof](gfn_symmetric_carry.md)
and one [independent replay](gfn_window_replay.md).
Include 10,800 seconds for acquisition, census and setup,
318 intervals, all checkpoint and terminal terms, and eight
retries at the worst phase rate. The dominating binomial
tail above eight incidents in 326 attempts at .006204 is
.000240761 rounded up. The overload and run charge is below
.000013094. Both fit the previous .0005 suballowances.
Each full-width price maximizes the primary plus replay
jointly over the allowed valuations. An independent decimal
audit reproduced these six bills and all four nominal and
.99 gross probabilities.

| Shift | Archived seconds | Peak seconds | Adverse seconds | Adverse residual per row |
| --- | ---: | ---: | ---: | ---: |
| One | 4,863,626.69 | 5,139,846.36 | 5,170,101.40 | 6.91756 s |
| Four | 4,838,373.85 | 5,108,489.14 | 5,136,461.91 | 7.10802 s |

This reduced one-device sensitivity leaves about seven seconds
per input for the entire selector, including extraction, sharing
overhead, error checks and setup excess. The [full campaign](gfn_phase_transfer.md)
also funds dispute recovery and a 100-year audit allowance.
Literal convolution through n alone visits at least n terms.
The tests establish no cheaper target-scale evaluation. The
credited time saved is zero, or 1.0000×.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_divisor_marker.py
~~~

Including the character pilot and two runs, one low-priority
M4 thread used 1.65 CPU / 2.37 wall seconds with peak RSS
78,512,128 bytes. Independent marker pilots and pricing
audits used about .81 CPU seconds. No GPU or cloud expenditure,
new physical labels or prize claim. The [December 21 review](LEDGER.md)
of the [award](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules) still applies.
