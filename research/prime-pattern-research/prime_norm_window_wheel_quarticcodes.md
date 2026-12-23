# Growing quadratic witnesses and the resolution of a prime-count oracle

## Protocol · December 20, 2026

A [fixed ray class](prime_norm_window_wheel_quarticray.md)
leaves prime-modulus alternatives. Consider witnesses
whose bit sizes grow linearly in the target exponent.
Could a rule on their joint signs direct the few full
proof attempts affordable in a year? Measure a deliberately
favorable benchmark that gets the true prime count
of each sign class for free. Distinguish resolution
under the homogeneous null from predictive evidence.

1. On the [actual TF17 pool](prime_norm_window_wheel_quarticprice.md)
   use \(b=-2,\ y=b^a,\ N=f_v(y)\) and signs of
   \(b^e-1,b^e+1\), in that order. Take
   \(e=\lfloor(a+\lfloor m/2\rfloor)/m\rfloor\)
   for \(m=1,\ldots,9\) in order, then \(e=a-1,a+1,a+2\)
   at \(m=1\). Use the first 8, 12, 16, 18, 20, 22
   and 24 bits, both alone and within the 82 fixed
   multiplier and parity rows. The primary comparison
   uses all 24 bits without row labels. Record cell
   sizes, singletons, collision pairs and attainable
   recall. Include a fair independent-bit occupancy
   comparator. No tuning on the census.
2. Prove the agent's nearest-quotient reduction for
   both signs, negative remainders, even constants,
   negative values and zeros. Prove the claim for
   cyclotomic factors when their indices divide
   \(2m\). Check signed cases directly on small
   inputs, compare sampled physical labels with an
   independent Jacobi replay, verify the doubling
   identity where applicable, and include a wrong
   sign or phase control. Any zero among these TF17
   survivors invalidates the implementation.
3. Freeze the homogeneous null at the most favorable
   TF17 rate \(17e^\gamma/(4a_0+1)\) per label.
   Treat each cell as exchangeable. Grant an oracle
   the true count per cell but no within-cell ranking.
   Bound the optimal success at 10 and 17 attempts
   and at the actual affordable attempt count with
   [9M proof, replay and reserve prices](prime_norm_window_wheel_quarticfifo.md).
   Use independent prime flags for the main calculation.
   Give a separate upper bound using only marginal
   rates and a random order inside ties. Validate the
   oracle bound on small exact populations. Report
   the fewest bits among the frozen prefixes for which
   the oracle could reach .50. Reject the proposed
   resolution if even the oracle falls short. If it
   passes, require a separately validated predictor
   before claiming any gain.
4. Pay full detection, preprocessing and primary
   costs. Use one low-priority M4 thread, targeting
   six CPU seconds, no GPU, cloud, production powers
   or new primality labels. The earlier TF17 census
   has already been used for other experiments.

### Follow-up after the first census

At the maximum exponent the calendar permits
11 tests. The 22-bit count oracle gives .49067
and the 24-bit one .56929 at this budget. Check
12 tests as a favorable upper bound using the
minimum exponent, because actual tests have
different prices. Compare the exact, weaker
nonempty-class oracle at the low and high
endpoints of the TF17 probability range. Include
the additive score debit. Verify the exact formula
by summing every tiny class outcome. Compute
the fair-bit comparison analytically. Also test
whether four fresh incorrect mappings of signs
could survive the phase checks. Keep the raw
histograms in a temporary file only for the
following classifier-cost calculations.

## Result

The 24 signs alone split 10,909,730 TF17 survivors
into 3,795,321 cells. Given perfect information
on **which cells contain a prime**, an eleven-test
policy reaches .569287 under independent homogeneous
prime flags at the favorable TF17 rate. Twenty-two
signs alone fall short, even granting twelve attempts
and the stronger exact counts after the existing
score debit. The oracle supplies all predictive
information here. Random choices at eleven attempts
give .000001003 probability. No accuracy for an
implementable predictor has been demonstrated.

### Computing signs of numbers with millions of bits

Let \(t=(-2)^e,\ e\ge3,\ a=me+r\) and
\(\varepsilon=\pm1\). Put \(D=|t-\varepsilon|\)
and
\[
 A=(-2)^{4\max(-r,0)}f_v(\varepsilon^m(-2)^r),
 \qquad h=\operatorname{oddpart}(|A|).
\]
The rational value inside the polynomial is never
a quartic root. Reduction modulo \(D\) gives \(A\)
congruent to a unit square times \(N\). In particular
\(\gcd(N,D)=\gcd(h,D)\). Since \(N=1\bmod8\)
we may discard the numerator sign and interchange
the Jacobi arguments. Also \(D=-\operatorname{sgn}(t)
\varepsilon\bmod8\), so powers of two in \(A\)
are squares in the Jacobi symbol. Reciprocity
with the odd part gives the prime-researcher
agent's formula
\[
 \left(\frac{t-\varepsilon}{N}\right)=
 (-\operatorname{sgn}(t)\varepsilon)^{[A<0]}
 \left(\frac{1-\varepsilon t}{h}\right).
\]
The argument works for zeros as well. For
\(|r|\le4\), both the forward and reciprocal
quartics give \(|A|\le16^4+16^3+63\cdot16^2+1
=85761\). Every possible zero was therefore
already removed by TF17. Signs repeat with
period dividing \(\operatorname{lcm}(2,\operatorname{ord}_h(-2))\)
in \(e\) for a fixed row, \(m,r,\varepsilon\).
Use period two for \(h=1\). This also bounds
all possible gcd witnesses with \(|r|\le13\)
by \(2^{56}\), since \(8192^4+8192^3+63\cdot8192^2+1
<2^{56}\).

For \(j\ge3,\ j\mid2m\), the modulus \(\Phi_j(t)\)
is positive and one modulo eight. Modulo this
integer \(t^m=\sigma\), with \(\sigma=1\) for
\(j\mid m\) and \(-1\) otherwise. Indeed in the
second case \(\Phi_j(X)\) divides \(X^m+1\).
Form \(A,h\) with \(\sigma\) in place of
\(\varepsilon^m\). Reciprocity gives
\((\Phi_j(t)/N)=(\Phi_j(t)/h)\). These additional
signs use the same two small moduli. Moreover
the two binomial signs multiply to the minus
sign at \(2e\). This creates genuine repeated
information whenever the chosen exponents align.

The [C census](prime_norm_window_wheel_quarticcodes.c)
used 3,906,664 periodic table positions across the
41 multipliers. The [independent replay](prime_norm_window_wheel_quarticcodes.py)
checked 27,552 binomial signs including 2,905 zeros,
13,776 doubling identities and 22,960 cyclotomic
cases. Omitting the correction for a negative
integer failed 4,995 times. Direct FLINT Jacobi
checks at all 456 physical probes agreed. Phase
shifts 2, 6, 30 and 210 each reached the stopping
count of 32 nonzero disagreements. All earlier
TF17 prefix counts agreed.

### What could a class count tell us?

Let \(g_n\) be the number of cells of size \(n\),
and \(B\) the attempts. Conditional on counts and
exchangeable positions within each independent cell,
a cell with \(k\) primes has failure probability
\(\binom{n-k}{b}/\binom nb\) after \(b\) distinct
tests. Its successive failure ratios decrease.
Thus on the all-miss path the log failure is
concave in the allocation. A positive cell of size
at most \(B\) can be exhausted. Otherwise an
extreme allocation suffices, spending all \(B\)
tests on one cell. If the oracle supplies only
presence, put \(s=1-p\). Conditional success in
a positive cell is \((1-s^b)/(1-s^n)\). The
same decreasing failure ratios hold, and for
fixed \(b\) the smallest positive cell is best.

Under independent prime flags with common probability
\(p\), let \(L_n=\sum_{j<n}jg_j\). The exact
success for the presence oracle is
\[
 \sum_n s^{L_n}(1-s^{ng_n})
       \frac{1-s^{\min(n,B)}}{1-s^n}.
\]
Replacing the fraction by \(\min(1,B/n)\) gives
a lower bound. Adding \(p^2\sum_{n>B}g_n\binom n2\)
to that lower bound is an upper bound even for
the count oracle, by a union bound on two primes
in the same large cell. In all remaining outcomes
the lower-bound policy has the count oracle's
success. Separately, fixing random orders inside
ties requires success within the first \(B\)
positions of at least one cell. With
\(U_B=\sum_n g_n\min(n,B)\), this bounds success
by \(1-s^{U_B}\), or \(\min(1,pU_B)\) using only
marginals bounded by \(p\) and random tie orders
independent of the hidden locations. Conditional
on a single uniformly located prime the oracle's
recall is exactly \(U_B/10909730\).
All 1,288 small allocation cases agreed with
exhaustive optimization and summation over counts.

### Physical support and one-year comparison

The frozen eleven-test results below use
\(p=9.11465579\cdot10^{-8}\). The last two columns
report a count-oracle upper bound, with and without
the multiplier and parity available as extra labels.

| Signs | Pooled cells | Singletons | Largest | Pooled \(U_{11}\) | Pooled upper | With row upper |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 256 | 0 | 254,271 | 2,816 | .000257 | .004526 |
| 12 | 4,096 | 1 | 76,121 | 44,933 | .003719 | .043266 |
| 16 | 64,240 | 1,186 | 15,829 | 655,467 | .050107 | .295863 |
| 18 | 242,115 | 13,145 | 7,117 | 2,178,743 | .162073 | .456906 |
| 20 | 810,896 | 123,778 | 3,630 | 5,146,945 | .359080 | .517118 |
| 22 | 1,827,507 | 545,371 | 2,850 | 7,526,795 | .490671 | .544123 |
| 24 | 3,795,321 | 1,948,719 | 2,136 | 9,273,839 | .569288 | .579673 |

At 24 bits the pooled list has 107,757,777
colliding pairs. Its single-prime recall is
85.0052%. The independent fair-bit null would
give about 10,909,730 accessible slots to the
same cap, by summing truncated binomial occupancy.
At 20 bits the corresponding comparison is
5,146,945 versus 9,847,584. Even meaningless
bits can make excellent identifiers. With the
rows visible, 20 is the first passing width
among the frozen choices. In the pooled primary
comparison 24 is the first. At ten and seventeen
attempts the 24-bit pooled count oracle is bounded
above by .563952 and .588951 respectively.

The [9M calendar](prime_norm_window_wheel_quarticfifo.md)
charges 111.80281 fixed days including the full
102 replay, setup, existing raw inventory, transfer
and 75-day reserve. A primary at the high endpoint
with handoff takes 21.44140 modeled days. Allow
one minute additionally for the sign census.
Eleven tests fit at every exponent and at most
twelve at the cheapest. At twelve tests even the
favorable pooled 22-bit count bound .50073198
falls to .49872998 after the .002002 execution
and carry allowance. At eleven the pooled 24-bit
presence probability ranges from .560289 to
.569287 when substituting the uniform endpoint
rates. At the higher rate the full pool has
.630049 discovery probability. A perfect presence
oracle would capture 90.36% of that opportunity.
The resulting figures assume knowledge of the
occupancy flags at zero cost. Any actual inference
must be paid from the remaining time.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticcodes.c -o /tmp/prime_norm_window_wheel_quarticcodes
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticcodes.py --save-histogram /tmp/prime_norm_window_wheel_quarticcodes-counts.json
~~~

Two builds including the missing-header correction
and two runs used 3.59 M4 CPU and 3.74 wall seconds,
peak RSS 73,039,872 bytes. The final C run spent
.624 CPU seconds on sieving and accounting, .152
on tables, .405 on grouped signatures and .050
on the pooled histogram. No GPU or cloud. Next
calculate the required error rates of a noisy
presence oracle. No actual discovery speedup
or new prime is credited.
