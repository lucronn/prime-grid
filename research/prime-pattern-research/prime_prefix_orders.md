# Can collisions on the actual binary power save work?

## Protocol before the census · December 21, 2026

The [equality screen](prime_early_equality.md#matched-cost-and-probability-of-saving-time)
left two important freedoms open. The input can
supply all bits of the exponent k. A computation can
also reuse the complete prefix already paid for in
a Proth or Lucas test. Compare all signed coincidences
in this stream against going directly to the final
proof. Start with the [generalized Fermat gate](gfn_prefix_equality.md#reversing-the-decision)
as motivation, moving here to the randomly translated
plus and minus binary populations.

* Let \(s=166096404,\ N=2^s k\pm1\), k odd in
  \([2^{s-1},2^s)\). Use all binary prefixes of k and
  all subsequent doublings through \(2^{s-2}k\).
  For each of the bases 2 through 257 in the plus
  case and trace parameters 3 through 257 in the minus
  case, examine any signed relation of up to two or
  eight terms, permitting repeated indices, powers
  on opposite sides of the comparison and either
  overall sign. Include powers against one. Permit
  input-dependent choices and observation times. Require
  all terms in a relation to belong to the same base.
  Count only departures with a nonzero formal exponent.
  Check the necessary order condition at primes.
* Bound the frequency of **any** such relation on
  the whole-modulus powers by requiring it at a
  divisor prime of intermediate size. Presieve through
  \(2^{26}\). Try log-base-two bands (4096,55000000]
  and (32768,18000000] respectively. Control small
  orders and large common factors with sparse signed
  coefficients. Count the remaining congruences
  using a long chunk of free multiplier bits.
  Challenge cancellation of coefficients on whole
  chunks and repeated terms. Use no distributional
  model of actual orders. An independent researcher
  is reviewing the constants and possible sharper
  bands. Include the Gram sieve cost of inputs with
  no suitable band prime. Require bounds below .025%
  and .6% respectively on the expected relative saving
  for the [matched quota](overlap.md#an-explicit-budget-for-a-working-evaluator).
  Give every hit a free correct decision before any
  computation, even where the equality itself would
  not prove compositeness.
* On s=5–9 then 10–14, both signs, keep every survivor
  of trial division through 17. Take the first parameter
  through 257 satisfying the [Jacobi requirements](relations_lift.py)
  and handle parameter failure explicitly. Compare the
  baseline and a chronological early stop on actual
  residues against the initial identity and every saved
  earlier value, including its negative. A prime needs
  a compatible order on at least one applicable exponent.
  Use trace comparisons on the minus arm. Exclude any
  tautology. Count saved transitions, timing including
  parameter selection, sieve and independent replay,
  retention against trial labels and all false rejections.
  Identify a warning case in which a prime has an actual
  prefix collision, extending the census if necessary.
  No fitted model, holdout use or target-scale timing.
* Independently check all signed multisets through four
  terms at s=5,6 against a bit-by-bit reconstruction and
  test eight terms on examples with long inactive chunks,
  repetition and cancellation. Use small prime fields for
  an exhaustive joint congruence control including a
  trace with nonsplit roots and a counterexample to
  treating a nonunit coefficient as a unit. Require
  agreement on all paths. One low-priority M4 thread,
  budget a few CPU seconds, no GPU or cloud use.

## What counts as a collision

Fix the sign and use \(s=166096404,\ M=2^s\). Take
\(N=Mk\pm1\) for any odd upper-half multiplier k.
The [input interval](digit_sieve.md#result) has
\(X=M/4\) rows per sign and every row qualifies by size.
For \(2-s\le i\le s-1\) use
\[
 e_i=\lfloor k/2^i\rfloor,\qquad
 D(k)=\sum_i d_i e_i,\qquad \sum |d_i|\le m .
\]
Negative indices are the doublings after completing k.
There are at most \((4s+3)^m\) possible signed words,
counting all lists with repetitions and blank slots.
A nonzero D is required. At D=0 a positive match
is automatic and a negative match impossible on units.

On plus inputs take a power of a fixed base a, and
on minus inputs a power of a root of \(u^2-au+1\).
A signed collision means that the power at D equals
one or minus one. Products and quotients from the
same base are allowed. If two traces are equal up
to sign in a divisor field, then one of the two
signed exponent combinations works there, since
\(x+x^{-1}=y+y^{-1}\) implies \(x=y\) or
\(x=y^{-1}\). For a negative match replace y by
−y. A trace zero gives a negative match at twice
the exponent. Choices may differ between fields.
A pair of identical indices on the same side does
not give new information merely from equality.

At a prime with the [chosen Jacobi conditions](relations_lift.md#sharp-local-certificates)
the order has two-part exactly M in either family.
Thus a positive collision requires \(D=0\bmod M\)
and a negative one requires \(D=M/2\bmod M\).
Reject only when the possible exponents all contradict
this necessary condition. A compatible collision need
not prove anything. In particular \(2113=33\cdot64+1\)
is prime and \(101^{33}=-101\bmod2113\), an actual
collision at different prefixes. For an equality
forced only by D being a multiple of \(kM/2\), the
largest available exponent must already be at least
\(kM/(2m)\). This leaves at most \(\log_2 m\)
doublings to the plus decision.

## Keeping the odd order large after cancellation

For every prime p in \(2^B<p\le 2^z\) consider all
the proposed bases 2–257 or trace parameters 3–257.
In the latter case the discriminant is nonzero at
these p and the roots are powers in the split or
norm-one group. The order divides \(p-1\) or
\(p+1\) as appropriate. Let r denote its odd part.
Any signed match at p requires \(r\mid D(k)\).

Let H be the product of the nonzero odd parts of
the absolute values of the possible nonzero bit
coefficients in D, retaining just one occurrence
of each. For two terms these divide the product
of \(2^{2d}-1\) over \(1\le d\le2s\), by removing
the lesser power of two. For eight terms use all
signed lists of at most eight powers of two of
indices 0 through \(2s\). There are at most
\((4s+3)^8\), each with log base two at most
\(2s+3\). Thus \(\log_2 H<2^J\) for the J below.
Use the following refined bands after the initial
height estimates. The narrower lower exclusions
come from summing reciprocal mass in separate bands
and omitting bad primes from the sieve.

| m | B | z | J | w | \(\delta\) | \(\tau\) | g |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1,664 | 55,000,000 | 57 | 64 | 1/20 | 128 | 83,000,000 |
| 8 | 6,400 | 18,000,000 | 263 | 272 | 1/80 | 320 | 48,000,000 |

Call a prime good if for every parameter
\(r/\gcd(r,H)>2^\tau\). It suffices to omit the
following sets of primes. Bound their total reciprocal
mass \(\sigma\) counting overlaps freely.

* Omit \(p=\pm1\bmod 2^{40}\) at cost at most
  \(2.0002(1+z\ln2)2^{-40}\). For either sign use
  \(1/p\le1.0001/(p\mp1)\) in the stated band.
* Subdivide by \(2^b<p\le2^{2b}\) starting with
  \(b=B\) and doubling b, truncating at the upper
  limit. Set \(R=b/2-48\). For \(r\le2^R\)
  every remaining p divides \(a^{2^{40}r}-1\)
  or \(V_{2^{40}r}(a)-2\), respectively. The latter
  is nonzero since \(a\ge3\), and the real roots
  have magnitudes less than a. Either log size is
  at most \(9\cdot2^{40}r\). The combined count
  over both families and all r is at most
  \(512\cdot9\cdot2^{40+2R}\). Reciprocal cost
  below \(2^{-43}\) in each of at most 20 bands.
* Otherwise a bad r implies some divisor of
  \(p\mp1\) above \(2^{R-\tau}\) supported on
  primes of H. Use the [positive divisor weights](prime_early_equality.md#charging-menus-with-millions-of-bits)
  with exponent \(\delta\). The sum of \(1/p\)
  for \(p=\pm1\bmod d\) in this band is at most
  \(2.0002(1+2b\ln2)/d\). Therefore the bad
  reciprocal mass in the band is bounded by
  \(2.0002(1+2b\ln2)2^{-\delta(R-\tau)} e^F\)
  where
  \[
  F=(2^{w\delta}-1)(1+2/w)+1+
      2^{J+1-w(1-\delta)} .
  \]
  Indeed for odd primes up to \(2^w\) use convexity
  on \(p^\delta-1\), the dyadic log sum and the
  log-series remainder bounded by
  \(\int_2^\infty x^{-2+2\delta}\,dx<1\).
  Above \(2^w\) charge twice the leading term for
  each of at most \(2^J\) primes. The reciprocal
  estimates form a series with consecutive ratio
  at most \(2\cdot2^{-\delta B/2}\).

Adding gives \(\sigma<.009085\) or .016833. This
accounts for every parameter before looking at k.
The small and large order classes are counting
arguments only. No huge exponent or H is formed.

## An active block of bits

Number the bits of k from low to high. The integer
coefficient of bit l in D is
\[
 c_l=\sum_{i\le l}d_i2^{l-i},\qquad
 c_l=2c_{l-1}+d_l\quad(l\ge1).
\]
Partition at the positive nonzero indices of d.
Inside each of at most \(m+1\) blocks, coefficients
double. The block contributes its initial coefficient
times its ordinary binary value. Hence a block
has either all zero coefficients or a nonzero
initial coefficient c with
\(r/\gcd(r,c)>2^\tau\) for every good p.

Freeze the bits outside the longest block. It has
at least \(\lfloor s/(m+1)\rfloor\) bits before
the fixed endpoints. If active, its free integer
must satisfy one residue class modulo p for
\(p\mid N\), and at most one modulo
\(r/\gcd(r,c)\) for \(r\mid D\). Both moduli
are odd and coprime since r divides \(p\mp1\).
The two fixed bits cost at most two bits of length.
The joint probability is at most
\[
 1/(p2^\tau)+2^{2-\lfloor s/(m+1)\rfloor}.
\]

If the longest block is inactive, let l be the
**last** position with zero coefficient. Solving
the recurrence backwards below l bounds the sum
of absolute coefficients there by
\(\sum_{1\le j\le l}|d_j|\), by the geometric
series. Above l the bound is
\(2^{s-1-l}\sum_{j>l}|d_j|\). Hence
\(|D|\le m2^{s-1-l}\). A nonzero multiple of
\(r>2^R\) needs a final active run of more than
\(R-\log_2 m\) bits. Some active block therefore
has at least \(\lfloor(R-3)/(m+1)\rfloor\) bits,
more than \(\tau+2\). Freeze all blocks except
this one and the long inactive block. The active
block first satisfies the order condition with
probability at most \(2/2^\tau\). Conditional
on those bits the inactive block supplies the
prime congruence with probability at most \(2/p\).
This handles repeated powers, carries and cancellations
such as \(e_0-2e_1=1\).

Sum these two alternative bounds using their common
upper envelope, over all good primes, possible
parameters and words. The raw probability of any
good-prime hit is at most
\[
 512(4s+3)^m2^{-\tau}\,[4(1+z\ln2)+1] .
\]
The final one absorbs the active-block rounding
after summing at most \(2^z\) terms. This gives
\(1.013\cdot10^{-10}\) and \(4.542\cdot10^{-16}\)
rounded up. The result allows access to all k bits
and every prefix, including subsequent choices made
after seeing previous results.

## Rows with no good prime in the band

Use the [Gram sieve](probe.md#bounding-actual-prime-fractions)
on the progression of X raw rows with denominators
squarefree up to \(L=2^g\), supported only on the
odd trial primes through \(2^{26}\) and the good
primes. Every surviving row with no good divisor
is a unit at all these denominators. Its Ramanujan
sums therefore have the same values used in that
proof. The Gram row-sum excess is below
\(2^{2g-E}(1+2g\ln2)<2^{-90000}\) for \(E=s-2\).

For the denominator mass \(\sum_q1/\varphi(q)\)
on this support, group positive integers up to L
by radical. Start with integers having no prime
above \(2^z\). Write \(A=g\ln2,\ C=z\ln2\).
Their reciprocal sum is at least
\[
 A-\sum_{2^z<p\le L}\frac{1+A-\ln p}{p}
 \ge 2A-C-(A+1)\ln(A/C)-7(1+A-C)/C .
\]
The first estimate charges every excluded multiple
by its harmonic series. For the second, the
[log-prime sum](prime_early_equality.md#a-centered-moment-after-the-common-sieve)
up to \(e^t\) in natural units lies between
\(t-6\ln2\) and \(t+3\ln2\) by rounding up
to the next dyadic endpoint for the upper bound.
Its increment from C is at most \(t-C+7\).
Integrate the decreasing weight \((1+A-t)/t\)
against this bound.

Remove disallowed primes from the smooth harmonic
sum by separating their part in every integer and
extending that part to infinity. This divides the
lower bound by at most
\(2(B/26)\exp(.079+1.001\sigma)\). Here 2 is for
even integers, the [product ratio](probe.md#explicit-product-estimates)
from 26 to B uses \(1.41/(26\ln2)+3/2^{13}<.079\),
and every omitted band prime contributes at most
\(1.001/p\) in the natural log. Using the larger
smooth denominator limit raises the available
weight from \(z\ln2\) to at least 53,264,810.65
and 21,432,233.93 respectively before omissions.

## Results on the matched population

Combine the raw no-divisor bounds of .000002624389
and .000025281101 with the good-prime terms. Use
the [one-block quota accounting](prime_early_equality.md#matched-cost-and-probability-of-saving-time)
at 100 million raw positions. Multiply by
\(10^8/(4972340\cdot.999319)\) to condition on
adequate supply. This charges **every** hit in
the block even under arbitrary selection. The
sieve through \(2^{26}\) gives 5.6–6.9 million
survivors with the stated probability bound.
The reference plus schedule uses 4,972,340
full tests at 26.11 days each and one independent
replay, 355,449.208789 T4-years before overhead
at conditional 50% odds. The occurrence bounds
also apply on the minus side. The time conversion
there would require the same quota and power price.

| Signed slots | Maximum expected fraction saved | Maximum T4-years saved | Speedup ceiling |
| ---: | ---: | ---: | ---: |
| 2 | .005282% | 18.775 | 1.000052821× |
| 8 | .050879% | 180.846 | 1.000509041× |

Even a free correct ruling before the first square
on every affected row fails the prespecified saving
thresholds. These ceilings concern rejection by a
nontrivial equality. A different response, such as
a [zero character](prime_prefix_zero.md), can occur
at just one divisor without whole-modulus equality.
The argument does not bound such a response, unrelated
mixed-base identities, or scoring the numerical digits
of a saved residue.

## Checks and reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u prime_prefix_orders.py
~~~

The [checker](prime_prefix_orders.py) evaluates the
bounds with 224-bit intervals. An independent
researcher supplied the initial two-term proof,
checked the last-zero argument and derived the
separate-band and smooth-weight refinements.
The final computation covers both signs of the
field order congruence, including nonsplit traces.

| s | Sign | TF17 survivors | Proved primes | Early exits | Forward transitions saved / original | Control / gate CPU ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 5–9 | + | 89 | 46 | 4 | 6 / 1,270 | .539 / .908 |
| 5–9 | − | 89 | 52 | 2 | 3 / 1,181 | .757 / 1.175 |
| 10–14 | + | 2,867 | 879 | 9 | 47 / 69,674 | 23.166 / 46.898 |
| 10–14 | − | 2,865 | 898 | 21 | 69 / 66,700 | 28.967 / 52.298 |

The gate compared each successive prefix with the
identity and all earlier actual residues and their
negatives, including zero traces, up to the step
before the final decision. The last step used the
original proof. All primes survived. Two and five
larger rows stopped at parameter selection. All
certificates were replayed by direct powering or
an independent companion matrix. Trial labels
agreed. Each transition consumes a bit or a tail
square, with mixed bits possibly requiring extra
products. Timings include generation, selection,
sieve and proof replay. On the larger ranges the
gate took 102.44% and 80.54% more CPU time, speedups
.494× and .554×. A second run confirmed the counts
and direction of both timing losses.

The 15,469 signed words up to length four gave
208,752 bit reconstruction checks, supplemented by
3,072 checks on eight slots. Of 1,944 joint residue
checks, 248 contradicted treating every coefficient
as a unit. The tests included 31 nonsplit cases.
The initial finite pass, one stopped comparison
of overlapping interval enclosures at .05, and the
corrected full run used 1.77 M4 CPU seconds, 2.12
elapsed, peak 46,563,328 resident bytes in total.
The corrected check uses the exact integer bound
on the denominator of \(\delta\). No GPU, cloud,
ranking holdout or physical target tests.
