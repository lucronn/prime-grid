# Simultaneous zero signs throughout the plain suffix

## Protocol · December 21, 2026

The [selected differences](gfn_mixed_checkpoint.md#zero-signs-and-the-matched-sieve)
lost their observed zero-symbol saving by 22 sieve bits.
Test the larger event across **all** rotations and every
plain checkpoint up to a chosen depth J, including the
actual retained sides. Keep the entire arithmetic of three
fixed. Count only possible orders at primes in the
admissible progression. No assumed distribution of the
order of a random base can replace the order of three.

* Test the exact reduction to one unit decision 24 squares
  later at physical size. On \(B=16d,\ d\le511\) odd and
  coprime to three, \(L=4,8\), use \(W=\operatorname{rad}(d)\)
  and \(H=d^L/W\). Trial divide through 257. At J=0, 4
  and halfway to \(sL-\log_2 A\), compare every individual
  difference against the single check. Require zero losses
  among independently certified primes. Record the number
  of rejections missed by just testing the unrotated sign
  at J. Repeat with a 4,095 sieve on the same inputs.
* Compute a population ceiling using only a conditional
  upper strike probability \(A/(q-1)\) at each unscreened
  progression prime q given the selected row and previous
  screens. This is an extra assumption in the unscreened
  range. Allow arbitrary dependence across rows and primes.
  Freeze the 2,400 by 2,400 axes. Bound every subset of
  either wider quota, preserving the 46-bit inventory and
  granting all later needed supply. Price at both a complete
  79-bit cut and the wider complete-period cut. Keep
  recovery, proof, replay and delivery charges fixed.
* Sum over possible orders by a fractional power
  \(\alpha=0.20,0.21,\ldots,0.44\). Use the cyclotomic
  product bound, reciprocity modulo three, the geometric
  series in the dyadic part and the Euler products for
  the odd parts. Bound the mean of the largest quota
  weights by the exact positive parts over the two axes.
  Compare against dropping the order refinements.
  Check small products by exhaustive sorting. Use interval
  arithmetic and one low-priority thread. Reject the
  ceiling on any failed inequality. If the free upper
  saving is below 1% of the all-in bill, require an
  additional argument before any larger experiment.
  No scaling from a small empirical rejection fraction.

### Correction and positive controls before the second run

The TF257 and TF4095 panels had no hits. Repeat on the
entire raw interval to demand at least one positive control,
including a case missed by the single unrotated sign. Verify
every endpoint with independent binary Jacobi and direct
modular powers. Keep all earlier zeros in the record.

The first pricing pass used the reduced odd Euler factors
on the endpoint error of the two-residue harmonic estimate.
That error term needs the unrestricted factors. Multiply
it by three, since restoring them costs at most
\((5/4)^{9\alpha}<3\) on the primitive physical grid
with at most nine odd factors. Require direct interval
checks of this inequality and both sorted and sampled
thresholds. The corrected prices supersede that first pass.
Also check the bounds for every integer h from one to 64
and list lengths through 128 against both allowed pairs
of residue classes and the single progression, in direct
double precision as a numerical falsification test. The
pricing inequalities themselves require proofs.

## One decision for every level and rotation

Put \(A=2L=2^a,\ B=16xy=2^s d\), d odd and coprime
to three. On the [physical grid](gfn_shift_four.md)
\(a=24,\ 4\le s\le10\). The [retained order proof](gfn_order_remainders.md#a-deterministic-order-bound)
uses \(H=d^L/W\), W odd. Write
\(Y_j=3^{H2^j}\bmod N,\ N=B^L+1\).
For every \(0\le J<sL-a\),
\[
 \exists j\le J,\ 0\le b<A:\ \left(\frac{1-B^bY_j}{N}\right)=0
 \quad\Longleftrightarrow\quad
                  1-Y_{J+a}\text{ is a nonunit modulo }N .
\]
At each divisor prime B has order exactly A, since its
L-th power equals minus one. Its powers exhaust the A-th
roots of unity. Thus a zero at j is equivalent at that
prime to \(Y_j^A=1\), which persists under squaring
through J. Conversely \(Y_J^A=1\) gives a rotation at J.
This also covers repeated prime factors and an entire
modulus giving zero. If N is prime, three is a nonsquare,
so its order has two-part \(2^{sL}\). The odd H and
\(J+a<sL\) preclude the right side. Only the equivalence
and prime retention are unconditional.

The single check can wait for the actual saved state
\(Y_{J+a}\). This avoids re-evaluating those a squares and
reduces the remaining suffix. A real decision must still
pay for extracting the exact residue, checking the unit
condition and resuming or closing the protected run.

## Counting the possible orders of the literal three

Let \(Q\ge2^{79}\) be the end of a complete screen,
chosen divisible by A. For each fixed selected input,
assume the [prescribed-sign strike cap](gfn_smooth_panel.md#what-the-selector-can-see)
\(A/(q-1)\) continues to hold at any unscreened progression
prime q compatible with an exit, **conditional on the
selection and preceding screen**. The cap follows locally
in the uniform-lift model when fresh and independent of
the fixed order of three. Three is absent from the grid
axes. Extending this cap beyond the campaign's cut is an
extra modeling assumption. It does not follow from the
79-bit prime hazard or from testing smaller inputs.
Only the marginal upper bounds are used below, with a
union bound over q. No independence across q or jobs
is required.

If a zero occurs at q, the order \(r=2^b t\) of three at
q divides \(H2^{J+a}\). Enlarge the possibilities to every
\(b\ge0\) and every odd t supported on the primes of d,
without bounding their multiplicities. Put
\[
       M=\operatorname{lcm}(A,r)=\max(A,2^b)t,\qquad
       h=\lceil Q/M\rceil .
\]
Necessarily \(q=1+Mz,\ z\ge h\). Let J' count the primes
in the r class. Their product divides \(3^r-1\), giving
\(J'\le r\log(3)/\log Q\). A refinement suggested by an
independent researcher uses the cyclotomic factor
\(\Phi_r(3)\). Exact order implies divisibility by this
factor since \(q\nmid r\). The Möbius product gives
\[
   \log\Phi_r(3)\le\varphi(r)\log3+
       \sum_{i\ge1}-\log(1-3^{-i})
       \le\varphi(r)\log3+3/4 .
\]
Indeed each summand is at most \(3\cdot3^{-i}/2\).
For any nonempty class charge \(3/4\) per prime to get
\(J'\le c\varphi(r)\) with \(c=\log3/(\log Q-3/4)\).

There are at most two allowed residue classes of z modulo
six. Since \(q\equiv1\bmod4\), three is square at q
exactly for \(q\equiv1\bmod3\). When \(b<a\), three
is square and \(3\mid z\). For \(b\ge a\) the same
holds when z is even, forcing \(6\mid z\). An odd z then
requires \(Mz\equiv1\bmod3\), leaving either one or five
modulo six. Here \(3\nmid M\).

Sorting admissible z from h, the first two terms cost at
most \(2/h\) in reciprocal sum. The i-th subsequent term
for \(i\ge1\) has denominator at least \(h+3i\), since
each block of six has at most two hits. Integration gives
\[
   \sum_z 1/z \ \le\ 2/h+\tfrac13\log(1+3J'/h).
\]
Without the progression refinement the bound is
\(f(J'/h)\) where \(f(x)=x\) below one and
\(1+\log x\) above. Sum the first h terms separately
then integrate the decreasing tail. Also
\(\log(1+x)\le f(x)\). For \(0<\alpha<1/2\),
\(f(x)\le C_\alpha x^\alpha\) with
\(C_\alpha=\exp(\alpha-1)/\alpha\), by maximizing
the quotient. Multiply by \(A/M\) to convert to the
charged strike probabilities.

## Summing the envelope

Let \(\beta=1-2\alpha,\ G=(1-2^{-\beta})^{-1}\),
\(U=\sum_{b=0}^{a-1}2^{(b-a)\alpha}\) and
\(u=2^{-a\alpha}\). For odd t the main term has weight
\(t^{-\beta}(\varphi(t)/t)^\alpha\). Its Euler product is
\[
 E(d)=\prod_{\ell\mid d}
 \left(1+\frac{(1-1/\ell)^\alpha}{\ell^\beta-1}\right),
\]
with prime indices only. For \(b=0\) the two-part has
totient one and for \(b\ge1\) it gets the discount
\(2^{-\alpha}\) relative to \(2^{b\alpha}\). The total
exit probability is at most
\[
 E(d)\left[
 C_\alpha 3^{\alpha-1}(cA^2/Q)^\alpha
   \{u+2^{-\alpha}(U-u+G)\}
  +6(A/Q)^{1-\beta}(a+G)
 \right].
\]
For the error term use \(1/h\le(M/Q)^{1-\beta}\).
The resulting unrestricted odd Euler product has numerators
one in place of the totient discounts. On the physical
grid d has at most nine distinct primes, all at least five,
so its product is at most
\((5/4)^{9\alpha}E(d)<3E(d)\) in the tested range.
This accounts for the factor six. With no refinements
use the unrestricted product, \(c=\log3/\log Q\),
replace the braces by \(U+G\), and omit both the power
of three and the error term.

Give every affected primary all \(sL\) plain squares for
free, even if the exit could only occur late. The actual
maximum is smaller. To charge any selected set of C
distinct jobs, upper bound \(sE(d)\) by
\[
 \tfrac14(4+v_2(x))E(x_{\rm odd})(4+v_2(y))E(y_{\rm odd}).
\]
Repeated support on the two axes only increases the bound.
Round each axis weight up at \(10^{-9}\) with 160-bit
ball arithmetic. For every threshold T the sum of the
largest C pair products is at most
\(CT+\sum_{i,j}(X_iY_j-T)_+\). Use every pair, including
duplicates and ineligible entries, in this upper sum.
The 40-stride subsample only chooses T. Sorted integer
prefix sums charge every positive part exactly. This
allows arbitrary subsets of the claimed sizes without a
representative-row assumption. No finite input sampling
is used to infer a population frequency.

## Checks and conditional costs

The [control](gfn_suffix_units.py) inspected 50,616
individual differences and compared every selected
endpoint with a direct power, a binary Jacobi calculation
and the unit decision. All agreed. On 171 raw rows
per L the following are exact counts.

| L | J values | Raw hits | Missed by the unrotated sign at J | TF257 rows | TF4095 rows | Certified primes |
| ---: | --- | --- | --- | ---: | ---: | ---: |
| 4 | 0, 4, 6 | 18, 58, 59 | 18, 0, 1 | 89 | 62 | 28 |
| 8 | 0, 4, 14 | 87, 89, 89 | 87, 2, 0 | 69 | 47 | 8 |

Every hit disappeared by TF257 on these lists. All 36
primes survived each comparison. Both sieve controls
therefore have exactly 1× enrichment and zero additional
forward-step saving. The 24,576 harmonic checks and the
integer positive-part comparisons passed. Both axis
digests matched the [physical inventory](gfn_shift_four.md#inventory-and-the-shared-calculation).

For the [wider list](gfn_wave_extend.md#observations-and-bounds)
the complete-period cut used is
\(Q=2^{24}(13\cdot2^{56}-70383)\). The shorter cut
checks the sensitivity to relying on the extension.
Use the [same quota, proof, replay and recovery charges](gfn_skip_weave.md#campaign-sensitivity)
throughout. The two price references are 112,524.879600
and 113,642.206628 T4-years. The table gives upper limits
on **expected primary square savings** in the stated
model. The minimum over the predeclared grid occurs at
.35 and .36 for the two cuts respectively.

| Cut | Density | Basic ceiling, T4-years | Refined ceiling, T4-years | Percent | Speedup ceiling | Seconds per job |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 79 | Nominal | 994.057260 | 345.919896 | .3074164% | 1.003083644× | 6,986.84 |
| 79 | .99 | 998.828583 | 347.640659 | .3059081% | 1.003068468× | 6,951.32 |
| Wider | Nominal | 310.100377 | 107.459570 | .0954985% | 1.000955898× | 2,170.46 |
| Wider | .99 | 311.503064 | 107.964629 | .0950040% | 1.000950944× | 2,158.83 |

The wider seconds per job are generous break-even ceilings
on all extra work including extraction, protected copies,
the unit decision, recovery and resumption. No such positive
rate was measured. The small panels had zero incremental
yield at both sieve depths. Assign zero speed credit. A
sharper estimate would need to retain more of the actual
odd support, measured sieve history or arithmetic of three
than the envelope uses. No full-size candidate test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_suffix_units.py
~~~

The initial pass used 1.30 M4 CPU seconds, 1.42 elapsed,
peak 73,760,768 bytes. Correcting the endpoint and adding
the controls took 1.20 CPU seconds, 1.21 elapsed, peak
74,006,528 bytes. No GPU or cloud work.
