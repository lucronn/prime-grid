# Acquiring one ordinary trit on a wrapped interval

## Protocol · 2026-12-18

Test a direct joint evaluator for the
[pre-sieved quadratic line](quadratic_line_cubes.md).
Input only \(A,Z,t_0,R\), starts, odd steps and
rank lengths. Use neither factorizations of the labels
nor primality calls in the evaluator. Contrast with
a separate toy oracle using full factorizations.

* Sort \(xyz=N_i\) as \(x\le y\le z\). On the
  noncubes of the line give weight 2 to strict
  triples and 1 to triples with a tie. Enumerate
  \(x\le y,\ xy^2\le N_0\) jointly for the whole
  interval. Solve the polynomial congruence modulo
  \(q=xy\) from its prime-power roots, allowing
  singular roots. Use the exact decreasing size
  cutoff and [interval counter](quadratic_line_ideal.md).
  Compare with grouping by \(q\) throughout the common
  range \(q^2<N_{R-1}\), where every pair is usable.
  Test an erroneous all-strict count, deleting the
  upper cutoff, and discarding singular roots.
* Use toy \(k=4,5,6\), \(K=2^k,\ A=2K^2-1\),
  \(Z=1\) and the largest power of two \(R\)
  with \(d=t_0+18i<K^2/2\). Here \(N_i=2\bmod9\)
  precludes cubes. For each line also test \(Z=2\).
  Check every contribution at every label by
  inverting the root lists. Compare with independent
  integer factor allocations for full, short and
  signed adjacent wrapped queries. Include one
  repeated-factor example with \(y=z\), and insert
  a singular miniature if one of the controls is
  vacuous. Record setup, row counts, cancellations,
  runtime and storage, including rows missing this
  particular sample. Reject any mismatch.
* Upper cost test for the target. Count distinct
  nonempty rows in the common range from the two
  split classes in \((2^{116},2^{117}]\). Discard
  even all divisors of \(A\). Compare a single
  streaming bit per row at 320 decimal GB/s with
  one year. Also ask whether deleting the entire
  \(x=1\) slice would make an explicit pass plausible
  by counting products of distinct split primes
  in the same range. Distinguish an explicit full
  pass, a draw-specific pass and an implicit sum.
  No finite-support bound on the full population
  alone is to be charged against an algorithm
  operating only on the draw.

Use one low-priority CPU core and deterministic
exact miniatures. Charge all table generation.
No accelerator, cloud, target powers or training.

The miniature ranges have no \(y=z\) tie by a
direct integer-square check. Include \(A=511\),
\(Z=1,\ t_0=1\), \(R=8\) as a separate control
with \(i=4,\ d=73,\ N=47\cdot73^2\).
Here only \(N=2\bmod9\) is required, and
\(A^2-2=2\bmod9\). Check the sign of the
last equality directly before running.
Use three fixed wrapped starts and odd strides
\((0,1),(R-1,3),(R/2,5)\), lengths \(1,R/2,R\),
and the difference of the two adjacent halves
of every length greater than one.

### Correction before the count comparison

The initial setup assertion failed at \(k=4\).
The target rule \(Zt_0=2\bmod9\) assumes
\(3\mid k\). At the other small heights solve
\(A^2-2(Zt_0)^2=2\bmod9\) directly, using the
largest admissible odd \(t_0<18\) for those
heights. This keeps the tie control distinct.
For the all-strict negative control compare
against twice the actual number of sorted triples.

### After the explicit table replay

Test the opposite extreme of granting every
divisibility row on a short modulus without
charging for its acquisition. Fix a class of
the low \(s\le10^7\) index bits, or a sufficiently
long interval in that progression. Require at
least \(2^{73000000}\) positions before any
divisibility tests. Grant every prime through
\(2^b\), \(b=80,10000,1000000\), including exact
divisibility information for every product of
these primes. Compare a Bonferroni lower bound
on the no-hit class with a Selberg upper bound
on all primes in the progression. Use orders
15, 39, 63 and Selberg level \(2^{36000000}\).
Estimate the truncated Euler product by bounding
the expected log of a divisor supported below
\(2^{18000000}\). Charge the missing roots at
divisors of \(A\), and the finite endpoint errors.
Require under 20% conditional primality even at
the last cutoff before retiring this route for
one output sampled uniformly in the no-hit class.
Also allow a fixed collection of \(2^{67}\)
additional integer rows at \(b=80\), replacing
each by one prime divisor above the cutoff if
needed. A heuristic exploiting extra information
inside a tie is outside the bound.

Compare exact small progression counts, root
products, endpoint bounds, divisor-log means,
the truncated sum and the Selberg quadratic form.
Use the seven toy lines, all their even or odd
subsequences and the two fixed levels 16, 64.
Include dropping the endpoint cost as a negative
control. No new training or target powers.

### Refinement after the first progression bound

The first estimate of .111407 at one million bits
cannot price ten full attempts. Try to bring it below
.05 using the [ideal-weight argument](quadratic_line_cells.md).
Replace the Markov bound on truncated mass by the odd
quadratic coefficients \(1_{\rm odd}*\chi_8\) through
the full Selberg level. Delete all inert factors, both
split factors through \(2^{25}\) and one factor at
each divisor of \(A\). Bound the deletion product by
summing logs only through \(2^{20}\), then using the
explicit square-root error and an inverse-square tail.
Compare deletion and collapse on the miniature Selberg
supports with the prime two removed, for both cutoffs.
Charge the annual proof budget under the fastest of
the three declared costs, including one replay.

### Arbitrary progression steps

The .049638 bound for uniform selection in a
dyadic progression leaves less than one percent
relative margin. Extend to **any** ordinary
arithmetic progression of the same minimum length
inside the line. Account for every split prime
dividing the step. Compare the extra Euler cost
with the same prime's avoided roots in the lower
sieve, including the possibility of one instead
of two roots or an identically zero polynomial.
Charge the larger divisors of the step separately.
Use all starts for steps 7, 17 and 23 on the same
miniatures where at least two positions fit.
Compare the expected decrease of the root mass
and exact local product, test full collapse, and
require a counterexample to omitting the step.

## Direct evaluation from the quadratic coefficients

Each permutation class of \(x\le y\le z'\),
\(xyz'=N_i\), contributes 2 after division by
three if strict and 1 if there is a tie. All
three equal is impossible on this line. For
\(q=xy\) admissibility means
\[
 q\mid N_i,\qquad
 d_i\le\left\lfloor\sqrt{(A^2-qy)/2}\right\rfloor .
\]
Enumerate \(q\le\lfloor N_0^{2/3}\rfloor\)
with prime factors at most \(\sqrt{N_0}\),
since \(x,y\le\sqrt{N_0}\). Generate their
divisors alongside the roots, using only split
primes outside the wheel. At a simple root lift
by the inverse derivative. At a singular root
all next digits lift or none do, according to
the constant term. Combine by CRT. The evaluator
uses neither primes nor factors of any candidate
as input. It sieves the potential moduli.

For each \(x\mid q,\ x\le q/x=y\), the inequality
gives an exact endpoint on indices. Each root
of the divisibility test gives one class in this
interval. The [floor difference](quadratic_line_ideal.md)
counts its positions in any wrapped rank prefix,
and a shifted start counts any subinterval.
Use weight 1 if \(x=y\), otherwise 2. If \(y=z'\)
at the endpoint, use two unit rows, one ending
just before the endpoint. For \(q^2<N_{R-1}\)
all pairs are admissible at all positions,
\(y<z'\) is automatic and the total coefficient
is \(\tau(q)\bmod3\). This deletes some rows
even before checking their incidence.

The seven cases gave 13,634 CRT products,
2,087 in this common range with 81 zero
coefficients. Of 36,391 plain rows, 36,065
missed the entire miniature index interval.
Grouping left 33,049 rows. Both versions passed
126 ordinary and 78 signed comparisons in total.
The ungrouped integer answer at each of the 134
labels agreed with enumerating every ordered
factor assignment independently. Giving weight
2 to all triples failed on 134 labels, deleting
the cutoff failed on four and deleting singular
roots failed on two. The planted upper tie was
found. At \(k=6,Z=1\), setup took .01011 CPU
seconds for 15,103 rows, grouped to 13,771.
Both sets of queries together used .04530 CPU
seconds at that size.

**Universal support.** For \(l=2^{116},h=2^{117}\)
there are at least
\[
 C=2\left\lfloor
 \frac{(h-l)/4-(h/\log h+l/\log l)/160}{\log h}
 \right\rfloor-\left\lfloor(2k+1)/116\right\rfloor
\]
split primes in this interval outside \(A\).
This applies the theta estimate separately
in \(1,7\bmod8\), then discards all possible
divisors of \(A\). [Bennett, Martin, O'Bryant and
Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Each such \(q\) has two roots, both present
on the line since \(q<R\), and coefficient 2.
This gives at least 511,723,309,585,795,931,694,839,927,339,887
different nonempty moduli. Just one bit each
at 320 decimal GB/s takes over **6.338 trillion
years**. Taking \(q\) to be products of two
different such primes gives \(\binom C2\) rows
even if all \(x=1\) triples are removed. The
remaining \(x<y\) coefficient is 2, and the
combined one including \(x=1\) is 1 modulo
three. These moduli have four roots, still
below \(R\) with \(q^2<N_{R-1}\). This pass
would require over \(1.62\cdot10^{45}\) years.
The argument prices a universal explicit table.
A direct computation restricted to the selected
draw or an implicit sum could have different
complexity.

## How much signal can short divisor rows retain?

Here the actual primality flags are fixed.
The following bounds use no conjecture on their
density. Pick any ordinary arithmetic progression
of \(H\ge2^{73000000}\) indices inside the new
line. First consider step a power of two. Grant
all prime divisibility tests through \(2^b\).
All primes pass. Any product of these primes,
even with arbitrary exponents, gives the same
divisibility answer at every survivor. Thus
the ordinary sorted count truncated to these
moduli puts every survivor in the same class as
a prime. Every other class consists of composites.
We bound the chance of a uniform guess within
this class. This also allows choosing among
long progressions and mixing their uniform
survivor distributions.

### Lower bound on survivors

For odd \(p>B=2^{25}\) let \(\nu_p\) be 0
at inert primes, 2 at split primes and 1 at
divisors of \(A\). Write \(h(p)=\nu_p/p\).
The sum of \(2/p\) over split primes from
\(B\) to \(2^b\) differs from \(\log(b/25)\)
by at most
\[
 E_b=\frac{12(2.072)}{\sqrt B\log B}
   +\frac1{40}\left(\frac1s-\frac1t+
                   \frac3{2s^2}+\frac1{2t^2}\right),
 \quad s=36\log2,\quad t=b\log2 .
\]
Use only the first term at \(b=36\).
Through \(2^{36}\) the theta error in each of
the two classes is at most \(2.072\sqrt x\).
Above it use \(x/(160\log x)\) per class.
Partial summation with \(1/(x\log x)\) gives
the stated errors, including both endpoints.
[Small range](https://arxiv.org/pdf/1802.00085#page=8) ·
[Large range](https://arxiv.org/pdf/1802.00085#page=5) ·
[Integration details](quadratic_line_external.md)

Let \(X=\log(b/25)+E_b\). The complete
avoidance product is at least
\(\exp(-X/(1-2/B))\). Truncating inclusion
and exclusion at odd order \(j\) gives a
pointwise lower bound. The next symmetric sum
is at most \(X^{j+1}/(j+1)!\), bounding the
difference from the complete product.
At each squarefree modulus count classes
by CRT with at most one position of error
per root. Through order \(j\) the error is
at most \((j+1)2^{(b+1)j}/H<2^{-256}\)
at the declared three choices.

At \(b=80\) allow up to \(2^{67}\) additional
fixed nonunit moduli. If a modulus has a prime
factor above \(2^{80}\), it can hit only where
one such chosen prime hits. At most two roots
per prime cost \(2^{-12}+2^{68}/H\) over all
these moduli. Subtract this even if they only
hit composites the shorter sieve already killed.
The table below uses the resulting lower bound.

### Upper bound on primes

Set \(z=2^{36000000}\), \(g(p)=h(p)/(1-h(p))\),
extended multiplicatively on squarefree products
of active primes. Write \(G_z=\sum_{d\le z}g(d)\).
The [Selberg quadratic form](quadratic_line_cells.md)
has main term \(1/G_z\) and coefficients bounded
by one. Its total endpoint error on this
progression is at most
\[
 \frac{(\sum_{d\le z}\nu(d))^2}H
 \le \frac{z^2(1+\log z)^2}H <2^{-256},
\]
using \(\nu(d)\le\tau(d)\). All prime labels
exceed \(z\).

An initial lower bound on \(G_z\) uses the
product restricted to \(p\le\sqrt z\). After
normalization choose each prime independently
with probability \(h(p)\). The expected log of
the product is bounded by
\[
 s(\log(36/25)+E_{36})+v-s+
 (1/s+1/v+\log(v/s))/40,\quad v=\log\sqrt z,
\]
by the same theta estimates with weight \(1/x\)
above \(2^{36}\). Markov's inequality retains
over .50000062 of the mass through \(z\).
Restore the product using the lower reciprocal
sum, charging .00003714 for the lost roots on
\(A\). The resulting upper density is
\(2.781519\cdot10^{-6}\), too loose at the
largest cutoff for multiple guesses.

**Sharper bound.** With \(\chi=\chi_8\) the
quadratic character of two, form
\[
 I(z)=\sum_{rm\le z,\ r\ {\rm odd}}\chi(m)/(rm).
\]
The coefficient at any integer is nonnegative.
The partial sums of \(\chi\) have absolute value
at most one, so after \(m\le T\) the tail is
at most \(2/T\). All inner sums are positive
by this bound for \(T\ge4\) and direct inspection
below four. Restrict the odd \(r\) to \(r\le z/2^{20}\).
The odd harmonic sum through \(y\) is at least
\(\log(y)/2\) by grouping each odd term with
its following even term. Therefore
\[
 I(z)\ge\left(\frac{\log(1+\sqrt2)}{\sqrt2}
                 -\frac2{2^{20}}\right)
              \frac{\log z-20\log2}{2}
 >7775734.60785 .
\]

The Euler factors are \((1-1/p^2)^{-1}\) at
inert primes and \((1-1/p)^{-2}\) at split
primes. Remove every inert factor, both split
factors through \(B\), and one at each prime
dividing \(A\). Let \(D\) be their product.
For each retained split prime collapse all
positive powers to exponent one. This only
decreases the argument. Its new weight
\((1-1/p)^{-\nu_p}-1\le g(p)\) by Bernoulli's
inequality. Extending each removed factor to
its infinite sum can only increase the bound,
so \(I(z)\le D G_z\).

At \(p<64\) the replay uses interval logs.
Up to \(J=2^{20}\), round the split log bound
\(2/p+1/(p(p-1))\) and the inert bound
\(1/(p^2-1)\) upwards on a \(2^{-48}\) grid.
For the rest of the inert factors charge
\(2/J\) in log. For split primes between \(J\)
and \(B\) use
\((\log(25/20)+12(2.072)/(\sqrt J\log J))/(1-1/J)\).
Add \(.00003714/(1-1/B)\) for \(A\).
This gives \(D<9.63661294\) and prime density
at most \(1.239318653\cdot10^{-6}\).
An independent prime-researcher Eratosthenes
sieve counted 82,024 odd primes through \(J\)
and reproduced the rounded numerator
333,609,158,022,713 and ten-attempt result.

### Any ordinary step

For step \(d\) take its absolute value.
It is at most \(2^{10388608}\) by the required
length and range of indices. If an odd prime
of \(d\) divides one label, it divides them all
and all are composite since \(d<\min N_i\).
Otherwise delete those prime tests. For the
step primes in \((B,2^b]\) put
\[
 M=\exp\left(\sum_{p\mid d,\ B<p\le2^b}
         \frac{\nu_p/p}{1-2/B}\right).
\]
Subtract their mass from \(X\) in the survival
proof. This multiplies the conservative exponential
lower term by \(M\), so the lower bound including
subtractive errors improves by at least \(M\).
The extra factors removed in the ideal argument
cost at most \(M\), which cancels. Above \(2^b\)
the additional log charge is at most
\(2(10388608)/(b(2^b-1))\) by the step's bit
length. This is included in the last column.

| Sieve exponent \(b\) | Odd order | Survival floor on a nonconstant class | First one-guess ceiling, dyadic step | Sharper one-guess ceiling | Ten attempts, any step |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 15 | .31198625 | .000008916 | .000003973 | .000039724 |
| 10,000 | 39 | .002496735 | .00111407 | .000496376 | .00496376 |
| 1,000,000 | 63 | .00002496726 | .11140663 | .04963775 | **.49637749** |

Even free acquisition of the indicated whole
sieve leaves the last uniform guessing strategy
below 50%. The fastest [declared proof price](quadratic_line_cubes.md)
permits ten full attempted paths plus one replay
within the 290 days after reserves. The table
uses a union bound, so even independent trials
are unnecessary. Each attempt must have the
specified marginal distribution or obey the same
conditional uniform rule on a fresh progression.
This conclusion is specific to the full-test
price and sampling class. A predictor within
the surviving class, shorter progressions or
an implicit arithmetic count can escape it.

## Replay and decisions

Run [quadratic_line_triple_sum.py](quadratic_line_triple_sum.py)
with the [one-thread command](quadratic_line_supply.md).
All 28 local-product, log-moment, Selberg form
and ideal deletion controls passed. Omitting
the endpoint term understated the square sum
14 times. The 87 nonunit-step tests included
13 constant hits and 74 constant misses.
Ignoring the step violated the ordinary root
error allowance 14 times.

The final M4 run used .50 CPU seconds, .51 wall
seconds and 66,125,824 bytes peak RSS. Earlier
complete passes used .57, .48 and .54 CPU seconds
and the failed initial setup used .35. No target
powers, GPU, Colab or prediction holdouts. Retire
the universal sorted-row pass and uniform guessing
after this truncated screen. The open problem is
an implicit evaluator whose cost depends on the
draw or on the binary lengths of its coefficients.
