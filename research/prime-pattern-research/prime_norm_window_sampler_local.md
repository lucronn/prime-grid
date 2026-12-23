# Selection from forty complete strike lists

## Result

Assume Dirichlet GRH for the progression counts. For the
[cubic sampler](prime_norm_window_sampler_cubic.md), a selector
may read **every** strike through \(2^{32}\) on 40 adaptively
chosen rows, including repeat hits, simultaneous hits and misses.
Allow the seven coefficients other than \(a_0\) for free, plus
the side information described below. On a fresh draw, a list
of at most three guesses has probability below
\(5.15234950\cdot10^{-7}\) of including a prime. The comparison
is against the actual distribution of the input.

More precisely, fix any target slot \(t\), even outside the
observed rows. Write \(E_t\) for its primality and \(F\) for
any event computed from the allowed observations. Conditional
on the seven other coefficients, independent training and
independent coins, the result is
\[
 \Pr(E_t\cap F)\le c_B\Pr(F)+2^{-258}.                         \tag{1}
\]
The coefficient for 40 rows satisfies \(c_B<1.717449831898\cdot10^{-7}\).
It exceeds the fixed-slot rate conditional on survival through
\(2^{32}\) by a factor of at most \(1.000003741\). The additive
term in (1) matters for conditioning on extremely rare events.

Apply (1) to the event that each named slot appears in the
list. For expected list size \(L\), the probability of any
prime is at most \(Lc_B+2^{-234}\), since there are fewer than
\(2^{24}\) positions. This applies also to the all-failure
branch of a procedure receiving only a prime or composite bit
per guess. Any success appears in that branch's list.
A 50% chance requires \(L\ge2{,}911{,}294\) for the 40-row
parameters. A fresh source of information during a proof
attempt requires its own analysis.

## Information available before ranking

Use the [base progression](prime_norm_window_sampler_bulk.md)
with \(H=332192840,\ W=2^{20}\), wheel modulus \(m\) supported
on all primes through \(W\), \(V=\varphi(m)/m\), offset \(o\),
\(U=2^{219000000}-3\) and \(a=a_0\) uniform in \([0,U)\).
All 300 starts are \(x_j=(a+b_j)\bmod U\) with known shifts
\(b_j\), and all slopes \(y_j\) are known. Cut at their wrap
points. The first start is \(a\) itself, so there are at most
300 intervals. Inside one interval each slot is
\[
 n_{ji}=o+m(x_j+i y_j)=A_{ji}+ma,\qquad 0\le i<32767.
\]
The calculation uses the exact uniform box. Charging early
aborts as failures preserves the upper bound for the cubic
pilot's raw tapes because the accepted tapes lie in the box.

* Grant the interval and \(a\bmod Q_0\), where
  \(Q_0=\prod_{W<p\le P}p\) and \(P=2^{22}\). This already
  reveals every strike at these primes on **all** rows.
  The [quotient count](prime_norm_window_sampler_cubic.py)
  gives \(\log_2 Q_0\le22(295947-82025)=4706284=:b\).
* Within each such answer allow a partition into at most
  \(2^B\) cells of the form \(a\in I,\ a\equiv u\bmod Q\),
  with \(I\) an integer interval, \(Q_0\mid Q\) and
  \(Q/Q_0\le2^B\). This includes a high prefix and a low
  suffix of the seed together with arbitrary multiplicative
  characters of any labels whose common modulus fits the
  remaining budget. For example \(f\) prefix bits and a
  residue modulo \(q\) fit for \(2^f q\le2^B\). All
  deterministic functions of these data are allowed.
* Within each cell a catalogue of at most \(2^{300}\)
  possible sets of observations is available. Each specifies
  at most \(s=32767g\) slots at each prime \(P<p\le Z=2^{32}\).
  The slots can differ by prime. Queries can be adaptive if
  every completed path stays within one catalogue entry.
  In particular, every subset of up to \(g\) rows fits in
  this catalogue. The rule must use only the granted data
  and the replies already obtained to choose further queries.
  Extend the rule to all possible replies within this budget.

The following alternatives share the same proof. Each bound
in the last column rounds up. \(M\) bounds the expected number
of primes producing a strike in a given entry under the
comparison law, and \(h\) is the cutoff in the proof.

| Rows \(g\) | Extra bits \(B\) | \(M\) | \(h\) | \(10^7c_B\) upper |
|---:|---:|---:|---:|---:|
| 1 | 46,500,000 | 12,382 | 16,000 | 1.71802475 |
| 10 | 35,500,000 | 123,814 | 134,000 | 1.71788726 |
| 20 | 24,000,000 | 247,628 | 262,000 | 1.71774352 |
| 30 | 12,000,000 | 371,442 | 389,000 | 1.71759355 |
| 40 | 500,000 | 495,256 | 515,000 | 1.71744984 |

## Progression comparison

Fix one cell \(C=(I,u,Q)\). For \(p\mid Q\) the replies
are known. At every remaining prime, all labels have the
same invertible step \(m\bmod p\). Observing the complete
list of struck slots therefore reveals one of at most \(s\)
residues of \(a\), or a blank. Distinct slots with the same
root merely enlarge that strike list.

In the reference law \(\Pr_0\), draw the cell with its actual
probability, then use independent uniform residues of \(a\)
at the remaining primes, shared across the rows. For any
specific assignment on a subset of primes of product \(d\),
the unconditioned count inside \(C\) differs from \(|C|/d\)
by at most one. Here \(|C|\) counts the integers in the cell.

For the prime comparison, omit the one residue that would
hit \(t\) at each remaining prime. Use independent uniform
residues on the \(p-1\) options. A cell forcing a nonunit
target modulo \(mQ\) has zero prime contribution. In a
permitted cell, for each permitted assignment the prime
count equals
\[
 \frac{1}{VQ}
 \int_I\frac{dx}{\log(A_t+mx)}
 \prod_{\substack{p\mid Q\\p\nmid m}}(1-1/p)^{-1}
 \prod_{p\mid d}(p-1)^{-1}
 \quad\text{within }2^{H/2+30}.                               \tag{2}
\]
The interval in this integral uses the integer endpoints
of the half-open cell interval. They correspond to composite
or prime labels at which the two inclusive prime-count
endpoints may need a correction of at most two. The
[explicit cyclotomic bound](quadratic_line_radius_strip_grh.md)
has ample room for this correction. In detail
\(\log_2 m<113000000\) and
\(\log_2(mQd)<113000000+b+B+3\cdot32h<H\). The two integral
endpoints lie between \(2^{H-34}\) and \(2^H\) by the base
progression size bounds, including the extra endpoint one
step beyond the last slot. Equation (2) follows by using
\(\varphi(mQd)\) in the progression estimate. After division
by \(U\) the absolute error is below \(2^{-52903549}\).
The common integral remains intact until the signed
polynomials below have been evaluated.

Relative to the uniform residue law, excluding a single
residue costs a factor at most \(p/(p-1)\). Combining this
with the product in (2) charges each prime \(W<p\le Z\)
once. Every extra prime of \(Q\) above \(Z\) charges at
most \(1/(Z-1)\) in the natural logarithm, with at most
\(B/32\) such primes. Put
\[
 A=\prod_{W<p\le Z}(1-1/p),\qquad \eta=2^{-560},\qquad
 c_B=\frac{\exp(B/(32(Z-1)))}{(1-\eta)VA(H-34)\log 2}.       \tag{3}
\]
For the numerical ceiling use the
[Rosser–Schoenfeld bound](quadratic_line_radius_strip_square_budget.md)
\(1/(VA)\le e^\gamma(\log Z+1/(2\log Z))\).

## A positive upper bound for every blank list

In either independent law, for a given catalogue entry let
\(I_p\) indicate any hit at \(p\) and let \(r_p\) be its
probability. In the prime law discard the forbidden residue
when forming these indicators. With \(l=\log P,\ z=\log Z\),
\[
 r_p\le s/P<1,\qquad
 \sum r_p\le s(1+1/P)\log\frac{z+1/(2z)}{l-1/(2l)}\le M .
\]
This uses \(1/(p-1)\le(1+1/P)/p\) and the same product
estimate at both endpoints. The estimates hold on every
subset of the remaining primes.

Write \(T=\sum I_p\). For \(v=h/M-1\) we have \(0<v<1\).
The polynomial
\[
 (1+v)^{-h}\sum_{k=0}^h v^k\binom Tk
\]
majorizes \([T\ge h]\) pointwise. Its independent mean is
at most \(\exp(h-M-h\log(h/M))<\eta\) for every row of the
table. This also bounds the actual large-hit probability
after adding the endpoint cost below.

For a complete transcript with at most \(h\) positive primes,
enforce each recorded residue by its exact indicator. On the
remaining primes the requested pattern is all blanks. Set
\[
 D=\sum_{|J|\le h}\prod_{p\in J}\frac{r_p}{1-r_p},\qquad
 R=\sum_{|J|\le h}\prod_{p\in J}\frac{r_p-I_p}{1-r_p}.
\]
The square \((R/D)^2\) equals one on all blanks and is
nonnegative elsewhere. Each nonconstant factor in \(R\)
is centered, with second moment \(r_p/(1-r_p)\).
Independence kills all cross terms, so \(\mathbb E R^2=D\).
Also \(D\prod(1-r_p)=\Pr(T\le h)\) on these remaining primes.
Consequently the majorant costs a factor at most
\(1/(1-\eta)\) relative to the exact blank probability. Its
degree is at most \(2h\). This accounts for the factor in
(3) while preserving every positive strike identity.

## Error accounting and adaptive selection

Let \(N=203280221=\pi(2^{32})\) and
\(J(x)=(eNx/h)^h\). The sum
\(\sum_{k\le h}\binom Nk x^k\) is at most \(J(x)\) for
\(Nx\ge h\), by evaluating the generating function at
\(h/(Nx)\). There are at most \(J(s)\) typical labelled
positive lists. Expanding a single centered factor into a
constant and individual residue indicators costs at most
\[
 (r_p+s)/(1-r_p)\le cs,\qquad c=(P+1)/(P-s)
\]
in absolute coefficient sum. Thus the full typical charge
is at most \(J(s)J(cs)^2\) per catalogue entry. Duplicate
prime assignments either collapse or are incompatible.
The tail polynomial alone costs at most \(J(s)\).
All prime products in (2) have at most \(3h\) distinct
primes. The replay checks
\[
 b+B+9+300+24+\log_2(J(s)J(cs)^2)<52903549-100000 .
\]
This pays for the side cells, catalogue, even a sum over
all target slots, and all signed endpoint errors. In the
prime main term replacing \(|I|/(UQ)\) by \(\Pr(C)\)
costs at most \(1/U\) per cell before the density multiplier.
The summed cost is below \(2^{-100000000}\).

For an adaptive path, fix a deterministic covering
catalogue entry using the queries actually made. Reveal
any extra answers in that entry after the path ends.
Given the complete answers one can replay the path and
check its assigned entry, stopping at the first outside
query if the entry fails. The corresponding events are
disjoint under the common reference law. Thus the main
term is summed once. The large-hit exception can be
charged across the entire catalogue by a union bound
of \(2^{300}\eta=2^{-260}\), plus endpoint errors.

For an arbitrary output event \(F\), this proves
\[
 \Pr(F)\le\Pr_0(F)/(1-\eta)+2^{-259},\qquad
 \Pr(F\cap E_t)\le c_B\Pr_0(F)+2^{-259}.
\]
Apply the first inequality to the complement of \(F\),
then substitute into the second to obtain (1). This
step allows the other inputs to be frozen separately
for each target whenever it has its own independent
uniform intercept.

For the comparison with one fixed surviving slot,
the progression lower bound gives prime probability
at least \(1/(VH\log 2)-300\cdot2^{-52903549}\).
The survival probability is within \(2^{-1000}\) of
\(A\) by the [occupancy argument](prime_norm_window_sampler_occupancy.md).
Indeed the start at a fixed row is uniform modulo \(U\)
at any fixed slope. The two Bonferroni orders 199 and
200 cost at most \(2^{-200}/200!+2^{6400}/U\) since
\(-\log A<1/2\). A prime always survives. Dividing
(3) by the resulting conditional rate gives at most
\[
 \frac{H\exp(B/(32(Z-1)))}{(H-34)(1-\eta)}(1+2^{-100}),
\]
which is below \(1.000003741\) at \(B=500000\).

## Replay

The [replay](prime_norm_window_sampler_local.py) uses 192-bit
interval arithmetic. It checks 384 exact kernel and tail
cases and enumerates 6,006 residue words on miniature
cubics. The 1,056 adaptive leaves gave the same counts
by direct enumeration and by multiplying permitted
residue counts, including the selected target exclusion.
There were 486 words with repeat hits on a first-row
slot and 858 with multiple hits at one prime in a row.
Three low-priority offline M4 runs, including a display
conversion failure, used 1.45 CPU seconds, 1.52 summed
wall seconds and 72,712,192 bytes peak RSS. The controls
used no target labels, predictive holdouts, GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_local.py
~~~
