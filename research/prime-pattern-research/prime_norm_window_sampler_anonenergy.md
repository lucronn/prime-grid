# Fourier weight of an anonymous occupancy bitmap

In the independent-residue reference process of the
[third-band question](prime_norm_window_sampler_afterhit.md),
removing the identity of each first strike retains **at least
79.8%** of the mean log frequency weight of the exact record
indicators. This holds for arbitrary fixed collisions among
addresses. With seven million addresses and at most 1% loss of
distinct roots in the weighted sense below, **less than 2.61%**
of the normalized squared spectrum fits below 2.54 million bits.

If every symbol strikes at most 2,304 addresses, the same 1%
loss assumption gives a stronger bound for **every \(n\ge7000000\)**.
The fraction below 2.54 million bits is then less than \(e^{-771}\),
even allowing arbitrary phases. Direct record-by-record upper
squares with that support budget have total squared norm cost
above \(e^{771}\). This limits one transfer method. The actual
finite intercept, the probability of a prime given a record and
the cost of generating the record remain separate questions.

## Resampling formula

Fix the earlier history and its \(n\) active addresses. At each
prime \(P=2^{32}<p\le2^{40}\) take an independent uniform
symbol \(U_p\bmod p\). Each address is struck at one prescribed
symbol of this coordinate, allowing multiple addresses at a
symbol. Let \(F\) report the first striking prime or blank for
every address. Let \(O\) report just the hit flags.

For either record \(Y\) write \(f=e_Y\), a unit vector indexed
by records. Decompose \(f\) into product Fourier components.
Give a set \(S\) of nonconstant coordinates probability equal
to the total squared coefficient norm at that support. The
probabilities sum to one. Equivalently sample an output \(y\)
with its true probability and take the normalized squared
spectrum of its indicator. Define \(t_p=\log_2p\) and
\(W_Y=\sum_{p\in S}t_p\), the log of the reduced denominator.

Let \(E_p\) average the \(p\)-coordinate, and write \(U^{(p)}\)
for independent replacement of that symbol. Orthogonality gives
\[
 \Pr_Y(p\in S)=\|(I-E_p)f\|_2^2
 =\tfrac12 E\|e_{Y(U)}-e_{Y(U^{(p)})}\|^2
 =\Pr(Y(U)\ne Y(U^{(p)})).
\]
An anonymous change implies a first-strike change. When the
first-strike record changes, at least one address surviving all
earlier symbols switches between a hit and a miss at \(p\).
Choose one such address from those earlier symbols and the two
values at \(p\). Its chance of surviving all later symbols is
\(\prod_{q>p}(1-1/q)\), independently of this choice. Hence
\[
 A\,E W_F\le E W_O\le E W_F,\qquad
 A=\prod_{P<p\le2^{40}}(1-1/p).
\]
This compares averages over output records. For example, an
early first hit makes subsequent symbols irrelevant at that
address on that labeled record. Its anonymous hit flag can
still depend on all of them.

## Lost roots and the mean

Let \(\nu_p\) count the distinct assigned symbols. Set
\[
 T=\sum_p t_p/p,\qquad
 \eta=\frac1{nT}\sum_p(t_p/p)(n-\nu_p).
\]
With all other symbols fixed, let \(l\) count classes at \(p\)
containing some address missed by all those other symbols.
Those \(l\) classes give \(l\) different nonempty increments
of the bitmap. All remaining symbols add nothing. Thus
\[
 \Pr_O(p\in S)=E[2l/p-l(l+1)/p^2].
\]
Taking one representative per class gives \(El\ge\nu_p A\).
Since \(l\le n\), with \(\mu=E W_O\) we have
\[
 \mu\ge 2nAT\,c,\qquad c=(1-\eta)(1-(n+1)/(2P)).
\]
When all roots are distinct at every coordinate, summing
individual toggles and subtracting two-address coincidences
gives the exact formula
\[
 \Pr_O(p\in S)=2nA/p-\frac{n(n-1)}{p^2}
                      \prod_{q\ne p}(1-2/q).
\]

## Bounded multiplicity and upper squares with arbitrary phases

Take \(n\ge7000000\), \(\eta\le.01\), and suppose each symbol
at each prime strikes at most 2,304 addresses. This cap applies
to 768 cubic segments with at most three strikes each. A cubic
that is constant modulo a given prime requires separate handling.
These are hypotheses on the fixed active grid in the reference
experiment.

Let \(T_s\) keep each symbol independently with probability
\(\exp(-s t_p)\), replacing the others independently to give
\(U'\). For the projection \(P_B\) onto supports of weight at
most \(B\), every vector field \(f\) satisfies
\[
 \|P_B f\|_2^2\le e^{sB}\langle f,T_s f\rangle .
\]
Indeed a component of weight \(w\) has eigenvalue \(e^{-sw}\).
For each bitmap \(y\) let \(f_y\) be any vector field supported
on \(O=y\) with pointwise norm at most one. By the nonnegative
noise kernel,
\[
 \sum_y\|P_B f_y\|_2^2\le e^{sB}
      \Pr(O(U)=O(U')) .                                      \tag{1}
\]
The right side needs only a bound on the probability that all
initially blank addresses stay blank.

Let \(J\) count initial blanks and \(X_p\) the total number
struck at prime \(p\), including repeated strikes. The \(X_p\)
are independent, bounded by 2,304 and satisfy \(EX_p=n/p\).
The event \(J<n/4\) requires \(\sum X_p>3n/4\).
Using the chord for the exponential at scale \(1/2304\),
the upper bound \(T<8.09\) below and \(e-1<1.72\), we get
\[
 \Pr(J<n/4)\le
 \exp\{(1.72\cdot8.09/32-.75)n/2304\}<e^{-957}.
\]

Condition on \(U\) with \(J\ge n/4\). At \(p\), the \(J\)
blanks occupy \(l_p\ge J-(n-\nu_p)\) different symbols.
Keeping the original value preserves these blanks, while
replacement misses all of them with probability \(1-l_p/p\).
Consequently the conditional chance of preserving all blanks
is at most
\[
 \prod_p(1-(1-e^{-s t_p})l_p/p)
 \le \exp\{-(s-20s^2)n(.25-\eta)T\}< e^{-955}
\]
at \(s=.000072\), since \(1-e^{-s t}\ge t(s-20s^2)\)
for \(0\le t\le40\). The two exponents increase in magnitude
linearly in \(n\). At \(B=2540000\) the multiplier in (1)
is \(e^{182.88}\), proving the \(e^{-771}\) bound.

Suppose a family of vector-valued sums \(g_y=P_B g_y\)
satisfies \(\|g_y(U)\|^2\ge1\) whenever \(O(U)=y\).
Taking \(f_y=1_{\{O=y\}}g_y/\|g_y\|\) on that cell and zero
elsewhere, Cauchy–Schwarz yields
\[
 1\le\sum_y\langle P_B f_y,g_y\rangle
   \le\left(e^{-771}\sum_y\|g_y\|_2^2\right)^{1/2}.
\]
This includes several squared amplitudes for each record.
Covering only records or subsets of total probability \(a\)
gives the lower bound \(a^2e^{771}\) on total norm cost.
For pooled decisions the output cells change and the
agreement probability must be recomputed.

## A second moment allowing collisions

For distinct \(p,q\), the joint support probability is
\(\|(I-E_p)(I-E_q)f\|_2^2\). In this expression replace \(f\)
by the mixed difference
\(f_{11}-f_{10}-f_{01}+f_{00}\), where zero ignores that
coordinate. All subtracted terms disappear upon centering.
The uncentered squared norm is therefore an upper bound.

Consider the addresses surviving all other symbols. On this
set let \(I,J\) be the subsets struck at \(p,q\). The four
records use increments \(I\cup J,I,J,\varnothing\).
If either set is empty the difference vanishes. If both are
the same singleton its squared norm is two. In every other
case the squared norm is at most four. Thus charge four for
every ordered pair of distinct addresses in \(I\times J\)
and two for a repeated address.

For distinct \(i,j\), write
\[
 x_{ij}=\sum_{r:\ i,j\text{ share a symbol at }r}
                 -\ln(1-1/r).
\]
Their joint survival outside \(p,q\) is at most
\(a^2\exp(x_{ij})\) where \(a=A/((1-1/p)(1-1/q))\).
This uses \(1-2/r\le(1-1/r)^2\) at distinct symbols. Since
\(0\le x_{ij}\le-\ln A\), use \(\exp(x_{ij})\le1+x_{ij}/A\).
For a repeated address \(2a\le4a^2\) when \(A\ge1/2\).
At a coordinate \(r\), classes of sizes \(h\) contain at most
\(\sum h(h-1)\le n(n-\nu_r)\) ordered unequal pairs. Hence
\[
 \sum_{i\ne j}x_{ij}\le n\sum_r\frac{n-\nu_r}{r-1}
 \le\frac{n^2T\eta}{32(1-1/P)}.
\]
Each specified pair uses the two selected symbols with
probability \(1/(pq)\). Summing the joint bound with weights
\(t_p t_q\), and using \(t_p^2\le40t_p\) on the diagonal, gives
\[
 \frac{\mathrm{Var}(W_O)}{\mu^2}\le
 R=\frac{1+T\eta/(32 A(1-1/P))}{(1-1/P)^4 c^2}-1+\frac{40}{\mu}.
\]
For \(B<\mu\), Cantelli bounds the fraction at \(W_O\le B\)
by \(R/(R+(1-B/\mu)^2)\).

## Numerical checks

The [product estimates](quadratic_line_radius_strip_square_budget.md)
give \(A>.798\) and \(7.91<T<8.09\). Indeed on \(32\le t\le40\)
the cumulative sum of \(-\ln(1-1/p)\) through \(2^t\) differs
from \(\gamma+\ln(t\ln2)\) by at most
\(\delta=1/(2(32\ln2)^2-1)\). Partial summation with weight
\(t\) and replacing each log by \(1/p\) costs at most
\(80\delta+40/P<.09\). For \(n=7000000\) and \(B=2540000\)
the [rational replay](prime_norm_window_sampler_anonenergy.py)
gives these conservative bounds.

| Weighted lost fraction at most | Mean bits above | Fraction below budget at most |
| ---: | ---: | ---: |
| 0 | 88,298,506 | .00173 |
| .001 | 88,210,207 | .00418 |
| .01 | 87,415,521 | .02605 |

The second-moment table allows arbitrary hit multiplicity.
The reference calculation assumes the indicated loss. No
measurement of this parameter on the physical grid enters.
For a separate exact check use three addresses and three
independent symbols with sizes 5, 7 and 11. Try all 125
combinations of the five possible address partitions. For
each record type recover the spectrum by Möbius inversion of
the squared conditional means on all eight subsets. The
anonymous mean cost divided by the labeled cost ranged from
.84853 to .98183. Anonymization strictly reduced 244 of 375
coordinate weights. Applying the distinct-root equality
irrespective of collisions failed in 372 cases. On three
templates the complete two-copy noise calculation at retention
\(1/p\) agreed with the exact spectrum. Alternating signs
verified the phase comparison on all three templates.

Two low-priority runs took .65 CPU seconds, .69 summed wall
seconds and 16,842,752 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_sampler_anonenergy.py
~~~
