# Which boundary weights keep the joined answer on a unary series?

## Protocol before checking · December 21, 2026

Use the [universal join](gfn_theta_join.md#exact-contraction-at-the-required-cost)
with \(N=1,\ A=2^r,\ V=\Delta^{A/2},\ R=WV=D L_r\).
Consider fixed coefficients on the joining states C. Seek
a weight that preserves cancellation while giving several
new tags on the single signed series \(\Theta_A\). The
previous controls showed that simply matching C modulo
four to the signed argument fails.

* Use the prime-researcher's coordinate
  \(u=z(R/z^{A-1})^{1/(A-1)}\). For \(t=\nu_2(C)\)
  predict that **all** exponents of \(H_C\) in this
  coordinate agree with
  \((A-1)C+[t>0]2^{r+t}\bmod2^{r+t+1}\).
  Require a failure in z itself. Use \(r=2,\ldots,6\)
  and all C visible through \(2A^2-3A\). Compute a
  truncated inverse coordinate independently by series
  operations and check the actual transformed coefficients,
  including the unchanged logarithmic differential.
* At the same precision predict that the only positive C
  weights leaving support solely on \(Ak^2+k\) are those
  depending on \(\nu_2(C)\), with no constraint on
  invisible terms. Initially seek precision \(A(A-1)\).
  Use the forced first child bound to extend through
  \(2A^2-3A\). Check exact binary ranks of the full
  matrix and the matrix with all unary rows removed at
  both cutoffs. Require independent leading indices in
  the full matrix, the predicted dimensions and actual
  sums for each valuation class. For small cases with
  at most 16 visible columns, check every weight.
  Test the first term beyond the second cutoff and
  require the first additional high C to be visible there.
* Check the supply that meets the precision bound for
  \(j=55532140\) using only the known endpoints on D
  and a certified power comparison. Give a rigorous upper
  bound on unclassified rows from their interval size.
  Require enough remaining rows for the 4,141,863 quota.
  Keep the cost of the actual requested coefficient.
  This is a test of series identities and restricted
  linear maps. No physical primality outcome is used.

### Extension before replay

The auditor's sharper child bound excludes \(C\ge2A\)
through \(2A^2+A\). The higher values \(A\le C<2A\)
can first enter at \(2A^2-3A+1\). Their possible
leading exponents on the unary support would force
an odd square in \([2A-3,2A]\), impossible modulo eight.
Add precision \(2A^2+A\) on all five panels and retain
the term at the first new boundary as a positive control.
For the supply choose the largest integer D certified
to satisfy \((2^{48}D)^{2^{22}}<2^{333192837}\)
and check the neighboring integer too by interval
squaring. Then the new precision covers M. Count the
possible missed rows by integer diameter alone.

## An exact coordinate for separating C

Take the [joined series](gfn_theta_join.md#exact-contraction-at-the-required-cost)
with \(A=2^r,\ r\ge2\) and the universal tail \(N=1\).
Write \(H_C=W^C Q_C(V)\) with \(V=\Delta^{A/2}\),
\(W=L_{r-1}/(1+L_{r-1})\). Let
\[
 R=WV=D L_r,\qquad
 u=z\left(R/z^{A-1}\right)^{1/(A-1)}.
\]
The [level recursion](gfn_theta_tower.md#a-recursion-at-every-level)
identifies R with one odd Lambert block. It starts at
\(z^{A-1}\) and has only odd exponents. Hence the odd
unit root exists uniquely, u starts with z and has only
odd powers, and \(du/u=dz/z\) in characteristic two.
The inverse \(z(u)\) is odd too, by inverting
\(u=z\,f(z^2)\) recursively.

The prime-researcher supplied the following separation
rule. For positive C of valuation t, all exponents of
\(H_C\) in the **u coordinate** have residue
\[
       (A-1)C+[t>0]2^{r+t}\pmod{2^{r+t+1}} .
\]
Indeed \(H_C=R^C\sum_{c'}Q_{c'}(V)^4\), summing over
permitted children. If C is odd the second factor uses
only multiples of \(2^{r+1}\). Otherwise the child has
valuation \(t-1\), and all its costs have that valuation
by the [walk rule](gfn_theta_walk.md#one-shared-evaluation-for-the-circle-bins)
with the universal mask. After scaling by \(A/2\) in V
and taking the fourth power, every exponent has valuation
\(r+t\). Exact valuations persist under composition with
an odd series. The factor \(R^C\) is simply \(u^{(A-1)C}\).
At \(t>0\) the displayed class also equals
\(-C\bmod 2^{r+t+1}\). This proves the rule, which in
particular fixes the residue of the leading order in z
because reversion preserves the leading order.

## Classification of weights through a finite degree

For any cutoff \(L\le2A^2+A\), call a positive C visible
when \(H_C\) has a nonzero term of degree at most L.
Over any constant field of characteristic two, the series
\[
                       \sum_C a_C H_C
\]
has support only at \(Ak^2+k\) through L **if and only if**
the weights on visible positive C are constant within
each valuation class. The constant weight at C equal to
zero and every invisible weight are free. If the same
infinite sequence of weights must work at an unbounded
sequence of A with \(L=2A^2+A\), the rule holds for all
positive C.

### Leading orders

Let \(h_C\) be the order of \(H_C\). The maximal-cost
walk from C is unique. Writing \(C=\sum_{i\in I}2^i\)
gives its cost
\[
 S(C)=\sum_{\ell\ge0}4^\ell\lfloor C/2^\ell\rfloor
     =2\sum_{i\in I}4^i-C\ \le\ 2C^2-C,
\]
strictly for more than one set bit. In particular the
polynomial \(Q_C\) is nonzero. As V has positive order,
\[
 (A-1)C\le h_C\le(A/2-1)C+(A/2)S(C)\le AC^2-C .
\]
At \(C=2^t\) there is just one path and equality holds
on the right. At every C of this valuation all paths
start at least as high, term by term through t halvings.
Thus a visible valuation class contains its power of two.

For \(P\le C<2P\) with P a power of two, every allowed
s is a subset of C excluding its highest bit. The child
is at least \(P-\lceil C/2\rceil\). The cost at C is
at least C plus four times this child. Consequently
\[
           h_C\ge2AP-C-A[C\ {\rm odd}].
\]
For \(P=2A\) this is at least \(4A^2-5A+1>2A^2+A\).
Still larger C are excluded by \((A-1)C\). Thus every
visible C is below \(2A\), and all its leading orders
are distinct. Indeed the valuation of \(h_C\) is t,
and the coordinate rule then distinguishes C modulo
\(2^{r+t+1}\).

If \(h_C=Ak^2+k\), k has valuation t and the same
rule forces \(k\equiv-C\bmod2^{r+t+1}\). For odd C
use \(Ak^2\equiv A\bmod2A\), and for even C this
quadratic part vanishes modulo \(2^{r+t+1}\). Also
\(|k|<A\) at the stated cutoff. For \(C<A\) this forces
\(k=-C\), which is possible only for a single set bit
by the strict upper bound. For \(A\le C<2A\), only
odd C and \(k=2A-C>0\) can work. The lower bound with
\(P=A\) gives
\(2A^2-3A+1\le Ak^2+k\le2A^2+A\), hence
\(2A-3\le k^2\le2A\), impossible since an odd square
is one modulo eight and \(8\mid 2A\).

### From leading orders to all weights

The [valuation-class identity](gfn_theta_join.md#exact-contraction-at-the-required-cost)
provides the proposed sufficient weights, including every
individual class. Subtract the constant term and, for
each visible class t, subtract the whole class sum times
\(a_{2^t}\). Any remaining nonzero visible weight would
have a uniquely smallest leading order outside the unary
support, a contradiction. For unbounded A each fixed C
eventually becomes visible by \(h_C\le AC^2-C\).
This proves necessity. The argument allows arbitrary
weights in a constant extension and signed k. It concerns
preserving an entire restricted series through L. A
calculation for a single known coefficient could use
additional cancellations at all other degrees.

## Physical precision and checks

Take the original upper term \(j=55532140,\ r=2j-2=111064278\)
before [tightening the pool](gfn_theta_family.md#cubes-and-the-improved-shift-48-clip).
For \(X=(2^{48}D)^{2^{21}}\), \(M=X^2/(4A)\) is below
\(2A^2\) whenever \(X^2<2^{333192837}\). The auxiliary
terms are universal by the [size test](gfn_theta_join.md#when-the-same-auxiliary-series-serve-every-candidate).
Directed interval squaring shows the largest D satisfying
this last power bound is 2,911,999,101. The upper endpoint
of the [measured supply](gfn_clipped.md#supply-and-independent-checks)
is 2,911,999,925. At most 275 integers in that gap are
coprime to six. Thus at least **6,151,229** of the measured
survivors meet the precision condition, including the
required ascending prefix of 4,141,863.

One more step gives a guarantee for **all** rows for the
unary factor at that step. At \(r'=111064279,\ A'=2^{r'}\),
\(3r'+2=333192839\), hence \(M'=X^2/(4A')<(A')^2\).
The prefactor has now changed to
\(\Delta J_{r'-1}\) by the
[paired identity](gfn_theta_product.md#cancelling-the-denominator-in-the-paired-query).
The classification is for the joined unary part before
multiplying by this prefactor. The theorem leaves the
cost of extracting a single coefficient of the product open.

The [replay](gfn_theta_weights.py) uses signed square
series for the columns and the separate Lambert block for
the coordinate. It reverts u by fixed point iteration,
checks the composition and tests the exponent classes in
the transformed columns. The inverse update doubles
precision since the relevant unit has only even powers.
The supply comparison uses lower and upper integer
mantissas, rounding outward at every squaring.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_weights.py
~~~

All 15 rank panels matched at three cutoffs. At full
precision for \(A=4,8,16,32,64\) the visible counts
were 6, 13, 23, 41, 75 and the permitted dimensions were
2, 3, 3, 4, 4. The 158 full columns gave 1,012 transformed
marks, with 47,813 violations when using the same residue
test in the original coordinate. Exhaustive control over
25,260 small masks agreed. At each A the first extra
column \(C=2A-1\) appeared at \(2A^2-3A+1\) as predicted.
The prime-researcher independently reviewed the leading
orders and supplied the upper-cutoff extension.

On the Apple M4 with Python 3.14.6 this took .33 CPU /
.34 elapsed seconds and 21,168,128 bytes peak RSS.
No GPU, cloud or new prime labels. Credit zero campaign
savings against the [revised projection](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
Next investigate the exact single-index restriction,
where the rest of the unary support need not be preserved.
