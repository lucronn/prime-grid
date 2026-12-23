# An exact reader given the true survivor list

## Protocol · December 20, 2026

The [earlier input-cut test](prime_norm_window_wheel_maskrank.md)
needs only one real survivor for a same-list comparison and
certifies 300 bits of state. Try to distinguish **every** pair
of low input strings even after providing an arbitrary common
bitmap of many survivors. Consider a caller that supplies one
panel's true bitmap, selected ranks and shifts. Can a
deterministic exact calculation of a single bit compress its
starting value and slope by reading their low parts first?
This includes computing the 20-bit sum on the retained ranks.
Establish the scope of the conclusion for typical lists and
for algorithms allowed an error.

* Use the [32-panel draw](prime_norm_window_wheel_offsetmask.md)
  with the fixed wheel through \(2^{25}\), exact sieve through
  \(2^{36}\), \(l=262144\) and cap 115,728. Also allow
  the earlier cap 116,072 and the 35-panel, 34-bit case,
  \(l=239674,\ K=115372\). Treat a legal shift as fixed and
  known. Quantify over prescribed live sets of size \(s\)
  and ordered retained sublists of size \(2\le r\le K\).
  Fix any legal coins giving such a list. Preserve the other
  live ranks even when they will be discarded.
* First use 6,960,000 low bits of \(v\) and 90,000,000 low
  bits of \(t\), where \(w=1+2t\). Pick a retained pivot
  separating two prefixes. Require a prime there in one
  completion, an inert prime to exact order one at the same
  rank in the other, and zero norm counts on every other
  selected rank in both. Use the same high parts on both
  sides. Reserve an independent choice of two possible
  sieve primes for every requested deletion in each row.
  Bound the probability that neither choice works, including
  all interference on the opposite row, by comparing prime
  counts in the same interval under Dirichlet GRH. Do not
  assume random primality or independent strike events.
* Try to raise the combined state to **147,000,000 bits**.
  Use one first-power CRT constraint per nonpivot selected
  rank in each row and enforce exact valuation by excluding
  one extra lift on the remaining slope. Try a lower
  inclusion-exclusion through \(h-1\), \(h=2\lceil1.35s\rceil\),
  for all remaining sieve primes. Estimate the endpoint
  count by binomial coefficients, retaining every residue
  class, every short interval and every rounded endpoint.
  Require positive surviving mass at the worst \(s,r\).
  Include a deliberately too-long low slope and a too-short
  truncation. Compare the required bits with the calendar.
* On reduced inputs construct identical high parts for each
  pair, exhaust small low-bit prefixes and masks and test
  at least two different selected pairs, a nonzero pivot,
  an unused surviving rank, an interior gap, a live last
  rank and an entirely live panel. Use the same labels for
  the direct prime and norm controls. Check every required
  strike and missing strike directly. Include examples where
  a fixed pivot cannot separate the inputs, an early forced
  deletion damages the opposite row, and a first-power
  constraint alone gives the wrong multiplicity. Check
  the signed sieve bound on finite intervals against direct
  counts. Use only tiny local data, symbolic physical widths,
  no production search, GPU, cloud or fitting.

### Constants before the first replay

In the full 32-panel schedule try \(m=140850000\) slope
bits for \(r\le115728\), \(m=140040000\) across all cells,
and 141 million bits as an adverse case for the largest
32-panel mask. Use the precise Euler lower bound for \(b=36\)
and an upper mass of \(.736s\), product lower bound
\(\exp(-.75s)\) and truncation upper bound \(\exp(-.80s)\).
Price each earlier auxiliary prime at 36 bits and each
upper prime at 37 bits. Include the old 34-bit case by
placing its deletion alternatives in the last half of its
own early band. For the reduced CRT construction use
\(N=17+27720y\), sieve primes 13 through 53 and upper inert
primes above 53. Exhaust all pairs from eight prefixes and
every bitmap and sublist of size at least two on panels
of length three and four. Test a separate small word
calculation by directly enumerating positive quadratic
representations instead of assigning the values by the
auxiliary congruences.

## Result

Under Dirichlet GRH, an exact deterministic one-way calculation
on the 32-panel draw needs at least **147,810,000 bits of state**
at the specified split. This holds for every prescribed live
bitmap and retained sublist with at least two retained positions
and at most 115,728. The bitmap, index order and fixed panel
shift can be supplied to both parts for free. The output can
be as small as a single bit distinguishing zero selected primes
from one on the constructed inputs. The same lower bound
applies to the exact low bit of the 20-bit norm sum.

The first part sees \(k=6,960,000\) low bits of the intercept
and \(m=140,850,000\) low bits of the slope parameter. The
second part sees the high bits. Every one of the \(2^{k+m}\)
possible first parts needs its own state. Storing the inputs
themselves attains this bound at the cut. At a cap of 116,072
the argument still certifies 147,000,000 bits. It also certifies
that many for the 35-panel, 34-bit comparison.

The bound is for guaranteed exact evaluation, even with the
specified valid mask. It does not assign substantial probability
to the distinguishing continuations. It allows random access,
a reader that revisits the low parts, information from **other**
panels and additional supplied strike identities to change the
problem. It gives no exponential lower bound on linear rank.

### Finding the same high inputs for any two prefixes

Write \(V=2^{173058884}, R=2^{173058804}\) and
\[
 N_j=A+H(v+a+j(1+2t)),\quad
 A=2^{332192808}+1+2^{110730965}(3+18c_0),\quad
 H=18\cdot2^{110730965}P.
\]
Here \(P\) is the product of primes from five through \(Y=2^{25}\),
\(A=1\bmod P\), and \(0\le a<R\) is a known offset, possibly zero.
Use \(0\le v<V,\ 0\le t<R\). The [original label checks](prime_norm_window_wheel_buchstab.md)
give 100 million digits and the same proof conditions. The supplied
live set \(S\) of size \(s\) consists of the ranks passing all
primes \(Y<p\le2^b\). The selected sublist \(I\subset S\) has
size \(r\), may contain gaps, and has fixed order.

Consider distinct low inputs \((v_A,t_A),(v_B,t_B)\). Write
\(\delta_j=v_A-v_B+2j(t_A-t_B)\). This affine function is
nonzero at some \(i\in I\) since \(r\ge2\). Choose this pivot.
We will give the two rows an identical pair of high inputs
and keep the exact same \(S,I\). Put
\[
 t_{\rm full,B}=t_B+2^m z,\quad
 y=v_{\rm full,B}+a+i(1+2t_{\rm full,B}),\qquad n=A+Hy .
\]
For row \(B\) write \(d_{B,j}=0\) and for row \(A\) write
\(d_{A,j}=\delta_j\). Each label is now
\[
 L_{\rho,j}=n+H\left[d_{\rho,j}+
 (j-i)(1+2t_B+2^{m+1}z)\right] .
\]
Fix \(V/4\le y<V/2\) with
\(y\equiv v_B+a+i(1+2t_B)\bmod 2^k\).
Since \(m+1\ge k\), **every** later choice of
\(0\le z<2^{173058804-m}\) preserves this low intercept.
Solving for \(v_{\rm full,B}\) and adding \(v_A-v_B\)
gives the two intercepts with identical high parts. Both
remain in range since the shift is below \(2^{20}R\).
The choice fits the shortened dyadic ring in the cubic
draw as well, using the constant coefficient for one
specified panel.

### A prime in one row and a true negative in the other

Choose \(q\equiv7\bmod8\) in \((2^{36},2^{37}]\) avoiding
\(\delta_i\). This is possible by the [inert-prime count](prime_norm_window_wheel_maskrank.md).
There are over 658,091,358 such primes. Fewer than
\((m+20)/36\) can divide the nonzero displacement. Require
\(n+H\delta_i=q\bmod q^2\). This gives a reduced class for
\(n\) modulo \(H2^kq^2\). Vary \(y\) in the fixed interval
and take \(n\) prime there.

We need uniformity in this prime choice even after adding up
to two distinct early primes to the modulus. There remain
at least \(2^{173058884-k-74-72-3}\) lifts, over
\(2^{200}\sqrt{2^{332192808}}\). Each progression uses
the **same label endpoints**. The [cyclotomic endpoint
bound](quadratic_line_radius_strip_grh.md) applies under
Dirichlet GRH. As in the [earlier cut](prime_norm_window_wheel_maskrank.md),
the relative error is at most \(4\log^2(2X)\sqrt X\)
divided by the lift count, below \(2^{-120}\), with
\(X=2^{332192808}\). For any subset of the reduced classes
at one or two extra primes the fraction of the eligible
prime anchors is therefore at most its uniform fraction plus
\(2^{-118}\). This is a comparison of counts in progressions,
without an independence model for prime labels.

The opposite pivot must also stay live. At a given early
prime this loses at most \(1/(p-1)+2^{-118}\) of the
prime choices. The [early product bound](prime_norm_window_wheel_repack.md)
gives \(\sum_{Y<p\le2^{36}}1/p<.3679\). Hence the sum
of the uniform losses is below \((1+1/Y).3679\).

### Forcing every requested deletion

For every pair \((\rho,j)\) with \(j\notin S\), reserve
two distinct candidate primes \(p\) in \((2^{b-1},2^b]\).
Use disjoint pairs throughout. At 34 bits over 257 million
primes are available by the elementary prime-count bounds,
and at 36 bits over 976 million. We need at most \(4l\).
At each choice solve \(L_{\rho,j}=0\bmod p\) for \(z\).
The coefficient \(H(j-i)2^{m+1}\) is a unit. Once this
choice is made, a live coordinate \(e\in S\) in either
row has the form
\[
  n\frac{j-e}{j-i}+
 H\left(d_{\rho',e}-\frac{e-i}{j-i}d_{\rho,j}\right)
      \pmod p.
\]
In the same row this is proportional to its pivot, already
protected when both pivots are units. In the opposite row
the coefficient of \(n\) is nonzero. At most \(s\) residues
of \(n\) would therefore cause an unwanted strike. Even
though the anchors are prime, the fraction spoiling **both**
available choices is bounded by
\[
     (s/(2^{b-1}-1))^2+2^{-118}
\]
by the two-extra-prime count. Adding all \(2(l-s)\)
failure allowances to the opposite-pivot losses excludes
under .37 of the prime anchors. Fix any remaining one and
one usable deletion prime per request. The other alternative
goes back into the sieve.

For each \(j\in I\setminus\{i\}\) in each row choose a
different fresh inert prime \(q_j\) in the upper band.
Impose \(L_{\rho,j}=0\bmod q_j\). Together with the
deletions these conditions give \(z=z_0+M x\) by CRT with
\[
          \log_2 M\le72(l-s)+74(r-1).
\]
The initial 90-million-bit test could impose the exact
valuation at once by taking \(q_j^2\) instead, at a cost
of \(148(r-1)\) in the second term. A first-power condition
alone may allow a second lift. We explicitly exclude that
lift on the residual slope, saving the extra modulus bits.

### Completing exactly the requested live set

Require every \(j\in S\) on both rows to miss all unassigned
early primes. The pivots are units there. Each remaining
prime forbids at most \(2(s-1)\) classes of \(x\). For
each of the \(2(r-1)\) upper inert constraints used in
the slope, failure of exact order one forbids one class
modulo that same prime, since \(M/q_j\) and the original
slope derivative are units there. All these moduli are
distinct. Let \(a_p\) be the corresponding forbidden
fraction. The count of events is below \(.82\cdot2^{32}\)
by the same prime-count upper bound, and
\[
  a_p\le1/64,\qquad
  \sum a_p\le 2s(.3679+2^{-36})<.736s,\qquad
  \prod(1-a_p)\ge e^{-.75s}.
\]
For even \(h=2\lceil1.35s\rceil\), use the lower
Bonferroni sum through order \(h-1\). In the independent
residue model the omitted error is at most
\[
     (e\cdot.736s/h)^h<e^{-.80s}.
\]
The difference from the product lower bound leaves
more than \(e^{-.75s}/16\) for \(s\ge2\).
The weaker choice \(h=2s\) gives no comparable gap
at the same mass upper bound.

Each intersection of specified residues has count equal
to the interval length divided by the product modulus
within one. Writing \(J=\lceil.82\cdot2^{32}\rceil\),
the number of terms including all choices of classes is
at most
\[
 \sum_{j\le h}\binom Jj(2s)^j
 \le(2esJ/h)^h<2^{33h}.
\]
For the middle inequality evaluate the binomial at
\(h/(2sJ)\le1\) and bound the resulting power by \(e^h\).
Consequently a sufficient condition for a legal \(x\) is
\[
 173058804-m\ge
 72(l-s)+74(r-1)+33h+1.083s+5 .
\]
One bit covers rounding down the number of lifts, four
cover the product gap. Upper bound \(h\le2.7s+2\).
The right side then increases in both \(s\) and \(r\).
The largest mask and maximum allowed cap certify the
whole range, including every irregular pattern.

| Raw ranks | Cap | Low slope bits | Spare slope bits |
|---:|---:|---:|---:|
| 262,144 | 115,728 | 140,850,000 | 4,002 |
| 262,144 | 116,072 | 140,040,000 | 788,546 |
| 239,674 | 115,372 | 140,850,000 | 2,056,758 |

At 141 million low slope bits the first envelope misses
by 145,998 bits. This tests the certificate's slack,
without ruling out other constructions.

### What is distinguished

All unwanted retained labels in both rows, including the
opposite pivot, have an inert prime to odd valuation.
Thus their \((1*\chi_{-8})(N)/2\) counts are exactly zero.
The prime pivot has count one. The [odd weighted
polynomial](prime_norm_window_wheel_annihilator.md)
therefore returns zero or its actual odd address in the
two rows. Even an exact Boolean report of whether there
is any selected prime distinguishes the inputs. Each
pair of prefixes has a common distinguishing continuation
satisfying the very same supplied mask and index order.
A state collision would force identical answers on that
continuation. The construction can depend on the pair,
so this is an injectivity argument for deterministic state.

The 147,810,000-bit cut costs 18,476,250 bytes uncompressed,
under .000058 seconds for a single transport at an assumed
320 decimal GB/s. The [two-input schedule](prime_norm_window_wheel_offsetmask.md)
allows 19,136,342.585 seconds for 3,703,296 retained
positions, including every miss and the final aggregate.
A single lossless state transfer is negligible there. The
result excludes replacing that exact state by a shorter
summary in the stated model. A way to evaluate the sum at
5.167381 seconds per position, or a useful average-error
rule, is still needed. The direct calendar receives no gain.

### Miniatures

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_livelist.py
~~~

The [replay](prime_norm_window_wheel_livelist.py) constructed
196 and 924 pair-specific continuations. It checked every
selection of at least two survivors on three and four raw
ranks. The two cases used offsets 0 and 31, \(V=2^{65}\),
\(R=2^{56}\), and the original deterministic small-prime
test. The second tested all 924 pair and list combinations
with the same high bits in each pair. Across the two tests,
a fixed first pivot failed to distinguish 252 pairs, a
forced deletion spoiled the opposite live row 56 times,
190 first-power choices permitted a second lift, and
5,537 attempted slopes incurred incidental early strikes.
Every accepted pair had the requested masks and prime sets.

A separate dense search over two disjoint intercept ranges
used \(17+72y\), sieving through seven. Direct counts of
positive solutions to \(x^2+2y^2=N\) gave all 48 desired
same-mask witnesses. In 80 finite inclusion-exclusion
comparisons 11 needed the endpoint allowance and 24 lower
sums were negative. An independent mathematical review
checked the pivot coefficients, truncation signs and
slope budget. One timed M4 run took .56 CPU and .58 wall
seconds, peak RSS 20,660,224 bytes. No physical labels,
GPU, cloud or model fitting.
