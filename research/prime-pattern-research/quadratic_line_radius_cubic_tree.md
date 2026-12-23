# A cubic trace of one rational product tree

## Protocol · 2026-12-18

Use the [dyadic product boxes](quadratic_line_radius_boxes.md) and
the [two-numerator tree](quadratic_line_radius_box_phase.md) at a
primitive phase of order \(Q=3^b>X^2\), taking the least such power.
Try to descend the entire rational node through the cubic tower
without expanding its progression leaves. Retain both finite
endpoints and the actual 32-bit slope weights.

* Use odd cofactors with step \(q=2\) and cofactors matching
  \(d\bmod4\) with step \(q=4\). Split only the divisor at three
  before constructing the tree. Compare this version with removing
  nonunits on both sides, including the exceptional terms at orders
  one and three. Test the unshifted all-conductor sum and the
  shifted primitive sum at step four.
* Compare the cubic adjugate on the whole node with the product of
  the individual norms and with the trace after splitting the finite
  geometric progression. Test the first digit contraction, all
  subsequent carries, and the first level where the two remaining
  sums separate. At the trivial phase or with an unfiltered divisor,
  test removing a local pole before combining fractions. Include
  repeated singular factors and odd terminal length.
* At \(a=3,4,5\), for \(X=2^a\), use all odd \(w\le\sqrt{X-2}\)
  and all positive odd slopes with \(N=(X-1)^2-Xw^2t^2\) a unit
  at three. Check every numerator and denominator descent against
  direct field arithmetic. Compare the cycles and the actual twist
  with literal divisor selection. Heights below five check only
  the product identities. Use extra rectangular controls at orders
  1, 3, 9 and 27 with \(d=3+4i\) or \(1+4i\), for 30 rows and
  cofactor lengths 4 and 5. Require failures from ignoring the
  poles, the terminal carry and the reduced exponent offset.
  Check the shift sign and cofactor restriction on planted terms
  at \(a=7\). Charge the actual field dimensions and sparse steps.
  Use one low-priority CPU thread, no new predictive labels,
  target-sized powers, GPU or cloud.

The actual small blocks may have no midpoint group with both
sides longer than one. Include \(d=1+6i,\ 0\le i<30\), with
25 cofactors from 1 of step two or four and label 13 at order
27. Check a failure of separation one level early.

### Refinement after the first pass

The two \(30\times25\) controls agreed even one level early.
At the same order and label take only \(d=1,7\) and the first
four cofactors \(1+qj\). At the first cubic step only \(j=0,3\)
survive. The mixed phase changes just the opposite corner of
this two-by-two product, preventing cancellation.

## One numerator pair, one denominator

Write \(X=2^a,\ Q=3^b>X^2,\ h=Q/3\), with \(b\) minimal. At the
target \(a=166096417\). A positive odd slope \(t\) has label
\(N=(X-1)^2-X(Lut)^2\). This is prime to three because \(X=2\bmod3\).
For \(q=2\) take all odd cofactors and for \(q=4\) keep
\(e=d\bmod4\). The latter condition is necessary because
\(N=1\bmod4\). Either restriction leaves every desired pair.

Use a progression from the [box decomposition](quadratic_line_radius_box_phase.md)
and split \(d\) into the two classes that are units modulo three.
Within one block the factors are
\[
 d_i=d_0+3p i,\quad 0\le i<K,\qquad
 e_j=e_0+qj,\quad 0\le j<T ,
\]
where \(p\) is the original power-of-two step. Singletons allow an
arbitrary such step. A fixed \(d_0\bmod4\) works throughout the
progression. The starting index of a later block is absorbed into
\(d_0\). For now keep the multiples of three on the cofactor side.
Put
\[
 A=d_0e_0-N,\quad B=3pe_0,\quad C=qd_0,\quad D=3pq,\qquad
 f_i=A+Bi,\quad g_i=C+Di .
\]
For a primitive \(Q\)-th root \(z\), the block contributes
\[
 \sum_{i<K} z^{f_i} G_T(z^{g_i}),\qquad
 G_T(y)=1+y+\cdots+y^{T-1}.
\]
Every \(g_i\) is a unit at three. In the two-numerator tree use
\[
 D_K(Y)=\prod_{i<K}(1+z^{Di}Y),\quad
 \frac{U}{D_K}=\sum_{i<K}\frac{z^{Bi}}{1+z^{Di}Y},\qquad
 \frac{V}{D_K}=\sum_{i<K}\frac{z^{(B+DT)i}}{1+z^{Di}Y}.
\]
The input to descent is the whole quotient
\[
               \frac{P}{F}
    = \frac{z^A(U(z^C)+z^{CT}V(z^C))}{D_K(z^C)} .
\]
The same tree can supply neighboring blocks by changing the point
\(z^C\) and the prefactor \(z^A\). The next operation needs only
the two field elements \(P,F\).

## Descending the node before taking the leaf traces

The order of two modulo \(3^b\) is \(2\cdot3^{b-1}\), since two has
order two modulo three and \(v_3(4^s-1)=1+v_3(s)\) by binomial
expansion. Thus for \(b\ge2\), \(Z=z^3\) gives a degree-three descent.
The conjugates of \(z\) are \(z,\omega z,\omega^2z\) for a primitive
cube root \(\omega\). The trace of
\(x_0+zx_1+z^2x_2\) over the lower field is \(x_0\).

Write \(P=u_0+zu_1+z^2u_2,\ F=d_0'+zd_1'+z^2d_2'\) with
\((x,y,w)=(d_0',d_1',d_2')\). The product of the other two
conjugates of \(F\) is \(J_0+zJ_1+z^2J_2\), where
\[
 J_0=x^2+Zyw,\qquad J_1=xy+Zw^2,\qquad J_2=y^2+xw .
\]
Consequently the new numerator and denominator are
\[
 P'=u_0J_0+Z(u_1J_2+u_2J_1),\qquad
 F'=xJ_0+Z(yJ_2+wJ_1).
\]
The quotient is the relative trace. The denominator is the relative
norm. In particular, without constructing any child progression,
\[
 F'=\prod_{i<K}(1+Z^{g_i})
\]
because the primitive cubic conjugates of \(z^{g_i}\) are distinct.
Iterate until the field has four elements. With
\(\omega=z^{Q/3}\), the terminal denominator is simply
\((1+\omega^C)^K\). Only that denominator must be inverted. The
adjugate computation is a constant number of **lower-field**
operations per level, provided the field components are available.
In the polynomial basis modulo \(1+z^h+z^{2h}\) these components
are obtained by taking every third coefficient. Tracing the
numerator alone would omit the cross terms with \(J_1,J_2\).

### How the two endpoints move

For comparison let \(m=3^\ell\), \(0\le\ell<b\), \(Z=z^m\).
For any \(g\) prime to three set \(\mu=-f/g\bmod m\) in
\([0,m)\). Using
\((1+z^g)^{-1}=G_m(z^g)/(1+Z^g)\), the relative trace picks
out the term at \(\mu\) and gives
\[
 \operatorname{Tr}\frac{z^f}{1+z^g} =
                       \frac{Z^{(f+g\mu)/m}}{1+Z^g}.
\]
For the upper endpoint take \(\mu'=(\mu-T)\bmod m\).
The difference of the two traces is
\[
                Z^{(f+g\mu)/m}G_{(T+\mu'-\mu)/m}(Z^g).
\]
This includes an empty retained list. The exponent offset is the
quotient **after** adding the carry \(g\mu\). The retained length
can differ from \(\lfloor T/m\rfloor\).

For \(m=3\), \(B,D\) are multiples of three and \(\mu\) is common
to every \(i\). An equivalent calculation replaces the parameters by
\[
 \left(\frac{A+C\mu}{3},\frac{B+D\mu}{3},C,D,
                    \frac{T+\mu'-\mu}{3}\right)
\]
at the lower root \(z^3\), keeping all \(K\) rows in one block.
Now the new linear coefficient of \(i\) is \(p(e_0+q\mu)\), a
unit since \(d_0(e_0+q\mu)=N\bmod3\). The next digit depends on
\(i\bmod3\). The adjugate formula still works on the whole node.

### The first guaranteed separation

Take \(m=3^{\lceil b/2\rceil}\), \(S=Q/m\), with \(b\ge2\).
Group row indices by \(i=\nu+(m/3)x\), and set
\(d_\nu=d_0+3p\nu\). The required cofactor digit is
\(\mu_\nu=(N/d_\nu-e_0)/q\bmod m\).
Write \(e_\nu=e_0+q\mu_\nu\). At the root \(Z=z^m\) of order \(S\)
the exponent is
\[
 \frac{(d_\nu+mpx)(e_\nu+mqy)-N}{m}
 =\frac{d_\nu e_\nu-N}{m}+p e_\nu x+q d_\nu y+mpqxy .
\]
Since \(S\mid m\), the mixed term disappears. For each \(\nu\)
the relative trace is now a monomial times **two independent
geometric sums**, with the actual number of rows in that residue
and the cofactor length above. One level earlier the mixed phase
can remain nontrivial. The [state count](quadratic_line_radius_cubic_states.md)
examines the price of explicitly generating the residue groups.

## Local poles and the base of the tower

For any conductor \(3^c>1\), retaining only \(3\nmid d\) makes
the tree denominator a unit at the primitive phase. Without that
filter a factor \(1+z^{qd}\) vanishes exactly when \(3^c\mid d\).
At that row use \(G_T(1)=T\bmod2\), with its original lead phase.
Remove these rows before combining the remaining fractions.
If two such factors enter a common product, the first derivative
of that product vanishes at the root too. At the trivial phase
every row uses the parity of its length.

Keeping \(3\mid e\) until the first trace is exact. On those
terms \(k=de-N\) is a unit modulo three. Their relative trace
vanishes at any conductor \(3^c\) with \(c\ge2\). At order three
the binary trace of \(\omega^k\) is one, cancelling their
contribution at the trivial phase. One can also remove them
at the start and use the resulting base counts.

### Trivial phase without any row visits

Let \(U_j^+,U_j^-\) count selected \(d\)'s in shell \(j\) with
\(3\nmid d\) and \(d=1,3\bmod4\), respectively. Work modulo two.
For \(a\ge3\) the shell counts are
\[
 (U_1^+,U_1^-)=(0,0),\qquad (U_2^+,U_2^-)=(1,1),
 \qquad
 \begin{cases}
 (U_{2r-1}^+,U_{2r-1}^-)=(r,r),\\
 (U_{2r}^+,U_{2r}^-)=(r-1,r)
 \end{cases}\quad (r\ge2).
\]
Indeed the two boundary terms both survive at even \(j\) and
both disappear at odd \(j\), starting with \(j=2\).
For the interior progression \(2^j+2^\lambda(4i+1)\pm1\) let
\(l=j-\lambda-2\), so \(0\le i<2^l\). Removing one residue
modulo three from this interval gives parities \(l,1,1+l\)
when the removed residue is respectively \(0,1,2\). This follows
by writing \(2^l\) as a multiple of three plus one or two.
For the plus sign at odd \(j\), and the minus sign at even \(j\),
the removed residue is two. Otherwise it is zero for even \(l\)
and one for odd \(l\).
Counting even and odd \(l\) gives the displayed formulas.

Put \(k=2a-j\), so \(e<2^k\). With all odd cofactors the
length is odd only at \(k=1\). Removing multiples of three
leaves \((2^k-(-1)^k)/3\) terms, always odd. For \(q=4\)
and \(k\ge2\) the unrestricted length is odd only at \(k=2\).
After excluding multiples of three the plus side has odd
length for even \(k\), the minus side for odd \(k\). At
\(k=1\) just the plus side has one term. Summing the shell
counts gives

| Cofactor step | Only \(d\) a unit at three | Both factors units at three |
| --- | ---: | ---: |
| 2 | 0 | \(a\bmod2\) |
| 4 | \((a+1)\bmod2\) | 1 |

For example at step four with both factors units, shell two
contributes one, each adjacent pair \(2r-1,2r\) for
\(2\le r<a\) contributes one, and shell \(2a-1\) contributes
\(a\bmod2\). At the target \(a\) is odd, so both columns
have different values. The conductor-three adjustment matters.

### Restoring the tag and choosing the primitive shift

The binary primitive-root trace of a monomial \(z^k\) is
\[
                  [Q\mid k]+[h\mid k]\pmod2 .
\]
This follows by subtracting the sum over \(h\)-th roots from
the sum over \(Q\)-th roots. At \(q=2\), include the trivial
phase and every conductor through \(Q\). The sum telescopes to
\([Q\mid k]\). Since \(k=de-N\) is even and
\(-X^2<k<2X^2\), this tests \(k=0\).

For \(q=4\) we also have \(4\mid k\). Shift by \(-h\) in
the **top primitive trace**. It detects \(k=0,-h\bmod Q\).
The unwanted representatives divisible by four nearest zero
in the latter class are \(-4h,8h\). Both are outside the
allowed range. This one trace suffices. The reverse shift
can admit \(4h\), and step two can admit \(2h\) with the
original shift. For example at \(a=7,\ Q=19683\) use
\(d=127\) and \(e<256\). With \(e=251,\ N=5633\) the
difference is \(4h\). With \(e=133,\ N=3769\) it is \(2h\).
These planted offsets test the range argument at unit labels
congruent to one modulo four.

If the descended value at a label is \(r+s\omega\) with
\(r,s\) binary, its ordinary binary trace is \(s\).
After multiplication by \(\omega^{-1}\) the binary trace is
\(r\). Thus the shift is just the choice of the terminal
coordinate. Multiply the chosen bits by the [decoder tags](quadratic_line_radius_code.md)
\(\alpha^{t^2}\) and sum. Equivalently apply the calculation
in each binary channel of the mask. The binary absolute trace
and the trace over the decoder field have different base fields.
The [ternary analysis](quadratic_line_radius_ternary.md) treats
that distinction and alternative clipping rules.

## Replay and limits

Run [the replay](quadratic_line_radius_cubic_tree.py) with the
[one-thread command](quadratic_line_supply.md), substituting this
filename. The fields have conductors through 2,187. The replay
forms the two polynomial numerators, evaluates the rational
block, then computes the cubic adjugate from the three coefficient
sections. Each denominator is checked against the literal product
of the norms, each numerator against a direct trace of the selected
monomials times this denominator. The separate endpoint formula
also recovers every node value.

At the seven unit labels in five nonempty batches there were
939 blocks, 6,460 node checks, 939 first-step contractions and
2,800 separated sums. Removing the exponent carry changed 555
node values. Dropping the finite length correction changed 1,073.
All 14 comparisons with the full conductor sum and direct divisor
selection passed. Removing the nonunit cofactors changed the
trivial term twelve times. Three weighted answers were nonzero.
The two extra nonunit labels were excluded by the stated protocol.

The 32 pole checks included 24 instances of multiple singular
factors. Dropping the local corrections changed six answers.
The first M4 run used .52 CPU seconds and exposed cancellation
in the negative control for early separation. The revised
controls included six groups with two long sides and both
two-by-two failures one step early. The corrected M4 pass used
.54 CPU seconds, .61 wall seconds and 60,047,360 bytes peak RSS.

One contraction avoids splitting the block into child fractions.
Its input still includes a numerator and denominator in binary
degree \(2Q/3>2^{332192833}\). The degrees across all levels sum
to \(Q-1\). Streaming one **dense** top element at 320 decimal
GB/s already exceeds \(2^{332192766}\) years. Independently, the
central progression at \(j=a+1,\lambda=2\) has \(2^{a-3}\)
rows before the unit split. Even a single surviving residue has
more than \(2^{a-5}\) rows. Step four has \(2^{a-3}\) cofactors
there. The [square-root tree](quadratic_line_radius_box_phase.md)
needs over \(2^{83048206}\) leaves on this input, costing more
than \(2^{83048139}\) years at one bit per leaf. These are
separate prices for the indicated explicit representations.
The constant-size adjugate formulas leave open a representation
computing just the necessary field components implicitly.

The [complete-radius projection](quadratic_line_radius.md) still
requires an evaluator within 17,950–20,120 seconds per batch after
the reserve, slot generation, rigorous proof and independent replay.
Its .50539735 floor assumes the stated prime mean. The direct
estimate remains 455,418–683,154 T4-years. No new prediction
labels, GPU, cloud or target powers were used.
