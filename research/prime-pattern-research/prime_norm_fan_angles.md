# What a low anchor residue reveals about the winning direction

Fix any legal slope and one slot in the
[original six-read experiment](prime_norm_budget.md). Write
\[
 \begin{gathered}
 Q(x,y)=4x^2+3y^2,\quad Z_a=N+ma,\quad 0\le a<K,\quad
 K=2^{k+400},\quad k=166096420,\\
 m=2^w3z,\quad w=111070072,\quad 2^{55025889}<z<2^{55025891},\\
 t=83048576,\quad T=2^t,\quad R=2^k/T=2^{83047844}.
 \end{gathered}
\]
Every positive point on any of these labels has the key
\[
                  (a\bmod 8T,\ \tau=x/y\bmod T).
\]
Call an anchor exceptional if any of its positive points
shares this key with any other positive point at the same
slot, even another point of the same label. Include all
raw labels when checking for a second point.

For a uniform accepted anchor, the chance of this event
at **any** of the \(l=2^{21}-1\) slots is below \(2^{-246}\).
The bound also allows discarding anchors with an unusually
large common content in the [direction partition](prime_norm_fan.md).
It is uniform in the slope and uses no prime hypothesis.

## Displacements after simultaneous reflection

Let \((x,y),(X,Y)\) give a collision. Since the ratios are
odd and agree modulo \(T\), their squares agree modulo
\(2T\), so \(4\tau^2+3\) is fixed modulo \(8T\).
The two labels agree modulo \(8mT\), giving
\(y^2=Y^2\bmod 8T\). Exactly one of \(Y-y,Y+y\)
has valuation one. The other is zero modulo \(4T\).
Reflect both coordinates of the second point by the same
sign if necessary. Then
\[
 (X',Y')=(x+Tu,y+4Tv),\qquad |u|,|v|<R,\quad (u,v)\ne(0,0).
\]
Indeed \(x,X<2^{k-1}\) and \(y,Y<2^k/\sqrt3\).
Subtracting norms and dividing by \(8T\) gives
\[
         ux+3vy+\tfrac{T}{2}(u^2+12v^2)=0\bmod m.         \tag{1}
\]
The first point is on the fixed conic \(Q=N\bmod m\).
This leaves both tests constant on a full coordinate
period of side \(m\).

## An average over short odd boxes

Use a uniform point on that conic. The [period count](prime_norm_curved_variance.md)
is \(4m\mathcal G\), with
\(\mathcal G=\prod_{p\mid z}(1-\chi_{-3}(p)/p)<1.24\)
by the [wheel mean](prime_norm_wheel.md). Ignore only
the condition at three in (1).

At \(2^w\) both displacement components must be nonzero
with the same valuation \(j<\log_2 R\), since \(R<2^w\)
and \(T/2\) is even. For each such displacement the
probability of (1) at this component is \(2^{j+1-w}\).
After division by \(2^j\) the constraint is
\(x=\alpha y+\beta\bmod 2^{w-j}\) with odd \(\alpha\)
and even \(\beta\). For each of the \(2^j\) lifts \(b\)
of \(\beta\) modulo \(2^w\) complete the square:
\[
 ((4\alpha^2+3)y+4\alpha b)^2
       =(4\alpha^2+3)N-12b^2\bmod 2^w.
\]
The right side is one modulo eight, giving four roots
out of \(2^{w+1}\) conic points for each lift.

Set \(U=R/2^j\). The reduced components \(i=u/2^j\)
and \(e=v/2^j\) each range over the \(U\) odd integers
strictly between \(-U\) and \(U\). For any divisor \(d\mid z\)
the chance on the odd component is at most that obtained
using only (1) modulo \(d\). For each fixed initial conic
point, as \(i,e\) run through a complete square modulo
\(d\), the translated point
\((x+2^jTi,y+2^{j+2}Te)\) runs bijectively over every
coordinate pair. Exactly
\[
          C_d=d\prod_{p\mid d}(1-\chi_{-3}(p)/p)
\]
of them are on the conic. Each reduced coordinate residue
occurs at most \(\lceil U/d\rceil\) times since \(d\)
is odd. The sum of the odd probabilities is thus at most
\(C_d\lceil U/d\rceil^2\). This includes displacements
with common factors at any subset of the odd primes.

* For \(U\ge16z\) take \(d=z\). The bound is at most
  \(1.24(17/16)^2 U^2/z\). Multiply by the dyadic
  probability and sum in \(j\), using
  \(\sum_{j\ge0}2^{1-j}=4\). The result is below
  \(6R^2/(2^w z)\).
* Otherwise take the longest initial product \(d\le U\)
  of the prime factors of \(z\) in any fixed order.
  Every wheel prime is below \(2^{27}\), so
  \(d>U/2^{27}\), also when \(d=z\). The
  [wheel ratio](prime_shared_inverse.md) gives
  \(C_d/d\le z/\varphi(z)<29/3\).
  The sum is at most \(40\cdot2^{27}U\) before the
  dyadic probability. After multiplication and summation
  its ratio to \(R^2/(2^w z)\) is bounded by
  \(80\cdot2^{27}(\log_2 R)z/R<1\).

CRT makes the two probabilities multiply at a fixed
displacement. A union bound now gives
\[
   \Pr_{\text{period}}(\text{some displacement})
        <8R^2/(2^w z)<2^{-270}.                           \tag{2}
\]
No random model of the angular observations was used.

## From a coordinate period to an anchor

Cover the positive shell \(N\le Q<N+mK\) by the
half-open grid squares of side \(m\) that meet it. Whole
squares number at most \(\pi K/(8\sqrt3 m)\) by area.
The axes and two monotone arcs meet fewer than
\(64\cdot2^k/m\) boundary squares by counting grid
crossings, including corner touches. The sum is below
\(K/m\). Each square has one full coordinate period.
Consequently a fraction \(f\) of exceptional conic points
in one period accounts for at most \(4\mathcal G fK\)
first points in the shell. Count each bad anchor by at
least one point and divide by more than \(.803K\)
accepted anchors. This costs a factor less than seven.

For the [half-square partition](prime_norm_fan.md) use
\(S=2^{110730948}\), \(B=\sqrt S\), and \(D=S/T=2^{27682372}\).
The ratio \(x/y\bmod S\) is uniform odd on a full period,
as each odd ratio at \(2^w\) allows four second-coordinate
roots. At content \(g>D\), each signed direction takes
\(g/2\) of the \(S/2\) slopes. There are at most
\(S/(2g^2)\) such directions at \(g<B\), and two at
\(g=B\). Summing gives fraction at most
\(1/(2D)+2/B<1/D\). Thus even after adding these cases
the exceptional probability over all slots is at most
\[
                  7l(2^{-270}+1/D)<2^{-246}.              \tag{3}
\]

## Predicting a short list

For every low residue there are exactly
\(K/(8T)=2^{83048241}\) raw completions. After deleting
the exceptional anchors, any supplied \((\text{slot},\tau)\)
at that low residue can hit at most one completion.
The predictor can choose a different list at every
residue. With \(b\) further bits of arbitrary information
about the target and at most \(q\) pairs on each list,
its probability of any hit on a uniform accepted read is
bounded by
\[
             2^{-246}+\frac{2^b q}{.803\cdot2^{83048241}}. \tag{4}
\]
Sum the number of completions across all lists and all
low residues before dividing by the accepted population.
This permits random lists independent of the target given
the stated inputs, by fixing their coins. Adaptive tests
that report emptiness up to the first hit follow the
all-empty path, hence have the same bound. The exceptional
term is averaged over the original draw. A particular
chosen low residue need not have this exceptional rate.

At \(g\le D\), a signed direction \(g(a,b')\) forces
\(\tau=-3b'/a\bmod T\) by divisibility modulo \(S/g\).
One unsigned pair tested at every slot therefore costs at
most \(2l\) keys. Even allowing 95,662,144 such pairs
**per read**, the second term of (4) at \(b=0\) is below
\(2^{-83048192}\). Across six reads the combined hit
probability is below \(2^{-243}\). The original
[query budget](prime_norm_budget.md) allows 95,662,144
exact queries in total and requires far more than one
hit. This rules out spending it on these low-residue
direction guesses. Computation on the high bits, tests
combining many directions and queries that reveal more
than emptiness are outside this bound.

