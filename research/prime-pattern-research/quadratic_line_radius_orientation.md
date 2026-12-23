# A divisor selector from trailing bits

## Protocol · 2026-12-18

Use the [complete radius](quadratic_line_radius.md).
For \(X=2^m,\ A=X-1,\ N=A^2-Xw^2>0\) with \(w=Lu t\)
odd, try the **same** set
\[
     D=\{2^\lambda(4j+1)\pm1:\lambda\ge2,\ j\ge0\}
\]
at every label. Require exactly one member of each
divisor pair, including the trivial pair. Check all
four self-inverse residues modulo \(X\). Exhibit
counterexamples when the endpoint or the low word is
dropped. On the 65 nonempty miniature batches with
\(k=4,\ldots,9,\ L=1,7,\ u=1,3,\ldots,11\) compare
all pairs with ordinary divisor counts and the
32-bit word with independent ideal points after the
content sign. Test incorrect omission of the sign.

* Express the indicator series over the binary field by
  an Artin–Schreier equation. Evaluate every prefix ending
  at \(2^s-1\) by a Frobenius sum and compare with literal
  terms at \(3\le s\le12\) and all nonzero phases in
  degrees three and four, plus the decoder phase. Include
  the phase one, a full orbit trace, a partial orbit and
  both top boundary terms. Require failure on dropping
  either boundary.
* For odd cofactor dilations test replacing every clipped
  prefix by a single full dyadic prefix and cyclic folding.
  Check the ordinary coefficients on the entire odd
  interval at \(s=5,\ldots,10\). Check complete unit
  cycles at every phase of orders dividing 9, 25, 49
  and 225 by exact polynomial reduction. Predict survival
  only at the radical of the period.
* Count independent clipped inputs on primitive phases
  before dilation and after actual dilation with the
  dyadic word imposed. Target ranks above \(2^{166095300}\)
  and \(2^{166094400}\), respectively, including both
  unit restrictions. Test disjoint differences and
  single-term rows modulo cyclotomic polynomials on
  miniature squares. Include the cost of generation,
  clipping and cancellations after summation. One
  low-priority thread, tiny arithmetic and exponent
  bounds only. No prediction sets, cloud or GPU.

## An exact orientation at every slope

Write \(m=166096417,\ X=2^m,\ A=X-1\) at the
target. For the argument \(m\ge5\) suffices. For
odd \(d>1\), take \(\epsilon=\pm1\) congruent
to \(d\bmod4\). Write
\[
      d=\epsilon+2^\lambda v,\qquad v>0\text{ odd}.
\]
Then \(d\in D\) exactly when \(v=1\bmod4\).
The set omits 1. Its definition uses the first
two bits of the odd part of \(d-\epsilon\).

For \(N=A^2-Xw^2>0\) with \(w\) odd,
\[
           0<N<A^2,\qquad (N-1)/X=X-2-w^2=5\bmod8 .
\]
Any positive square root would be below \(A\)
and congruent to a root of one modulo \(X\).
The roots are \(1,A,X/2-1,X/2+1\), by the
valuations of the two consecutive even neighbors
of an odd integer. The last two have
\((d^2-1)/X=X/4\pm1\), incongruent to 5
modulo eight. This proves nonsquareness and
excludes 1 as a label.

Let \(de=N,\ d<e\). The factors are inverses
modulo \(X\). If \(d\) is outside the four
self-inverse residues, then \(2\le\lambda\le m-2\)
and
\[
            e=\epsilon-2^\lambda v\bmod 2^{\lambda+2}.
\]
Indeed \(2\lambda\ge\lambda+2\). The odd
parts for \(d,e\) are negatives modulo four.
Exactly one factor is selected.

For a self-inverse residue use \(d<A\). If
\(d=X/2\pm1\), then \(e=d+jX\) for \(j>0\).
Since \((d^2-1)/X\) and \((N-1)/X\) are both
odd, \(j\) is even. But already
\[
       (X/2-1)(X/2-1+2X)>A^2 .
\]
This leaves only \(d=1,\ e=N\), where \(N\)
is selected with \(\lambda=m\). Thus over the
integers, without any restriction on common content,
\[
                \boxed{\ \sum_{d\mid N}[d\in D]=\tau(N)/2\ } .
\]

At \(X=32\), the pairs \((15,47),(17,49)\)
give the two interior fixed residues below \(A^2\)
when the low word is changed. The prime 97 has
both 1 and 97 unselected. Above \(A^2\), the pairs
\((15,79),(17,145)\) have both members selected
even though their products are \(1+X\bmod4X\).
The pair \((15,79)\) even gives
\((de-1)/X=37=5\bmod8\).

For \(P=(Lu)^2\) and \((A,Lu)=1\), every
divisor and cofactor of \(N_t=A^2-XPt^2\) is
a unit modulo \(P\). If the gcd exceeds one,
all these labels are composite. On the full
target wheel \((A,Lt)=1\), so the
[content sign](quadratic_line_fourth.md) multiplies
the divisor bit by \([\gcd(A,u)=1\bmod4]\) to
give the odd-coordinate bit. In the miniature
controls use \(\gcd(A,Lu t)\) separately at
each label. The [square-tail debit](quadratic_line_radius.md)
already counts every composite with the divisor bit.

## Exact finite endpoint and trace

Write \(D(q)=\sum_{d\in D}q^d\) over characteristic two
and \(V=q/(1+q^4)\). Each progression contributes a
geometric series, giving
\[
 D(q)=(q^{-1}+q)F(q),\qquad
 F(q)=\sum_{\lambda\ge2} V^{2^\lambda},\qquad
 D(q)^2+(q^{-1}+q)D(q)=\frac{q^2}{(1+q^4)^3}.
\]
Indeed \(F^2+F=V^4\). Equivalently with
\(x=1/(1+q)\) and \(y=F+V+V^2+x^2+x\), the
equation becomes \(y^2+y=x^3+x\). The **indicator**
is algebraic. The desired divisor coefficient needs
the additional sum over odd cofactors,
\[
       \tau(N)/2\bmod2=[q^N]\sum_{r\ {\rm odd}>0}D(q^r).
\]

Fix \(Y=2^s,\ s\ge3\). For a nonzero phase
\(\zeta\ne1\) put \(V_\zeta=\zeta/(1+\zeta^4)\).
The prefix polynomial evaluated at this phase is
\[
 \begin{split}
 D_{<Y}(\zeta)
  =(\zeta^{-1}+\zeta)\left[
    (1+\zeta^Y)\sum_{\lambda=2}^{s-2}
       V_\zeta^{2^\lambda}+\zeta^{Y/2}\right]
       +\zeta^{Y-1}.
 \end{split}
\]
For \(\lambda\le s-2\) there are exactly
\(Y/2^{\lambda+2}\) terms of each sign. At
\(\lambda=s-1\) only the pair \(Y/2\pm1\)
remains, and at \(\lambda=s\) only \(Y-1\).
At \(\zeta=1\) all the pairs cancel, leaving 1.
This avoids evaluating a singular denominator.

In a field of degree \(e\) over the binary field,
divide \(s-3\) by \(e\). The parity of the
quotient multiplies the absolute trace of \(V_\zeta\).
Add the remaining Frobenius powers starting with
\(V_\zeta^4\). One evaluation in a supplied field
can use \(O(e)\) squarings and additions, a constant
number of inversions and products, and no table
of the \(Y\) coefficients. For \(s=2m\) and
\(e\mid m-1\), the sum from \(\lambda=1\) through
\(s-2\) consists of an even number of complete
orbits. Removing its first term leaves \(V_\zeta^2\).
Also \(\zeta^Y=\zeta^4\), giving
\[
               D_{<X^2}(\zeta)=\frac{\zeta^3}{1+\zeta^2}
                   \qquad(\zeta\ne1).
\]
This includes the 32-bit decoder field because
\(32\mid m-1\).

The condition already fails for a primitive
\(P\)-th root at the target. The wheel contains
65,537, whose square divides \(P\). The order
of two modulo that square is \(32\cdot65537\),
since \(2^{16}=-1\bmod65537\) and
\(2^{32}-1=65535\cdot65537\). But
\(m-1=25658\bmod65537\). Even
\(\zeta^Y=\zeta^4\) fails on that primitive
phase. The [degree estimate](quadratic_line_radius_jet.md)
also applies to every primitive \(P\)-th root
since \(u\mid P\).

## What cancels among odd dilations

For \(dr<Y\) the input of dilation \(r\) ends
at \(\lfloor(Y-1)/r\rfloor\). Using the entire
dyadic prefix for each odd \(r<Y\) and folding
modulo \(q^Y-1\) gives **one at every odd index**.
Each odd \(d\) permutes the odd residues by
multiplication, and \(D_{<Y}(1)=1\). This loses
the upper boundary on \(dr\).

Some complete cycles admit an exact cancellation.
Fix a unit \(d\bmod P\) and a phase \(\zeta\) of
odd order \(e\mid P\). Along \(P\) consecutive
terms of a progression in \(r\) with dyadic step,
retain just the units modulo \(P\). The sum of
\(\zeta^{dr}\) over this set is
\[
           \frac{\varphi(P)}{\varphi(e)}\mu(e)
          =[e=\operatorname{rad}(P)]\quad\text{in characteristic two}.
\]
Reduction of the unit group has equal fibers, and
the sum over units of \(e\) is \(\mu(e)\) by
inclusion and exclusion. For squarefree \(e\)
the quotient of totients is even if any prime of
\(P\) is omitted. This also handles \(e=1\).
In particular at primitive phases of the square
\(P>1\) complete unit cycles vanish. The step
must be coprime to \(P\), and a remaining partial
cycle requires its own computation.
For the actual exponent \((A^2-dr)/X\) along
one residue class \(dr=1\bmod X\), multiply the
complete-cycle result by \(\zeta^{A^2 X^{-1}\bmod P}\).
Indeed the remaining exponent rescales \(d\)
by the unit \(-X^{-1}\bmod P\).

## How many clipped polynomials survive

Here \(Y=X^2\), \(m=166096417\) and
\(P>X/2^{28}\) by the complete radius. Work in
the quotient by the binary cyclotomic polynomial
\(\Phi_P\). Since \(P\) is odd, this tests values
at **all** primitive phases, including every
Frobenius orbit. A polynomial with nonzero terms
spanning fewer than \(\varphi(P)\) degrees survives
there after dividing by a monomial. The same
argument proves independence of disjoint nonempty
supports fitting jointly in such an interval.

### A short-interval unit estimate

There are \(v=\omega(P)<2^{23}\) distinct prime
divisors. Charge the 41,003 wheel primes, at most
\(2^{16}\) small primes in \(u\), and fewer than
\(82292746/16\) larger ones. Ordering the odd primes
gives
\[
     \varphi(P)/P\ge 1/(v+1)\ge2^{-23},\qquad
     \sum_{p\mid P}1/p\le\tfrac12\log(2v+1)<9 .
\]
In any \(M\ge2^{980}\) consecutive terms of a
progression with step coprime to \(P\), **more
than \(M/2^{24}\) are units**. Truncate inclusion
and exclusion at odd order 41 for a lower bound.
The next elementary symmetric sum is at most
\(9^{42}/42!<2^{-30}\). Rounding the progression
count for each product of primes costs at most
\(42\cdot2^{41\cdot23}<2^{949}\) in total.
Thus the lower bound is
\(M(2^{-23}-2^{-30})-2^{949}>M/2^{24}\).

### Before the substitution by \(r\)

For odd unit cofactors \(r\), consider the clipped
inputs
\[
           B_r(z)=\sum_{\substack{d\in D,\ (d,P)=1\\
                                   d\le (Y-1)/r}}z^d .
\]
Take \(T=X/2^{513}\) and
\(T\le r<T+2^{m-1078}<2T\). There are more
than \(2^{m-1078-1-24}\) odd units here. Consecutive
such cutoffs differ by at least \(2^{1024}\), since
the unrounded gap exceeds \(2(Y-1)/(2T)^2\).
Each difference interval contains a unit
\(d=3\bmod16\), hence a member of \(D\), by
the unit estimate with step 16.

All differences together span fewer than
\[
           Y\,2^{m-1078}/T^2+1=2^{m-52}+1
                           <\varphi(P)
\]
degrees. These successive polynomial differences
have disjoint supports. The input family therefore
has rank above **\(2^{166095313}\)** even after
restriction to the primitive phases. This counts
distinct polynomial inputs before replacing \(z\)
by \(z^r\). A single univariate endpoint formula
can still describe many different inputs.

### With the actual dilation and dyadic section

For each odd unit \(r\), now take the full row
\[
 T_r(z)=
   \sum_{\substack{d\in D,\ (d,P)=1,\ dr<A^2\\
                    dr=1\bmod X}} z^{(A^2-dr)/X}.
\]
For a primitive batch the coefficient at \(Pt^2\)
of the sum of these rows is precisely the divisor
bit. Terms at \(dr=A^2\) have no positive slope.
Let \(d_0\) be the smallest member of \(D\)
coprime to \(P\). The first \(2^{980}\) terms
of \(3+16j\) give \(d_0<2^{985}\).
Take
\[
       \frac{A^2}{d_0+1}<r<\frac{A^2}{d_0},
       \qquad r=d_0^{-1}\bmod X .
\]
Only \(d_0\) can contribute. The open interval
has length \(A^2/(d_0(d_0+1))>X^2/2^{1972}\).
Take \(2^{m-1975}\) consecutive progression terms
in it, then retain the units. Their distinct
monomial exponents span less than
\(2^{985+m-1975}<\varphi(P)\), since advancing
by \(X\) changes the exponent by \(d_0\).
This proves rank above **\(2^{166094418}\)** for
the actual rows on primitive phases.

These ranks price materializing a basis of all
rows. Streaming one bit per basis element would
take over \(2^{166095246}\) and \(2^{166094351}\)
years respectively at 320 decimal GB/s. They give
no lower bound of that size for summing the rows
directly. In particular the second witness uses
only \(d_0\). At the requested labels its entire
contribution can be tested by divisibility by
\(d_0\) and the two endpoint comparisons, one
test per slope once \(d_0\) is known. A faster
approach needs to combine many distinct divisors
while respecting the boundary. The finite trace
simplification alone gives no discovery discount.
For instance the last \(2^{m-1975}\) progression
terms before the upper endpoint give positive
exponents at most \(d_0\,2^{m-1975}<P\). This
whole independent subfamily can miss every requested
coefficient after projection.
The [complete-radius budget](quadratic_line_radius.md)
allows 17,950–20,120 seconds per weighted batch
after preparation, decoding, reserve, proof and
independent replay. Direct testing remains at a
projected 455,418–683,154 T4-years for half odds.

## Replay

The [single-thread replay](quadratic_line_radius_orientation.py)
checked 5,533 divisor pairs at 1,528 miniature labels.
The sign correction recovered every word. Omitting
it changed 21 labels and 12 of 65 words. All 230
finite endpoints passed, including 20 evaluations
at one, plus 23 checks using the target exponent
reduced by orbit length. Dropping the upper pair
changed 210 answers and dropping the last monomial
changed all 230.

The rectangular fold used 175,728 product visits
and changed 490 of 1,008 odd coefficients.
All 54 complete unit-cycle reductions passed.
At \(X=512,2048,8192\) and square periods with
roots \(3,5,7,11,15,17,31,37\) the miniature
rank checks used odd units in \((X/4,X/2)\)
for the first comparison and the single-divisor
interval above for the second. Each took a span
below \(\varphi(P)\). The binary reductions
confirmed 303 independent nonempty differences
and 1,538 independent filtered rows across the
separate matrices.

The M4 used .48 CPU seconds, .61 wall seconds
and 59,670,528 bytes peak RSS. These are small
arithmetic checks. A second prime-researcher checked
both rank arguments and the phase shift above
independently.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_orientation.py
~~~
