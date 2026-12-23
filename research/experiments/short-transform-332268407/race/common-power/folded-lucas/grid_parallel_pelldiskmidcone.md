# How many rows can one rational symmetry pair?

For the [quadratic progression](grid_parallel_pelldiskmidnine.md),
consider rational linear maps preserving \(x^2+8y^2-z^2\).
Fix the coefficient \(c/d\) of z in the new z coordinate, in lowest
terms with \(d>0\) and
\[
 \max(|c|,d)\le 2^{27682717}.
\]
Apart from maps preserving z up to sign, **all maps with that same
coefficient together can link at most one unordered pair of row
indices**. Both c and d must be odd. Maps mixing z with just x or
just y cannot link distinct rows. The statements allow arbitrary
subsets of the progression.

The [replay](grid_parallel_pelldiskmidcone.py) gives a test for the
possible pair using one modular root and integer arithmetic. It visits
neither the y coordinates nor the list of indices. The test is
necessary for a symmetry, and does not evaluate a row's parity.
A method varying the coefficient for every pair or summing without
pairing could have a different cost.

## One square condition

Write \(Q=t^2=2^q,\ q=166096406,\ L_i=5+50i,\ h_i=2t-L_i\).
The points have \(z=t h_i\) and
\[
 x^2+8y^2-z^2=(Q-5)^2.
\]
In the original positive-pair test the two coordinates here are
scaled by five. Allow all rational points for the argument. Put
\(L=\max L_i<2^{33}\). If the last row of an isometry is
\((a,b,c)/d\), with a and b possibly rational, the dual quadratic
form gives
\[
 8a^2+b^2=8(c^2-d^2)=D.
\]
At \(|c|=d\) we have \(a=b=0\), which leaves the index fixed if
the new z is positive. Otherwise put \(H=|c|>d\). The proof uses
\[
 t>2^{16}H^3 L,\qquad t>2HL^2,                                  \tag{1}
\]
both satisfied at the stated height.

For a link \(i\to j\), \(ax+by=t(dh_j-ch_i)\).
Set \(W=|bx-8ay|\). Completing the square gives
\[
 \begin{aligned}
 W^2&=D(x^2+8y^2)-8(ax+by)^2\\
    &=D(Q-5)^2+8dQ F,\\
 F&=2c h_i h_j-d(h_i^2+h_j^2).
 \end{aligned}                                                   \tag{2}
\]
The rational W has integer square and hence is an integer. All
dependence on a and b has vanished from the right hand side.

## The real interval and the two residue classes

Let \(S=L_i+L_j,\ B=L_i L_j\). Then
\[
 F=8(c-d)t^2-4(c-d)t S+2(c+d)B-dS^2.
 \tag{3}
\]
The last two terms together are \(2cB-d(L_i^2+L_j^2)\), of
absolute value at most \(4HL^2<2t\). Put
\(\lambda=8(c-d)(c+9d)\). Subtracting \(\lambda Q^2\) in (2)
leaves \(D(25-10Q)\) plus \(8dQ\) times the last three terms
of (3). The term \(-4(c-d)t S\) has magnitude at least \(8t\).
Since \(D<8H^2\), (1) gives
\[
 40tQ<|W^2-\lambda Q^2|<256 H^2 L t Q.
\]
The difference has sign opposite to \(c-d\), independently of
the indices. In particular, for \(w=W/Q\) we need
\[
 |w^2-\lambda|<\epsilon=256H^2L/t<1/(256H).
 \tag{4}
\]

On the other hand \(W^2=25D\bmod 8Q\). Thus \(e=v_2(D)\) is
even and the odd part of D is one modulo eight. If c and d had
opposite parities, e would be three. They are therefore both odd.
Exactly one of \(c-d,c+d\) has valuation one and the other has
absolute value at most \(2H\), giving \(g^2=2^e\le32H\).
After dividing out \(g^2\), the odd roots coincide up to sign
modulo half the remaining modulus. Thus the possible W lie in
two opposite classes modulo \(4Q/g\).

If two nonnegative values \(w_1,w_2\) meet both requirements then
either \(g(w_1-w_2)\) or \(g(w_1+w_2)\) is an integer. In the
first case \((w_1-w_2)^2\le|w_1^2-w_2^2|<2\epsilon\), forcing
equality of the two values. In the second case
\[
 |(w_1+w_2)^2-4\lambda|
 \le 2|w_1^2-\lambda|+2|w_2^2-\lambda|+(w_1-w_2)^2
 <6\epsilon<1/g^2.
\]
This forces \(w_1+w_2=2\sqrt\lambda\), impossible since both
are strictly on the same side of \(\sqrt\lambda\).
Negative \(\lambda\) already fails (4).

If \(D=R^2\), there are no links. The two classes are
\(\pm5R\bmod 4Q/g\). Subtract the matching signed representative
from W, obtaining V with \(gV/Q\) integral. As \(W<13HQ\) by (4)
and \(R<3H\), the squared value changes by less than \(615H^2Q\).
So \(|V^2/Q^2-\lambda|<2\epsilon<1/g^2\), forcing equality, while
the lower bound \(40tQ\) rules it out. In particular \(a=0\)
is impossible. If \(b=0\), D is eight times a rational square,
contradicting even e.

## Recovering the indices

Lift one odd root of \(25D/g^2\) modulo \(8Q/g^2\), multiply by g
and use both signs modulo \(4Q/g\). In each class take the nearest
representative to \(\lfloor Q\sqrt\lambda\rfloor\). This includes
any possible W since (4) gives \(|w-\sqrt\lambda|<\sqrt\epsilon\).
The [inverse-root lift](grid_parallel_pelldiskprune.py) doubles the
working precision up to a one-bit adjustment.

Read F from (2). By (3) the nearest integer to
\[
 \frac{8(c-d)t^2-F}{4(c-d)t}
\]
is S. Equation (3) then gives B since \(c+d\ne0\). Test the two
roots of \(X^2-SX+B\) for membership in the progression. Thus
the unique W determines the unordered pair, even if many different
rational isometries have that same \(c/d\).

At \(q=94,102\) the replay compared this procedure with direct
integer-square checks for all reduced ratios of height at most
32 with \(|c|>d\), on 12 and 16 indices respectively. All 138,244
pair tests across 1,292 ratio cases failed the square condition.
The recovery formula returned the original indices on every
unfiltered right hand side of (2). As a positive control at \(q=14\),
five actual points gave eight rational reflections between distinct
indices. Direct computation verified (2) for all eight. These small
reflections are outside the height regime (1).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidcone.py
~~~
