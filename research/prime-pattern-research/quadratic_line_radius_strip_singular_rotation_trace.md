# A dyadic rotation trace on the complete ternary row

## Protocol · 2026-12-19

Test a forward shortcut for the actual unweighted scalar
\([q^A]F(q)^5 F(q^B)\), where \(F\) is the odd-square
series and \(B=3H^2\). Try dividing the center by four
repeatedly, transporting the condition \(H\mid u\)
through two rotations each time. Predict that the resulting
trace is exact but overlapping hits, which could cancel
in pairs, are rare on the actual random centers. Check
also whether fixed rational or cubic changes of coordinates
can pair terms at distinct parameter positions.

* Use \(H=3^b\) for \(b=1,2,3\) and \(j=1,\ldots,5\)
  divisions, then fresh \(b=4,j=6\). Take every
  \(A=4^j m\) with \(8\mid m,\ 0<m\le1024,\ A=1\bmod9\).
  Compare exact multiplicities at every positive position
  with direct odd squares, and both marker parities with
  divisor counts. Track multi-hit terminal points and
  test the prediction that discarding one sign branch
  somewhere changes the scalar.
* Check distinct plane recovery through depth 10.
  At \(B=27\), compare the resultant for the proposed
  cubic branch \(T^3=x,\ x'=x+2BT\) with exact cube
  and norm tests for odd \(1\le x\le125\) and odd
  \(1\le t'<t\le31\). Require both exceptional hits
  and misses. Reject a proposed identity on any
  discrepancy. Use one low-priority thread, tiny integer
  controls and rational log bounds for production sizes.

## The two rotations

Use the [actual one-pole centers](quadratic_line_radius_strip_singular_port.md)
and [pure-power wheel](quadratic_line_radius_strip_singular_witness.md).
Set
\[
 H=3^{104795157},\quad B=3H^2,\quad D=3^{69863447},
 \qquad Q(x,y,u)=x^2+4y^2+3u^2 .
\]
Each uniform draw is from more than \(2^{220686900}\)
centers with \(2^{48}\mid A,\ A=1\bmod D\) and
\(A<2^{332192831}\). The positive odd \(t<2^{19}\)
give exactly the 262,144 positive labels \(A-Bt^2\).
The desired parity counts the positive odd triples
of norm \(Q=A\) with \(H\mid u\), by taking \(u=Ht\).
The [earlier four-point pairing](quadratic_line_radius_strip_singular_orbits.md)
used \(A=8\bmod16\). The high dyadic valuation here
permits repeated division with a changed parameter.

For \(\sigma=\pm1\) define
\[
           T_\sigma(x,y,u)=(2y+3\sigma u,\ x,\ 2y-\sigma u).
\]
This multiplies \(Q\) by four. If \(32\mid A\),
every positive odd triple of norm \(A\) comes from
exactly one sign and one positive odd triple of norm
\(A/4\), taking absolute values at the output.
Indeed choose signs of the original \(X,U\) to give
\(X=U\bmod4\), up to simultaneous negation. Put
\(a=(X+3U)/4,\ d=(X-U)/4\). Then
\[
                a^2+Y^2+3d^2=A/4=0\bmod8 .
\]
Here \(Y\) is the original second coordinate. Since
\(Y\) is odd, \(d\) is odd and \(a=2\bmod4\).
Choose \(a>0\). The preimage is \((Y,a/2,|d|)\)
and the sign is that of \(d\).

Start with \(g_0(x,y,u)=[H\mid u]\) and set
\[
      g_{j+1}=g_j\circ T_+ + g_j\circ T_- .
\]
Each \(g_j\) is invariant under independent sign changes.
Changing the sign of \(x\) changes only the middle output,
and either other sign change permutes the two branches
up to output signs. Thus the absolute values can be
omitted when composing. For \(8\cdot4^j\mid A\),
the **integer** count is exactly
\[
        \sum_{x,y,u>0\ {\rm odd},\ Q(x,y,u)=A/4^j}
                            g_j(x,y,u).
\]
One can track each \(t\) separately by starting with
\([|u|=Ht]\). Production permits 22 steps on every row.

### Distinct parameter tests

The trace at depth \(j\) contains \(2^j\) tests
\([H\mid ax+2by+cu]\). Starting from \((0,0,1)\),
append a sign by
\[
              (a,b,c)\longmapsto(2b,a+c,\sigma(3a-c)).
\]
The new last two coordinates \(b',c'\) are odd, and
\(c'=-\sigma b'\bmod4\). The sign is recoverable even
up to an overall negation. Then
\(a=(b'+\sigma c')/4,\ b=a'/2,\ c=b'-a\).
All \(2^j\) rows are distinct up to sign, hence also
projectively distinct since \(3(a^2+b^2)+c^2=4^j\).

## Collisions on the sampled centers

Different tests could still hit at the same terminal
point and cancel modulo two. The following count treats
integral points on the actual rows, including all their
imprimitive representations. It uses neither the local
distribution of a ternary shell nor a prime-density
assumption.

Suppose two distinct words give hits at the same point.
Write \(T,T'\) for their matrices and let
\((x,y,Ht)\) be the signed output of the first. The
last coordinate of \(T'T^{-1}(x,y,Ht)\) is \(Ht'\)
with both \(|t|,|t'|\) positive odd below \(2^{19}\).
These two magnitudes may be equal. The third row of
\(8^j T'T^{-1}\) is integral since one inverse step is
\[
       (X,Y,U)\longmapsto
                 (Y,(X+3U)/8,\sigma(X-U)/4).
\]
Call the row \((a,b,c)\). At least one of \(a,b\)
is nonzero by projective distinctness, and
\(\max(|a|,|b|)\le2\cdot8^j\) by preservation of \(Q\).
The required line is
\[
                 ax+by=H(8^j t'-ct).
\]
If the line has any integral points, divide by
\(\gcd(a,b)\). Its three-adic valuation is below 45
since \(2^{67}<3^{45}\). The reduced right side
is therefore still divisible by \(D\).

Let \((a_0,b_0)\) be the primitive coefficients,
\(v=(-b_0,a_0)\) the direction. All integral points
are \(p+w v\) for integral \(w\). Modulo \(D\)
the offset \(p\) belongs to the span of \(v\), since
one coefficient is a unit at three. Furthermore
\(v_1^2+4v_2^2\) is a unit at three, as minus one is
a nonsquare there. Thus \(x^2+4y^2=A-Bt^2=1\bmod D\)
restricts \(w\) to at most two classes modulo \(D\),
by lifting simple square roots.

Put \(R=2^{166096416}\). Each coordinate has absolute
value below \(R\), so \(w\) lies in an interval of
length at most \(2R\). Since \(D>2^{110730943}\),
there are fewer than \(2(2R/D+1)<2^{55365476}\)
possible pairs per line, each determining \(A\).
Including all depths, the number of ordered pairs
of words is at most \(\sum_{j=1}^{22}4^j<2^{45}\).
There are fewer than or equal to \(2^{38}\) choices
of signed parameters. The probability of even one
such collision on any of the 50 uniform draws is below
\[
      2^{55365476+45+38+6-220686900}
                            =\boxed{2^{-165321335}} .
\]
The [sampling rule](quadratic_line_radius_strip_singular_budget.md)
rejects the incomplete final multiple, so accepted
draws are uniform. Although the two signs can cancel
often at tiny heights, this mechanism loses essentially
all of its opportunities at the production parameters.

## A bound for rational and odd-degree algebraic branches

Consider a proposed correspondence from a representation
at \(t\) to a representation at a different position
\(|t'|\ne|t|\). Allow either of the two
[equivalent markers](quadratic_line_radius_strip_other_forms.md)
at each end. Write \(\lambda,\lambda'\in\{1,3\}\) and
substitute the center before considering a branch:
\[
 A=x^2+4\lambda y^2+Bt^2,\qquad
 C=A-Bt'^2=x^2+4\lambda y^2+B(t^2-t'^2).
\]
Allow rational functions of \(x,y,A\), and even
coordinates \(f,g\) from one finite odd-degree extension
of \(K=\mathbb Q(x,y)\) after this substitution.
This includes towers of irreducible cubic steps.
The coordinates can be chosen separately for each
pair of positions and each choice of norms.

**Claim.** The target equation
\(f^2+4\lambda' g^2=C\) cannot be an identity in such
a field. The polynomial \(C\) is absolutely irreducible:
its homogeneous conic has rank three because the
constant is nonzero. In \(K(\sqrt{-\lambda'})\) the
valuation at this polynomial is invariant under
conjugation. Every quadratic norm thus has even
valuation, while \(C\) has valuation one. For an
odd-degree extension \(L/K\) the quadratic field
stays quadratic over \(L\). If the target equation
held, the norm of \(f+2\sqrt{-\lambda'}g\) from
\(L(\sqrt{-\lambda'})\) all the way to \(K\)
would be \(C^{[L:K]}\). Computing the norm through
\(K(\sqrt{-\lambda'})\) instead contradicts its odd
valuation.

For a branch presented by an irreducible equation
\(p(x,y,T)=0\) of odd degree in \(T\), write the
cleared target equation as \(G(x,y,T)=0\), with
the denominators nonzero on the branch. The resultant
in \(T\) is a nonzero polynomial by the claim. Its
degree in \(x,y\) is at most
\[
        (\deg_T p)\deg_{x,y}G+(\deg_T G)\deg_{x,y}p .
\]
It vanishes at every successful specialization.
For a rational branch use the cleared equation directly.
Exceptional cases where a presented denominator vanishes
can be supplied as additional branches.

Fix a menu before the uniform draw and let \(L_*\)
bound its **sum of polynomial degrees** at each ordered
pair and norm choice. Branch selection may inspect all
the inputs. A nonzero polynomial of degree \(d\) has
at most \(d\,|S|\) zeros on \(S^2\) for
\(S=\mathbb Z\cap(-R,R)\), by the grid root bound.
Each signed point at fixed \(t,\lambda\) determines
the center. The probability of any cross-position
match in the entire 50-row calculation is at most
\[
      L_*\,2^{166096417+38+2+6-220686900}
                    =\boxed{L_*\,2^{-54590437}} .
\]
This allows \(L_*=2^{54590000}\) while still giving
an upper bound of \(2^{-437}\). Pairing within one
position can remove some composite representations.
At a prime label either single marker has just one
positive pair by the Gaussian or Eisenstein ideal
count. The argument concerns correspondences producing
coordinates. A parity identity summing over an entire
fiber, or use of an even-degree extension, can avoid
the hypothesis.

### Degree and arithmetic cost

For a rational straight-line branch with arbitrary
rational constants, using \(d\) nonscalar products
or divisions after input, the cleared degree is at
most \(4\cdot 2^d\). Start with the input polynomials
of degree at most two, including \(A\), and keep a
common denominator for all registers. Linear operations
leave the degree ceiling unchanged. For a product
square the denominator, and for division multiply
it by the divisor numerator, updating all retained
registers. Either step at most doubles the ceiling.
Clearing the final quadratic equation costs at most
one more doubling. With \(2^b\) such branches a
necessary condition for even a half chance of **one**
cross-position image in the 50 rows is
\[
                       b+d\ge54590435 .
\]
This operation count is specific to rational arithmetic.
For scale, a branch-free design doing that many products
on every row at the provisional 6.6899224 ms per
full modular square would spend over 365,000 seconds
per row. The cost of a rational operation depends on
its operand sizes. This comparison is a sensitivity
calculation, with no measured correspondence engine.

## Finite checks and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_rotation_trace.py
~~~

The [replay](quadratic_line_radius_strip_singular_rotation_trace.py)
recovered every position's Gaussian multiplicity.
Both positive-square parities matched divisor pairs.
The omitted-sign control keeps only the positive
last sign. The terminal-point columns count residual
triples with exactly one or at least two surviving words.

| Test | Rows | Odd | Positions | Representations | One hit | Multiple | Omitted-sign errors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Initial | 216 | 71 | 2,636 | 2,753 | 210 | 558 | 77 |
| Fresh | 14 | 6 | 70 | 86 | 47 | 16 | 8 |

All 2,046 nonempty prefixes through depth ten had
distinct planes at their depth and recovered their
last sign. For the cubic test the cleared equation is
\(a+bT+cT^2=0\) with \(a=t'^2-t^2,\ b=4x,\ c=4B\).
Its norm is \(a^3+b^3x+c^3x^2-3abcx\). A noncube
cannot have a common root with its irreducible cubic,
and at a positive cube this quadratic has real roots
only. All 7,560 comparisons agreed. The exceptional
\((x,t,t')\) were \((1,11,3)\) and \((1,29,27)\).
The branch test checks the norm equation by itself.
One M4 run used .10 CPU seconds, .12 wall seconds and
18,432,000 bytes peak RSS. No production powers, model,
GPU or cloud. The probability bounds are counting
arguments independent of the reduced checks.

Even after the 22 divisions, \(m=A/4^{22}>2^{332192781}\).
The direct terminal sweep taking every odd \(y,u\)
with \(4y^2+3u^2<m\) and testing \(m-4y^2-3u^2\)
for a square includes both coordinates through
\(2^{166096388}\), at least \(2^{332192774}\) pairs.
One streamed bit per pair at 320 decimal GB/s would
already exceed \(2^{332192707}\) years. The rotations
give no price reduction for the [50-row budget](quadratic_line_radius_strip_singular_descent.md),
which allows 16,144,112–17,158,332 seconds for 50
scalars and one vector after decoding, position visits,
75 days of reserve and 90.23–101.97 modeled T4-days
for deterministic proof and independent replay.
The direct half-odds [comparison](quadratic_line_deep.md)
remains 252,934–253,125 projected T4-years. A decisive
follow-up would sum a correspondence without constructing
an individual mate, with an explicit parity formula
for the exceptional fibers.
