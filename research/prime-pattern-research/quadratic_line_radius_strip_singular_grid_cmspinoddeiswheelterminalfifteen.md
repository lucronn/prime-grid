# A terminal contraction at discriminant minus fifteen

## Scope and independent checks · 2026-12-19

Test the slope-three recurrence from the
[joint trace study](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
on the **actual terminal coefficient** of the
[pooled ordinary reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Can one eliminate the auxiliary square index before
expanding the remaining series? If the resulting
test is cheap for large slope moduli, bound the
chance of seeing any solution at those moduli.
Keep all real clipping and sieve constraints on the
original input. A translated internal coefficient
need not obey the wheel.

Use \(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d\).
The odd wheel \(M_0\), including five, has bit
length at most 6,169,758. Each retained norm
\(N=h^2-2t^2\) satisfies
\[
 t=1\bmod4,\quad |2t|<h,\quad
 N=D-1\bmod2D,\quad N=1\bmod3,\quad (N,M_0)=1,
 \qquad 2^{2K-133}<N<T^2/2 .
\]
Cancel repeated norms of even multiplicity in an
ordinary parity query. The remaining set \(\mathcal N\)
has at most \(2^{24}\) members. The results apply to
every subinterval after clipping.

Over the binary field put
\[
 A(x)=\sum_{s>0\ {\rm odd}} x^{s^2},\quad
 B(x)=\sum_{u>0,\ (u,15)=1} x^{u^2},\quad
 B_o(x)=\sum_{j>0,\ (j,30)=1} x^{j^2}.
\]
Write \(H_{\rho,Q}\) for the series of positive odd
pairs at energy \(r^2+6z^2\), with \(3\nmid r\) and
\(r=\pm\rho z\bmod Q\) for dyadic \(Q\ge4\). This
notation **includes** the selector at three. Let
\(H_{\rho,Q}(N)\) denote its coefficient, zero for
nonpositive \(N\). The [positive form](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
ensures that all exponents lie in \(7\bmod24\).

## The apparent cost of the next step

The two children of slope three modulo \(P\) are
\(3,P-3\) up to sign modulo \(2P\). For
\(X=q E(q^{24})\), Jacobi's cube gives
\(X^3=A(q^3)\), hence by Frobenius
\(X^{6P^2}=A(q^{6P^2})\). Thus the proposed
\(H_{3,4P}=X^{6P^2}(H_{3,2P}+H_{3,P})\)
would ask for
\[
   \sum_{N\in\mathcal N}\sum_{s>0\ {\rm odd}}
                H_{P-3,2P}(N-6P^2s^2).                     \tag{1}
\]
A small count of monomials in \(X\) does not
price this operation.

For \(\sqrt D\le P=2^p\le D\), each initial norm
has more than \(2^{48830170}\) **private addresses**
in (1), even after requiring the original wheel and
dyadic conditions inside this sublist. Take odd
multiples \(s\) of \(M_0\) below \(2^{K-p-70}\).
There are at least \(2^{48830171}\) such multiples
since \(K-d=55000000\). The decreased norms exceed
\(2^{2K-134}\), still of qualifying size, and agree
with \(N\bmod6DM_0\). A collision with another request
at any dyadic scale \(P'\) satisfies
\[
              (Ps)^2-(P's')^2=(N-N')/6.
\]
For \(N=N'\) the odd indices force identical scales
and indices. Otherwise the number of collisions
against that family is at most
\(\tau(|N-N'|/6)<2^{23000000}\) by the
[short divisor estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md).
There are fewer than \(2^{53}\) norm and scale
choices even allowing all positive competing indices
and all dyadic scales with positive residual energy.
The lower counts distinct formal addresses.
It gives no lower on how many of their bits are one.

## A direct change on the positive pairs

At slope three modulo \(Q\) fix the relative sign
of \(r,z\) making \(r=3z\bmod Q\). This sign is
unique since \(Q\nmid6z\). The difference cannot
vanish since \(3\nmid r\). Choose the simultaneous
sign to make \(j=(r-3z)/Q>0\). Put \(y=5z+Qj\).
Then
\[
 5N=3y^2+2Q^2j^2,\qquad
        z=(y-Qj)/5,\qquad r=(3y+2Qj)/5.                      \tag{2}
\]
At \(N=7\bmod24\), \(y\) is odd and \(3\nmid j\).
If \(5\nmid j\), exactly one sign of \(|y|\) gives
\(y=Qj\bmod5\) and both inverse coordinates are
odd, nonzero and integral, with \(3\nmid r\).
When \(5\mid j\) both signs give integral coordinates.
They correspond to two distinct positive pairs since
the signed choice making \(j>0\) is unique. Their
parities cancel. This proves even for \(5\mid N\)
that
\[
           H_{3,Q}(N)=[q^{5N}] A(q^3)B(q^{2Q^2}).            \tag{3}
\]
For \(Q=P\), restricting \(j\) to odd picks precisely
\(H_{P-3,2P}(N)\) and replaces \(B\) by \(B_o\).
The residue \(5\mid j\) matters in (1) since five
can divide a translated norm even when excluded at
every original point.

## Exactly contracting the auxiliary square

The identity needed at the terminal degree is
\[
                         B_o(x)A(x^{15})=B(x^{16}).          \tag{4}
\]
For a term on the left let
\(\alpha=(j+s\sqrt{-15})/2\). Its norm is
\((j^2+15s^2)/4=2^a m\) with \(a\ge1\),
\(m\) odd and \((m,15)=1\). Use the maximal
order of discriminant \(-15\), whose only units
are the two signs. The prime two splits as
\(\mathfrak p\overline{\mathfrak p}\), since
\(x^2-x+4\) splits simply modulo two. There is
no element of norm two. The element
\((1+\sqrt{-15})/2\) has norm four and is outside
\(2\mathcal O\), so one of the two primes has
principal square. Both prime classes are therefore
the same nontrivial class of order two. The
Minkowski bound \(2\sqrt{15}/\pi<3\) shows these
and the identity exhaust the class group.

An even-norm generator outside \(2\mathcal O\)
has odd numerator coordinates. Indeed integer
coordinates \(u+v\sqrt{-15}\) of even norm
have \(u,v\) of the same parity, hence lie in
\(2\mathcal O\). Conversely odd numerator
coordinates preclude divisibility by two.
Conjugation and whole sign turn the four signed
choices for each positive pair into a single
ideal divisible by \(\mathfrak p^a\) with no
factor \(\overline{\mathfrak p}\). After taking
out \(\mathfrak p^a\), the count is the number
of ideals of norm \(m\) in class
\([\mathfrak p]^a\). This is a bijection since
each principal product has generators differing
only by a unit, and \(m\) prime to fifteen enforces
the two odd-prime exclusions on \(j\).

Conjugation preserves this specified class.
Its fixed ideals are rational because ramified
primes are absent. There is exactly one when
\(m\) is square and \(a\) is even, and none
otherwise. These are exactly the exponents
\(4\cdot2^a m=16u^2\) with \(u>0,\ (u,15)=1\).
Every exponent on the right has this shape,
proving (4).

For each \(N\) in (1) the whole inner sum is now
\[
 \begin{aligned}
 [q^{5N}]\,A(q^3) B_o(q^{2P^2}) A(q^{30P^2})
 &= [q^{5N}]\,A(q^3) B(q^{32P^2})\\
 &= H_{3,4P}(N).
 \end{aligned}
\]
This proves the recurrence and eliminates all
the extra \(s\)-requests together. In particular,
the private-address lower applies only to a
reader which first enumerates the inner calls.
Alternatively, use a single common target
\(5N_*\) with shifts \(q^{5(N_*-N)}\) in
each expression, where \(N_*=\max\mathcal N\).
The same contraction works on the whole mask.

## When a slot becomes cheap

On an original slot, \(5\nmid N\) excludes \(5\mid j\)
in (2). Select one sign of \(y\) by \(y=1\bmod4\)
for enumeration. The congruence
\[
    y^2=5N/3\bmod 2Q^2
\]
then gives one class modulo \(Q^2\), since the
right hand side is one modulo eight. This uses
only an odd dyadic root. Each signed member in
\(|y|<\sqrt{5N/3}<T\) gives one exact test of
whether \((5N-3y^2)/(2Q^2)\) is a positive
square. On a hit the sign required in (2) can
be chosen afterwards. This takes at most
\(\lceil 2T/Q^2\rceil\) tests per position,
at most two for \(Q\ge 2^{K/2}\) and at most
one for \(Q\ge 2^{K/2+1}\).

For \(t_i=t_0+iS\) with \(Q\mid S\), the signed
root throughout the progression has the affine
form
\[
             y_i=y_0-\frac{10 t_0 S}{3y_0}i\bmod Q^2 .
\]
Indeed squaring gives the linear term of
\(5(h^2-2t_i^2)/3\bmod 2Q^2\). Both quadratic
terms vanish at that precision and the orientation
is unchanged. The denominator is odd. The
formula holds even when the retained real
interval starts later in the strip. It shares
a root and a slope across the entire clipped
request. Charge these operations, the range
checks, long squares and exact roots on every
surviving index. The complete series of all
slopes is still needed for the ordinary mark.

## How often this shortcut can contribute

One can bound the probability of **any** actual
positive representation in the cheap branch,
before parity. For fixed \(Q\) let \(\mathcal B_Q\)
be the set of reduced norms in the size range
having a slope-three representation. From (2),
\(0<j<2T/Q\) and \(0<|y|<T\). For each \(j\)
the equation modulo \(2D\) fixes the odd square
\(y^2\) and leaves at most four residues modulo
\(2D\). There are at most \(2T/D\) distinct
absolute values, since \(2D\mid T\). Thus
\[
                      |\mathcal B_Q|< 4T^2/(D Q).             \tag{5}
\]
The [centered ideal count and short-divisor bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlymass.md)
give at most \(\tau(N)/2\) signed positions per
norm, and
\[
 \begin{aligned}
 \sum_{\substack{N\le T^2\\N=D-1\bmod2D}}\tau(N)^2
 &\le 4\sum_{v\le T}d_{16}(v)
                  \left(\frac{T^2}{2Dv}+1\right)\\
 &\le 4\left(\frac{T^2}{2D}(1+\log T)^{16}
                         +T(1+\log T)^{15}\right)
 < 2^{434}\,\frac{T^2}D .
 \end{aligned}
\]
Here \(d_{16}\) counts ordered sixteen-factor
decompositions. Nonunit divisors contribute
nothing. The first inequality uses
\(\tau(N)^2\le4\sum_{v\mid N,v\le\sqrt N}d_{16}(v)\);
the last uses \(1+\log T<2^{27}\).
By Cauchy the number of possible signed positions
in (5) is below \(2^{217}T^2/(D\sqrt Q)\).

Each such position determines at most one start
at a fixed width, by signed strip division.
Every sampled width has population above
\(T^2/(2^{30}D)\). A union over at most 256
preassigned uniform starts therefore gives
\[
 \Pr(\text{any slope-three point modulo }Q)
                      <2^{255}/\sqrt Q .                     \tag{6}
\]
There is no assumption on primality, independence
within rows or GRH. The probability uses the
ideal uniform draws, with any rank rejection
charged separately. Since higher dyadic moduli
are nested, the same event bounds all of their
descendants and all clipped subqueries.
Already at \(Q=2^{800}\) this is below
\(2^{-145}\). At \(Q=2^{K/2}\) it is below
\(2^{-41622661}\). The fast terminal branch
is therefore almost always empty. Omitting
it as a heuristic would need its own loss
debit. No deterministic exclusion follows.

### Allow the slope to be chosen after looking at the starts

For \(4\le Q\le T\), allow every paired slope
\(u/v\bmod Q\) with odd \(1\le u,v\le B_0\),
where \(B_0\) is a positive integer. At a hit
choose signs with \(v r-u z=Q b\), and put
\[
  C=u^2+6v^2,\quad y=ur+6vz,\qquad
                  CN=y^2+6Q^2 b^2 .
\]
Here \(y\) is odd, \(0<|y|<2B_0T\) and
\(|b|<B_0T/Q\). For each absolute \(b\),
\(y^2\bmod 2D\) is prescribed, giving at most
\(4 B_0 T/D\) positive absolute values.
Including \(b=0\), fewer than or equal to
\(2 B_0 T/Q\) choices of \(|b|\) suffice.
Across at most \(B_0^2\) slope pairs the union
of possible norms therefore has size at most
\(8 B_0^4 T^2/(D Q)\). Apply Cauchy to this
union once, as in (6), to get the upper
\[
             2^{256} B_0^2/\sqrt Q
\]
for even one such solution anywhere on the
preassigned schedule. In particular at
\(Q=D,\ B_0=2^{27872461}\) the upper is
\(2^{-145}\). This includes all signed
orientations, imprimitive choices of the
two multipliers and solutions on the exact
line \(v r=u z\). Allowing a known short
rational representative for the slope cannot
generally locate the missing solutions.

## Independent replay and interpretation

Test (2) with all original sign choices, the
two odd residue classes of \(j\) and examples
with \(5\mid N\). Include nonunit translated
norms in (1). Compare (4) against direct sums,
including nonsquare powers of two times odd
squares and odd parts divisible by three or
five. At each small \(P\), compare all physical
positions of clipped miniature masks with
(3), the uncontracted expression, the common
shift product and the signed-root test. A
wrong sign convention at five or removal of
the second branch should fail. Check the affine
step when \(Q\mid S\) and deliberately beyond
the precision supported by \(S\). Reject an
exact identity at any mismatch.

These are paper bounds with no timed arithmetic
or fitted parameters. The proof eliminates the
auxiliary convolution and the direct normalized
root tests are cheap at large \(Q\), where (6)
also rules out substantial discovery probability.
No measured reduction follows for the full
23-answer acquisition budget or the
[direct 50% estimate](quadratic_line_radius_strip_singular_grid_shortscan.md)
of 202,324–232,570 single-T4 years. A further
test would need to combine slopes with large
rational representatives before solving the
individual norm equations.
