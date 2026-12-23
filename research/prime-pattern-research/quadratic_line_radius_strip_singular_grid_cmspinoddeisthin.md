# A shorter quadratic answer and a dyadic linear control

## Protocol · 2026-12-19

On the [forced-center law](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
keep the same positions, genuine-prime hypotheses, setup,
acquisition, proof and replay charges. Test an independent
random binary affine relabeling, three exact field moments
and 13–16 projected bits of the ninth moment, without count
parity. Resolve the first three moments by the ordinary
locator, then solve for competing quartets and check their
indices against a post-read sieve through \(2^{26}\).
Use one proof attempt. Predict 14 extra bits suffice
for a conditional floor above half. Reject on any failed
identity, cost omission or floor at most half. Test a cube
whose complement ambiguity survives forced one-root residues.

Check quartet completion, pair sums, trace filters and
independence modulo the true affine span by enumerating
the complete field of order sixteen and then all possible
completions of fixed normalized moments over the field
of order 256. Test the actual field on signed negative
and positive planted lists. Verify the wheel variance and
within-bin pair bounds on small complete wheels. Test a
linear-only control with a root and 10–12 adaptive low-bit
child reads using the unconditional two-prime upper bound,
including emissions at repeated reads. Enumerate small
supports and both child-choice outcomes. This is a test
of deterministic identities and conditional arithmetic,
with no fit or prime enrichment estimate. Use one local
low-priority core and no full-size sieves or powers.

### Refinement after the scalar calculation

A direct cubic bound on surviving competitors gives about
.50661 at 14 bits and .49319 at 13 bits. Before testing
quartets, refine the 13-bit prediction by compressing the
post-read survivor set to an initial binary segment for
an upper bound on its additive energy. Use the first two
positive deviations above the nominal wheel population
instead of a hard excess cutoff. Check all subsets in
dimension three, and complete compressed segments through
dimension five. Try 12 projected bits with the same proof.
For repeated dyadic emissions retain the smaller prefix
bound \(P_B\ge P_{26}>.115273116\).

## One address with 91 quadratic bits

On the [forced-center draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
the 91-bit answer below gives a **conditional .50147868**
floor, and 92 bits give .51382239. Both require the
proposed first two genuine-prime moment inequalities and
an affordable weighted coefficient evaluator. The second
construction below changes the required oracle to linear
weights at twelve adaptive dyadic addresses.

Write \(q=2^{26},\ n=43498705,\ w_i=i+2^{25}\).
Choose an independent uniform invertible binary affine map
\(w\mapsto Lw+r\) and use the images as elements of the
[previous field](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md).
For a separate uniform **nonzero** field element \(c\), read
\[
                 p_1,\ p_3,\ p_5,\ \operatorname{high}_t(c p_9),
             \qquad p_j=\sum_{\text{marks}}(Lw_i+r)^j .
\]
Here \(t=13\) gives 91 bits. All weights are still binary
quadratics, requiring at most 352 scalar monomials. For
two distinct ninth sums the chance of the same projection
is \((2^{26-t}-1)/(q-1)\le2^{-t}\). Use the post-read
survivor set \(S\) of original tags after selection at
three and removal of divisors at active primes through
\(2^{26}\). This filter uses the full center and start.

Try the [short locator](theta_decode.py) first, checking
that the nonempty list of at most three distinct nonzero
tags satisfies the entire answer and maps back into \(S\).
The first six powers including the three obtained by
squaring distinguish such lists. Indeed the symmetric
difference of two matching lists would give a nonsingular
Vandermonde system on at most six nonzero tags with all
weights one and all its sums zero. For one to three true
marks the chance any image is zero is at most \(3/q\).

If that step fails and \(s=p_1\ne0\), use the normalized
coefficients \(D,E_0,T\) of the [quartic calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md).
Enumerate the \(2^{26-t}\) possible ninth sums by filling
the missing bits and dividing by \(c\). Each has at most
two quartets, found by one binary solve and one quartic
split when \(T\ne0\). Check the vector and \(S\), choose
uniformly among all passing quartets and name one of its
members. Four genuine tags with \(s=0\) receive zero credit.

At four true tags with \(s\ne0\) we have \(T\ne0\). If a
short list satisfies all four **unprojected** sums, pad
it to four by zeros. Distinctness follows from \(T\ne0\),
so exactly one zero occurs. It must lie in the true or
the complementary quartet by the full quartic identity.
Those eight positions have probability at most \(8/q\)
of meeting zero under the translation. For a different
ninth sum the unique short competitor collides with
probability at most \(2^{-t}\). We charge \(8/q+2^{-t}\)
once across all counts. This permits omitting count parity.

### How many competing quartets are there?

All normalized completions of the three exact sums have
\[
 f_b(X)=(X^2+X+D)(X^2+b+D)+T.
\]
They are disjoint for different \(b\), since \(T\ne0\).
Take two roots with sum \(h\), so the other two have
sum \(1+h\). Put \(u=h(h+1)\ne0\). The factors are
\(X^2+hX+l,\ X^2+(1+h)X+m\). Comparing coefficients gives
\[
 l=(1+h)b+hu+D,\quad m=hb+(1+h)u+D,\qquad
 b^2+b=D+u^2+T/u .
\]
Thus each \(h\) can belong only to a quartet and its
translate by one. A quartet has six distinct pair sums,
since equality for disjoint pairs would force total zero.

Choose a second separation \(k\) from the same root and
write \(v=k(k+1)\). The product of the six pair sums is
\(T=uv(u+v)\). With \(z=v/u\) we have \(z^2+z=T/u^3\).
The following three absolute traces must vanish:
\[
    \operatorname{Tr}(T/u^3),\qquad
    \operatorname{Tr}(h^2 T/u^3),\qquad
    \operatorname{Tr}(D+T/u).
\]
For the second, \(\operatorname{Tr}(h^2(z^2+z))=
\operatorname{Tr}(uz)=\operatorname{Tr}(v)=0\). The third
uses the equation for \(b\) and \(\operatorname{Tr}(u)=0\).

Expand these three indicators in additive characters.
Each of the seven nonconstant terms uses a rational
function
\[
        R(h)=(a+b' h^2)T/u^3+c'T/u+c'D,\qquad
           (a,b',c')\in\mathbb F_2^3\setminus\{0\}.
\]
If \((a,b')\ne(0,0)\), at least one of zero and one is a
triple pole. The other is a triple pole, simple pole or
regular point since the numerator vanishes to order two
when it vanishes there. With just \(c'\) there are two
simple poles. There are no other poles. An odd pole rules
out an Artin–Schreier difference over the algebraic closure.
The smooth projective model of \(y^2+y=R(h)\) has genus
\(\tfrac12\sum_{\text{poles}}(1+\mathrm{ord}_{\rm pole})-1\le3\)
by the Artin–Schreier ramification formula. Hasse–Weil
bounds the absolute character sum over \(h\ne0,1\) by
\(6\sqrt q+3\), allowing the three omitted fibers including
infinity. Thus the total number of split quartets is at most
\[
           \frac{q-2+7(6\sqrt q+3)}{24}<2810540.
\]
The denominator combines eight character terms and six
pair sums per quartet with multiplicity at most two.

### Affine extensions and additive energy

Hold the center, start, genuine tags and their four
images fixed. The true quartet with nonzero XOR spans a
binary affine three-flat. In the normalized coordinates
the other four points on this flat are precisely the
complement, since translation by the total one exchanges
the lists. The seven nonzero directions are one and the
six pair sums. Every **other** quartet avoids the flat by
disjointness. Its pair differences avoid all seven directions
by the preceding pair-sum identity and distinctness. The
sum of any three of its points is the remaining point
translated by one and hence also outside the flat.
Consequently its first three points extend an affine basis
of the true flat by three independent points.

The inverse random affine map, still uniform among maps
agreeing on the true flat, sends that ordered triple to
one of \((q-8)(q-16)(q-32)\) extensions uniformly. Its
fourth point is prescribed by the original true XOR.
For \(S\) define the ordered additive energy
\[
        {\cal E}(S)=\#\{x_1,\ldots,x_4\in S:
                             x_1+x_2+x_3+x_4=0\}.
\]
A prescribed nonzero sum has at most this many solutions
by Cauchy–Schwarz on the pair counts. Any other quartet
has a different ninth sum, so the mean number of extra
survivors is bounded by
\[
        \theta{\cal E}(S),\qquad
        \theta=\frac{2810540}{2^t(q-32)^3}.
\]
This uses only linearity of expectation. Counting both
true and complementary lists gives conditional credit at
least \(1/(2+\theta{\cal E}(S))\) by Jensen, with the
previous short-list debit taken separately.

To bound energy at size \(m\), for any nonzero binary
vector \(v\) move singly occupied pairs \(\{x,x+v\}\)
to their smaller member. The transversal with the top
set bit of \(v\) zero is a linear subspace. For any four
cosets summing to zero in the quotient, a doubly occupied
coset leaves the number of lifts unchanged, even with
repeated cosets, since one lift choice fixes the XOR.
With all four singly occupied, the compressed lifts sum
to zero. Thus energy never decreases. Repeating any
nontrivial compression decreases the sum of the occupied
integers until the set is the initial segment, since any
gap below an occupied point admits such a move. For
\(m=H_0+b,\ H_0\) the largest power of two at most \(m\),
the energy of this segment is
\[
        H_0^3+6H_0b^2+{\cal E}([0,b)).
\]
This counts zero, two and four entries in the upper coset.
At \(m_0=11812120\) take \(H_0=2^{23}\) and bound the last
term by \(b^3\). Call this upper \(R_0\) and put
\(a=1/(2+\theta R_0)\). With \(k=(|S|-m_0)_+\), deleting
\(k\) points loses at most \(4k(m_0+k)^2\) solutions.
The tangent bound for the reciprocal therefore costs at
most \(4\theta a^2 k(m_0+k)^2\) in credit.

### Controlling the size after the read

The [prefix census](quadratic_line_radius_strip_singular_grid_shortscan.md)
has 1,978,665 active primes through \(2^{26}\). The lower
product numerator and its rounding width give
\(.115273116<P_{26}<.115274\). Their product uses at
most \(26\cdot1978665\) bits, leaving over 3,500,000
bits in the uniform start draw. Its distance to complete
CRT classes costs less than \(2^{-3500000}\) in success
probability. Work on the complete classes for this bound.

Conditional on a center, write \(\rho_y\) for the product
of the local survival fractions \(1-\nu/p\). At a forced
prime \(\nu=1\), elsewhere \(\nu=2\) except at further
prime divisors of the center where it is one. For a
fixed position, expand the joint survival with a second
position into the nonnegative constant \(1-2\nu/p\)
plus \(\nu^2\) congruence terms of weight \(1/p\) from
overlapping forbidden translates. The total coefficient
mass per prime is at most one and the complete mean is
\((1-\nu/p)^2\). Each product congruence modulo \(d\)
admits at most \(n/d+2\) selected positions. Thus
\(\mathbb E(|S|\mid y)=n\rho_y\) and
\(\operatorname{Var}(|S|\mid y)\le2n\), including the
diagonal in the second moment.

Set \(B=2^{20}\) and \(G<2.35570087076\) as in the
forced-center law. We have \(nGP_{26}<m_0\). The excess
\(\delta=(\rho_y-GP_{26})_+\) is bounded by the sum of
\(1/p\) over further active prime divisors of \(y\) above
\(B\), by telescoping products. The center slope is a
unit there, giving probability at most \(1/p+2^{-108648096}\)
per prime. Thus \(\mathbb E\delta<1.1/B\) by the integer
square tail, and \(0\le\delta\le1\). Consequently
\[
 \mathbb Ek\le\sqrt{2n}+1.1n/B<9374,\qquad
 \mathbb Ek^2\le4n+2.2n^2/B<4144000000.
\]
Using \(k\le n\), the expected tangent loss is at most
\[
       L_t=4\theta a^2\big(m_0^2\cdot9374+
                         (2m_0+n)\cdot4144000000\big).
\]

### Conditional floor

Use the [two proposed moments and charges](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
\(A=1.560503555,\ D_2=2.847288660,\ E=.003562818\)
and the four-prime zero-XOR bound \(Q=.000938885\).
For \(z\) genuine marks the polynomial
\[
        (3/4-a/8)z-(1/4-a/8)z(z-1)
\]
is at most one through three, equals \(a\) at four and
is nonpositive from five onward. Its value at zero is
zero. Pay the full expected tangent loss even though
it applies only at four. The resulting lower bound is
\[
  (3A-D_2)/4-E+a\big((D_2-A)/8-Q\big)
                       -L_t-8/q-2^{-t}-2^{-200}.
\]

| Bits | Credit \(a\) | Tangent loss, upper | Conditional floor |
|---:|---:|---:|---:|
| 90 | .20961888 | .000632901 | .48763552 |
| 91 | .29539643 | .000628428 | .50147868 |
| 92 | .37138264 | .000496659 | .51382239 |

Forced residues alone cannot universally break the
complement tie. Take \(i=63(a+64b+4096c)\) with three
binary digits. These eight slots are multiples of 21
and form an affine cube of tags. The four indices
\(0,63,4032,258048\) have nonzero XOR. Their complement
matches every quadratic weight since the sum of a
quadratic over a three-cube vanishes. At seven all slots
coincide. All other active primes exceed sixteen and
forbid at most sixteen start classes for these slots.
The CRT size above therefore guarantees starts keeping
the whole cube even through the post-read sieve. This
example concerns possible surviving positions only.

## Twelve linear reads

At the root ask for count parity and tag XOR. At child
depth \(j\) use an address fixing the low \(j\) bits of
the tag. The two child parities are already determined
by the parent parity and bit \(j-1\) of its XOR. The low
\(j\) bits of each child XOR follow from its address and
parity. Ask for one child's remaining \(26-j\) bits,
choosing the physical child by a fresh fair coin and
inferring its sibling by XOR. These weights are linear
on the child. Expanding the address restriction at the
original root can raise the degree to \(j+1\).

At one through four marks outside the quartet exception,
a child is empty exactly when both its parity and XOR
vanish. Descend if there is just one nonempty child.
With two nonempty children and odd parent the split is
one plus two, so output the odd child's XOR. With two odd
children choose one uniformly and output its XOR. This
always succeeds on one plus one and has at least half
credit on one plus three. With two even nonempty children
the split is two plus two. Follow one of them. At the
cutoff output an odd node's XOR. If every pair of marks
has distinct depth-\(d\) prefixes, this rule recovers the
previous half credit at four and full credit at one
through three.

For a pair in the same bin apply the [two-slot upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
with the [changed slope and width checks](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md).
The separation is below \(B^2\) and all primes above
\(B\) still see two free coordinates. In the frozen
expansion through \(B\) use the same coefficient-mass
argument as for the variance. A fixed bin restricts the
second position to one extra residue modulo \(2^d\),
coprime to the odd product and three. Thus the sum of
the frozen pair fractions is at most
\(n(n/2^d+2)(GP_B)^2+2n\). The divisor \(2!\) for
unordered pairs cancels the sieve factorial. With
\(\gamma=.6232\cdot.6931/2,\ 1/P_B<8.676\), the total
collision charge is at most
\[
 C_d=\left(\frac{1.154}{\gamma(74000000-40)(1-1/B)}\right)^2
   \left(n(n/2^d+2)G^2+2n(8.676)^2\right)+2^{-200}.
\]
Use the preceding polynomial with \(a=1/2\) and debit
\(C_d\) in place of all projection and tangent terms.

If each hit is emitted once and routed, the original
\(2^{36}\) cap charge applies. With repeated emission,
each child read on the ideal path emits in expectation
at most half the root count, conditional on that path
up to its independent physical coin. The additional
Markov cap debit is at most \(d\cdot101576554/2^{37}\).
Acquisition errors across the entire procedure must still
fit .002. These are worst-case numbers of calls.

| Calls | Bits | Pair debit, upper | Routed floor | Repeated floor |
|---:|---:|---:|---:|---:|
| 11 | 232 | .053499961 | .48144734 | .47405668 |
| 12 | 247 | .026768311 | .50817899 | .50004926 |
| 13 | 261 | .013402486 | .52154482 | .51267602 |

## Time and replay

Using the [terminal budgeting assumptions](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md),
charge 52 microseconds per active prime including long
reductions, 10 ns per odd scanned and 50 ns per strike
on at most \(2\cdot1978665+2.77(2J+1)\) strikes,
\(J=32624028\). The quadratic post-read sieve projects
to **112.461 M4 seconds** within one decoding hour. At 91
bits at most 8,192 binary solves and quartic splits remain,
plus inverse maps and list checks. The remaining time
would allow about .425 seconds per completion. These
prices require a production implementation. Neither
algorithm uses training or a prior sieve on the weights.

With one setup hour, one decoding hour, 75 reserve days
and 86.06894–109.21294 T4-days for deterministic proof and
independent replay, the **whole acquisition** still gets
180.70372–203.84772 T4-days. Twelve equally priced calls
would receive 15.05864–16.98731 days each. The bounds
supply no timing for the coefficient computation. The
smaller quadratic answer also uses full input access at
the decoder, a condition to retain when applying any
one-way communication test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisthin.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisthin.py)
checked all 112 normalized quartets in 56 groups over
the field of order sixteen. Four further fibers over
the field of order 256 had 14, 8, 8 and 12 quartets.
It tested eight signed planted lists, including four
selected ninth-sum completions per quartet, the forced
cube, all 256 three-bit subsets and 33 initial segments,
24 wheel-depth bounds and 7,233 small linear cases. It
used **.12 M4 CPU seconds**, .16 wall and peak RSS
24,231,936 bytes. There is no independent target-height
validation of the moments or production evaluator.
