# Can the single parity follow a short rule as the zero prefix grows?

## Protocol · 2026-12-19

The [one-bit formula](quadratic_line_radius_strip_singular_grid_cmdual.md)
and its [relative ratio](quadratic_line_radius_strip_singular_grid_cmratio.md)
have a long parameter \(s\), with \(q=2^s\), inside
a fixed offset window. Put \(K=s+r\). The production
parameters have \(r=2115\) and \(s=166094307\).
For each fixed \(r\), write \(x=1+4qz\) and
\[
 N_z(s)=2^{2K+3}-x^2=A4^s+B2^s-1,\qquad
 A=8(4^r-2z^2),\qquad B=-8z.
\]
All actual starts and descendants use a finite set of
\(z\)'s with \(A>0\), followed by the selection modulo
five. Test a way of computing the *single output bit*
with a fixed finite state as \(s\) grows, either from
the repeated zero digits or by reading \(s\) in binary.
Even a method accepting only an infinite subset of
guaranteed positive groups would be valuable.

Challenge this idea using the special prime divisors
of the labels. Try to prove that every arithmetic
progression in \(s\) contains a subprogression with
all marks zero. Seek a stronger obstruction along
words obtained by repeating one or two fixed blocks
of digits in the binary expansion of \(s\). It must
apply to every \(z\) in the same finite candidate
list, including all square contents. Check the exact
positive-output implications and what remains open
at one specified finite height.

Use \(r=2,3,4\) and every \(|z|<2^r/\sqrt2\) giving
a positive label at \(s=1,\ldots,7\), then extend
through \(s=12\). Obtain independent labels from the
[sign paths](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
and direct divisor counts. Check every dyadic group
modulo \(2,4,8\). Count disagreements at height
shifts three and six, motivated by the small leading
periods. Check for each label an odd exponent at
a prime seven modulo eight, the odd period preserving
its valuation, and the square condition for every
true mark. Test the contrary implication by counting
composite marks. Test simultaneous preservation on
pumped words using the small seed \(s=3\), and
check the elementary concavity argument separately
on the small seed labels where an exact three-quotient
test costs less than 50,000 bits per integer.
No fitted ranking, production powers or clouds.

## A simultaneous obstruction at the output bit

**Claim.** Fix \(r\) and any finite list of \(z\)'s
as above. No infinite context-free language of
canonical binary heights \(s\) can consist entirely
of heights at which *some* label on the list has
\(\tau(N_z(s))/2\) odd. In particular this holds
for regular languages. The same conclusion holds
for the positive values of any single group parity,
including the [six scheduled groups](quadratic_line_radius_strip_singular_grid_cmfour.md),
or for the existence of a prime on the list.

For the bit implication, a positive parity requires
at least one ordinary mark. Five never divides these
labels since \(2^{2K+3}\) is a nonsquare modulo five.
A prime always has an ordinary mark. The selection
of a subset of positions may even depend on the
height. For large \(s\) all positive labels are on
the fixed finite list with \(A>0\), since \(z\)
lies within \(1/(4q)\) of the interval of radius
\(2^r/\sqrt2\) and its endpoints are irrational.

### Simultaneous congruences

At any seed \(s_0\ge1\) large enough for positivity,
\(N_z(s_0)=7\bmod8\). Each of its prime divisors
is \(1\) or \(7\bmod8\), since the defining square
congruence makes two a quadratic residue. Thus one
prime \(p_z=7\bmod8\) occurs to an odd exponent
\(e_z\). The integer
\[
                    D_z=p_z^{e_z}(p_z-1)/2
\]
is odd and \(2^{D_z}=1\bmod p_z^{e_z+1}\) by
Euler's criterion followed by lifting. With \(D\)
the least common multiple of these odd \(D_z\)'s,
every \(s=s_0\bmod D\) preserves all the specified
valuations exactly. These congruences are used in
an existence proof. Computing the production \(D\)
is unnecessary.

If \(\tau(N)/2\) is odd, exactly one prime occurs
to odd exponent and that exponent is one modulo
four. Therefore on this progression a marked
\(N_z(s)\) would have to be \(p_z y^2\). There
are only finitely many such \(s\) for each \(z\).
Indeed write \(s=2j+i,\ i=0,1,\ X_0=2^j\). Then
\[
        p_z y^2=A4^i X_0^4+B2^i X_0^2-1 .
\]
The quadratic in \(X_0^2\) has discriminant
\(4^i(B^2+4A)>0\) and nonzero constant, so this
quartic has four simple roots. Its smooth projective
model is a double cover of the line branched at
four points, hence has genus one. Siegel's theorem
on integral points gives finiteness on this affine
curve. Taking the finite union over \(z,i\) proves
that **all sufficiently late heights in this odd
residue class have no ordinary marks on the list**.
The cutoff from this proof is ineffective.
[Siegel's theorem on integral points](https://en.wikipedia.org/wiki/Siegel%27s_theorem_on_integral_points)

In particular this yields an eventual zero progression
through **every** sufficiently large seed. It also
gives a zero subprogression of any prescribed
arithmetic progression by starting inside it.

### Repeating binary blocks

Suppose an infinite context-free language accepted
only positive heights of the indicated kind. Take
a sufficiently long canonical word representing
\(s_0\) and use the context-free pumping lemma to
write it \(a b c d e\), where \(|b|+|d|>0\) and
\(a b^j c d^j e\) is accepted for each \(j\ge1\).
Appending a word \(b\) acts on residues modulo \(D\)
by \(x\mapsto 2^{|b|}x+\operatorname{val}(b)\).
This is a permutation since \(D\) is odd. Take
\(j=1\) modulo the orders of both permutations for
\(b,d\). Both repeated blocks act just as in the
original word. The heights grow without bound yet
all remain \(s_0\bmod D\), contradicting simultaneous
eventual vanishing. The same proof works in every
base that is a power of two.

Thus an exact finite-state rule on the digits of
\(s\) can only have finitely many positives. This
also rules out using such a rule as a guaranteed
positive filter with infinitely many hits, even
allowing finitely many false positives. A rule reading
one step per zero in the height padding is already
eventually periodic. The restriction concerns fixed
finite state over unbounded height. It leaves open
a procedure whose resources grow with \(s\), a
statistical predictor allowing errors, or a direct
formula at a single height. Infinitude of positives
for the fixed family is itself unproved.

## An elementary zero progression without a finiteness theorem

For an explicit alternative, choose one \(z\) and
a large \(s_0\) inside the current progression, with
\(N_0=N_z(s_0)>0\). Take \(d\) a multiple of its step
such that \(2^d=1\bmod N_0^2\), and put \(X_1=2^d\).
At \(s_0+id\) the quotient by \(N_0\) is integral,
one modulo \(N_0\), and its positive square root is
\(f(X_1^i)\) with
\[
 f(t)=\sqrt{\alpha t^2+\beta t-\eta},\qquad
 \alpha=A4^{s_0}/N_0,\quad \beta=B2^{s_0}/N_0,
                  \quad\eta=1/N_0 .
\]
Write \(L_0(t)=\sqrt{\alpha}\,t+\beta/(2\sqrt{\alpha})\)
and \(J=\eta+\beta^2/(4\alpha)=8\cdot4^r/(A N_0)\).
Take \(s_0\) so large that \(\sqrt\alpha\ge3/4\),
\(|\beta|/(2\sqrt\alpha)\le1/4\) and \(J<1/4\).
Then for \(t\ge1\)
\[
        0<L_0(t)-f(t)=J/(L_0(t)+f(t))\le2J/t,\qquad
                         f''(t)=-\alpha J/f(t)^3<0 .
\]
Consequently the expression
\[
 f(X_1^3)-(X_1+1)f(X_1^2)+X_1 f(X_1)
\]
is strictly negative by the secant slope inequality.
Its absolute value is at most \(2J(1+X_1^{-3})<1\)
since the same expression for \(L_0\) is zero.
At least one of the three quotients must therefore
be nonsquare. The seed \(N_0=7\bmod8\) is also
nonsquare and the two factors are coprime. The
resulting label has at least two primes of odd
valuation.

At this new height preserve the label modulo its
square as above by thinning the progression again.
Every one of its prime valuations persists exactly.
The construction can be repeated for the same
\(z\) to add more distinct primes of odd valuation,
then for each other \(z\). This gives an elementary
subprogression with every divisor count divisible
by any prescribed power of two, at the cost of
very large heights. The stronger odd-step statement
above uses Siegel's theorem.

## Finite replay

The [replay](quadratic_line_radius_strip_singular_grid_cmheight.py)
checked 273 initial and 195 further labels, with
161 and 115 selected at five. The selected groups
contained 64 and 28 primes plus seven and three
composite marks. All signs, odd-period witnesses,
square necessities and 504 group parities agreed
with the independent representation tree. Across
the two windows there were 166 odd groups. At
shift three the misses were 77/168 and 81/210.
At shift six they were 18/42 and 84/210. These
tests measure equality on overlapping bins.

The 39 seed labels at \(s=3\) gave a common
263-bit repeat count for the two inserted blocks
in \(1\,0^j\,1\,1^j\). All 117 modular checks at
one, two and seven multiples of that count preserved
the designated valuations. The elementary replay
also tested \(r=0,1,2,\ s_0=1,\ldots,4\) wherever
the inequalities held and the period was small.
Ten triples passed and all 30 quotients were
nonsquare. The replays test the arithmetic inputs to
the proof. They supply no finite bound for the last
integral point. A second researcher independently
derived the simultaneous odd-period argument and
checked the concavity inequalities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmheight.py
~~~

The first replay took .36 M4 CPU seconds and .38 wall.
The second included empty bins in the shift controls,
using .31 CPU and .33 wall. Total **.67 M4 CPU seconds**,
.71 summed wall, peak RSS 24,494,080 bytes. No production
powers, accelerator or cloud. This rejects a uniform
fixed-state extrapolation and supplies no measured
change to the single-height discovery estimate.
