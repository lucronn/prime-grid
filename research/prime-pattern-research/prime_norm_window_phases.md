# Completing the binary trace before reading any modular roots

## Protocol · 2026-12-20

Use the aligned ternary TF25 candidates,
zero prior exclusions and unchanged proof
schedule. Start with the [single inverse
formula](prime_norm_window_trace.md).
Avoid writing its full field element. No
new primality labels or training. Compare
three exact ways of completing the sum.

1. At \(Q=3^K\) and primitive binary \(z\),
   sum over all \(W\) first with the character
   for \(16W^2+3Y^2=N\). Test the phase
   \(-Na-1/(16a)\) at units \(a\), pairing
   them by reciprocal reflection. Count distinct
   **nonzero** coefficients after grouping all
   frequencies with the same phase, including
   the critical fibers. Compare the zero center
   with a center chosen after seeing the input
   and with disjoint groups of free coordinates
   of arbitrary sizes. Require a lower bound
   of at least \(2Q/27\) surviving groups
   for any nonsingleton subset at every center.
   For individual coordinates test the exceptional
   shifts that give two groups. Check complete
   small cycles and all subsets of a signed
   miniature, as well as deliberately repeated
   and triple-filled exponents.
2. Move the free-coordinate sum to one fixed
   element using the trace. Evaluate the
   remaining quadratic sum weighted by
   \(e_{2Mb}/e_b\). Compare oriented and
   unrestricted unit sums, a wrong coset,
   a dropped nonunit correction and the
   smallest conductor. Check the dyadic
   Frobenius power, a reflected length, and
   the telescoping across all conductors,
   using direct counts as the final oracle.
3. Complete the **other** axis first. Test
   the proposed reciprocal-phase conic on
   all frequencies, pair both signs and
   group by low residues. Include zero,
   high valuations, missing normalization,
   and an interval wider than the predicted
   one-point limit. Check if any linear
   choice of coordinate or translation allows
   a substantially shorter calculation.

Use exact integer and binary operations.
Report each representation's surviving size
and required setup separately. Reject on one
failed identity. Keep the focus on finding
an affordable aggregate and price the explicit
controls even at one bit per retained group.
Run tiny offline checks on one low-priority
M4 thread. Keep the other confirmation
panels sealed.

### Additional tests before replay

For a frequency class modulo \(3^p\)
take \(H=\min(p,K-p)\). Test the
prime-researcher's predicted nonempty
count \(2\cdot3^{p-H}D_H\) where \(D_H\)
is the number of distinct \(Y^2\bmod 3^{H-1}\).
Check the exact middle count
\((M+U/3+17)/6\) under the physical
residues and size inequalities, and classify
the costs of stopping at different levels.
Try a dyadic split of the completed unary
kernel at \(\sqrt M\), preserving the
missing class. Test the proposed full-rank
determinant argument when the diagonal survives,
and check where it can fail.

### Before testing the transformed operand

Try a stronger field-degree certificate using
eight proposed protected coefficients from
the researcher, each from an inert-square
multiple of 31 or 223. Check the residue,
sign, degree and real-box limits with directed
logarithms, every unit outcome modulo 25,
and the missing coefficient at a displacement
of \(Q/9\) by testing modulo 121. Require
both the order-two and order-three obstructions
at every physical target.

For the companion wave test a Fourier
transform with any initial quadratic phase,
including its singular coefficients, and the
restricted transforms on each ternary residue
class. Inspect the effect of tracing away the
leading trit **before** any transform, with
the correct geometric weight. For direct
inner products try to force at least a third
of the input length in nonzero overlaps,
including general affine changes. Check the
relative trace at all small points and
verify the exceptional zero case of the
dual completion.

### Correction and stronger check after the first dual replay

The raw center and kernel tests passed.
The dual replay stopped on the proposed
nonzero paired coefficient. The two wide
controls have lengths divisible by three.
Predict exact cancellation at nonzero \(b\)
when \(Q/3\mid b\,|J_t|\), and require
both behaviors. The physical length is
a power of two. For the degree check also
test a twelve-witness panel in four short
arithmetic progressions to place a surviving
coefficient on a unit index after adding
the inverse embedding. Strengthen the
projected chart target to \(L-1\) terms
for \(L=M/4\), including an equality case.

## Result

Completing the normal square works. The
free-axis sum then appears multiplied by a
reciprocal phase. Even allowing a different
center on every subset of sites, any group
containing two or more sites has at least
\(2Q/27\) nonzero phase coefficients before
combining different phases. Completing the
other coordinate recovers a second conic.
We can also move all the free-axis work
onto a single element by taking a trace,
which gives two ordinary unary sums. Their
product after the target shift has full
degree in the smaller field on **every**
physical address. These are bounds for
specific representations. A direct scalar
algorithm remains open.

### Completing the square

Use \(M=2^{166096402},\ L=M/4,\ U=3^n\),
\(n=104795162,\ Q=U^2=3^K,\ q=Q/3\),
\(C=U/3,\ 1.0188<U/M<1.0191\).
Write \(-L/2\le t<L/2,\ Y=16t+3\),
\(N=32T+31\) from the [aligned
law](prime_norm_window_directions.md).
Let \(Z_Y=\sqrt{N-3Y^2}\equiv1\bmod3\),
\(W_t=Z_Y/4\) and \(Z=Z_0\), where
the subscript on \(Z\) denotes \(Y\).
Work modulo \(Q\) with modular halves.
At a primitive \(Q\)-th root \(z\) over
the binary field put \(e_x=z^x+z^{-x}\).
We need the layers of the [binary
trace](prime_norm_window_trace.md).

For \(a\) a unit, completion of the square
and pairing opposite residues give
\[
 \sum_{w\bmod Q}z^{16aw^2+2w}=z^{-1/(16a)} .
\]
The sum is zero at nonunits by shifting
\(w\) by \(Q/3\). Orthogonality for the
norm congruence has normalization one in
characteristic two. Hence
\[
 E_N=\sum_t e_{2W_t}=
    \sum_{a\ {\rm unit}} z^{-Na-1/(16a)} S(a),
             \qquad S(a)=\sum_t z^{3aY^2}.                 \tag{1}
\]
If \(t\) is exposed first, reciprocal
reflection about \(1/(16(N-3Y^2))\)
cancels all but its two fixed points,
recovering exactly \(z^{\pm2W_t}\).

### Arbitrary centers and subsets

Take any nonempty subset of free sites.
Choose a center \(c\) and move it into the
outer phase. Put \(B=N-c,\ D_t=3Y^2-c\).
The phase is \(F(a)=-Ba-1/(16a)\)
and its coefficient before grouping is
\(\sum_t z^{aD_t}\). The \(D_t\) are
distinct modulo \(q\) by [the injectivity
argument](prime_norm_window_signs.md).
In the binary ring of length \(Q\), a
polynomial evaluates to zero at \(z\)
precisely when its coefficients are constant
on triples modulo \(q\), since
\(\Phi_Q=1+X^q+X^{2q}\) is irreducible.
Thus each arm with at most one entry per
triple is nonzero, and two arms together
vanish exactly if their index sets agree.

For \(3\mid B\) the phase is injective on
units by taking a difference. All \(2Q/3\)
survive. For \(B=2\bmod3\) the fibers are
pairs \(a,I(a)=1/(16Ba)\) in opposite
classes modulo three. The two arms are
disjoint since the \(D_t\)'s are units
in one class. All \(Q/3\) pairs survive.

For \(B=1\bmod3\) let \(A\) be the root
of \(16BA^2=1\) in the class of \(a\).
Put \(i=v_3(a-A)\). If \(i<n\), then
\(v_3(a-I(a))=i\) and
\[
 F(b)=F(a)\quad\Longleftrightarrow\quad
            (b-a)(b-I(a))=0\bmod Q .
\]
The two balls modulo \(3^{K-i}\) give the
entire fiber, with \(3^i\) lifts each. For
\(i\ge n\) the single ball \(b=A\bmod U\)
gives the critical fiber. Thus for each
root there are \(3^{K-2i-1}\) different
phases at \(1\le i<n\) and one critical
phase.

Let \(v_t=\min(K,v_3(D_t))\) including
zero. Summing lifts leaves \(v_t\ge i\).
Across opposite arms a site cancels itself
if \(v_t\ge K-i\). If any sites with
\(i\le v_t<K-i\) remain, equality of the
two exponent sets would make these indices
invariant under \(I(a)/a\). This multiplier
differs from one at valuation \(i\), so every
remaining orbit contains an entire ternary
triple by lifting powers. Injectivity rules
this out. The critical fiber survives iff
some \(v_t\ge n\). The exact count is
\[
  2\left(\sum_{i=1}^{r}3^{K-2i-1}
                 +[\max_t v_t\ge n]\right),
 \qquad r=\max_t \min(v_t,K-1-v_t) .
\]
Every nonsingleton subset has \(r\ge1\)
since all \(D_t\) are divisible by three
and at most one is zero modulo \(q\).
The lower bound follows even with adaptive
choices of subset and center. A singleton
centered at its own energy has just two
phases. At \(c=0\) on the whole physical
axis every annulus and critical fiber
survives, since each required valuation
\(1+2v_3(Y)\) in the admissible interval
occurs. In particular for \(i=n-1\)
one can take \(v_3(Y)=n/2-1\).
The total is \((Q+15)/12\). These costs
are for separate phases, before cross-phase
or cross-subset cancellation.

### Grouping frequencies modulo a power of three

For \(1\le p<K\) fix \(a=a_0\bmod 3^p\).
Put \(H=\min(p,K-p)\). Summing the lifts
of step \(3^{K-H}\) in the full phase
at a site imposes
\[
           16a_0^2(N-3Y^2)=1\bmod3^H .
\]
For \(p\le n\) reciprocal reflection for
the site is then internal to the class,
leaving its one fixed point. For \(p\ge n\)
the phase is constant over the class on each
retained site. In both cases contributions
at different retained sites stay distinct
modulo \(q\). For the first case use
injectivity of \(W_t\), and for the second
use that of \(3Y^2\). If \(D_H\) counts
distinct \(Y^2\bmod3^{H-1}\), exactly
\(2\cdot3^{p-H}D_H\) classes survive.

At \(p=n\) all nonunit squares modulo \(C\)
occur since \(L>C/3\). There are
\((C+21)/24\) by summing the valuation
strata. For units use \(t\mapsto-t-3/8\)
modulo \(C\). The interval and its reflection
have union of length \(L+(C+5)/8<C\),
starting at one modulo three, of length two
modulo three. Delete multiples of three
and halve the count. This adds
\((L+(C+5)/8+1)/3\) square classes, so
the number of active frequency groups is
**\((M+C+17)/6\)**. At shorter cuts each
class can represent many distinct sites.

### Moving the trace before the sum

Use \(c_M=e_{2M}/e_1\), the sum of all
\(z^j\) for odd \(|j|<2M\). Equivalently
\(c_M=e_1^{2M-1}\) at dyadic \(M\).
First pair \(a,-a\) in (1). The real
trace of a pair is the full trace of
one arm. On that arm apply the automorphism
of exponent \(b=1/a\) before summing,
using the invariance of the full trace.
The free factor becomes \(S(1)\). The kernel
left after removing \(z^{-N}\) is
\[
 \sum_{b=1\bmod3} z^{-b^2/16}\frac{e_{2Mb}}{e_b}
   =\Theta_M=\sum_{\substack{1\le j<2M\\
                     j\ {\rm odd},\ 3\nmid j}} z^{4j^2}.       \tag{2}
\]
Indeed pair opposite \(j\)'s, keeping each
positive \(j\) and all unit \(b\). Complete
the square in \(-b^2/16+jb\). The full
sum is \(z^{4j^2}\). The deleted multiples
of three give the same contribution at
\(3\mid j\), and zero otherwise by translation
by \(Q/3\). The identity requires \(K\ge2\).
At modulus three the undeleted term per
positive odd \(j\) is \(1+z^{4j^2}\)
after removing \(b=0\), but \(S(1)=0\)
since \(L\) is even. Using **both**
orientations of \(b\) in (2) would give zero.

The full trace of \(z^{-N} S(1)\Theta_M\)
counts in parity the exponents zero modulo
\(Q/3\) but nonzero modulo \(Q\). Thus the
layers telescope to the original count, with
the bottom term zero. At any odd ternary
modulus \(Q'\), complete periods of the
prefix of \(\Theta_M\) cancel by reflection
of \(j=2i+1\) under \(i\mapsto-1-i\).
The fixed point is excluded. The exact
reduced length is the distance of \(M\)
to \(Q'\mathbb Z\). This leaves \(U-M\)
at \(Q'=U\) and all \(M\) above that level.

For \(L_0=\sqrt M=2^{83048201}\equiv-1\bmod3\)
split \(i=u+L_0v\). Remove the row and
column phase factors. At top precision the
remaining square matrix is
\([3\nmid2(u+L_0v)+1]X^{uv}\) with
\(X=z^{32L_0}\) primitive. Its determinant
has a unique highest term, from the identity
permutation by strict rearrangement. All
diagonal entries survive the mask. Its
degree is below \(L_0^3/3<2Q/3\).
Thus the rank is exactly \(L_0\). This
concerns linear representations of the
split array.

### A certificate for every shifted trace operand

Put \(\eta=z^{96}\) of order \(q\),
\(s=T/3,\ h=q/3\). Write
\[
 P=\sum_{j,t}\eta^{E(j,t)},\qquad
 E(j,t)=(4j^2+3Y^2-31)/96=(G+F)/3
\]
with the positive odd \(j\)'s in (2).
The trace operand is \(V=\eta^{-s}P\).
Every index \(E\) lies in \([0,.292M^2)\).
The full trace may be taken at order \(q\)
since the relative degree is three.

The prime-researcher supplied the following
four starting triples \((b,a,c)\) for
\(2N\bmod5=1,2,3,4\) in order. The wheel
excludes zero.
\[
 (31,40630855,3473),\quad(223,40628679,5074),
 \quad(223,40632908,1962),\quad(31,40635084,361).
\]
In each row take \(i=0,1,2\) and
\[
 r=17^{a-8458i}47^{c+6224i},\qquad
 V_0=b r^2,\qquad E=(V_0-31)/96 .
\]
The [directed checks](prime_norm_window_phases.py)
put \(E/M^2\) in \((.0937,.094)\), with
ample room for the subtraction of 31.
The three \(E\)'s cover all residues modulo
three, and the \(V_0\)'s give three distinct
lifts modulo 25 of the required residue
modulo five. Select one with
\(E\ne s\bmod3,\ V_0\ne2N\bmod25\).
At this choice the coefficient of \(P\)
at \(E\) is one. Both 17 and 47 are inert
for \(4j^2+3Y^2\), so the coordinates
must be divisible by \(r\). For \(b=31,223\)
the unique positive base pairs are respectively
\((1,3),(7,3)\). The box checks pass and
\(r=\pm1\bmod16\) picks exactly one sign
of \(Y\).

All \(V_0+96h\) have valuation one at 11.
Thus the coefficient at \(E+h\) vanishes.
The coefficient at \(2s-E\) also vanishes
because \(2N-V_0\) has valuation one at five.
Finally \(2s-E-h\bmod q=2s-E+2h>.292M^2\),
using \(M^2/4\le T<.250001M^2\).
It follows that the reflected sum
\(V+\overline V\), where the bar inverts
\(\eta\), has different coefficients at
\(E-s\) and \(E-s+h\), with \(E-s\) a unit.
This prevents invariance under the order-three
subgroup even after reducing by complete
triples. Indeed the generator cyclically
permutes these three positions and the
difference from its translate cannot be
a nonzero constant triple in characteristic
two. The reflected sum lies in the real
subfield and has degree \(q/3=Q/9\).
Since it is nonzero, \(V\) is not fixed by
inversion. Nor can it be fixed by order
three. Its degree is exactly \(2Q/9\).

Even the \(V\)'s for different physical
targets are linearly independent over the
binary field. Divide by nonzero \(P\).
The exponents \(-s\) are distinct modulo
\(q/3\) in the physical band, so no complete
triple can be formed. This is a statement
about operands prior to taking individual
trace bits.

### Dual completion

With \(\omega=z^3\) and \(b\bmod q\), put
\(H(b)=\sum_t \omega^{bY}\) and
\(\sigma(b)=\sqrt{1+12b^2}\equiv1\bmod3\).
Completing the \(Y\) square modulo \(q\)
in (1) replaces \(S(a)\) by
\(\sum_b H(b)\omega^{-b^2/(4a)}\).
Now inversion on \(a\) leaves two fixed
points, giving
\[
                 E_N=\sum_{b\bmod q}H(b)e_{Z\sigma(b)/2}.
\]
Here \(H(0)=0\), and
\(H(b)=z^{-15b} e_{24Lb}/e_{24b}\)
for nonzero \(b\) by the geometric sum.
Consequently pairing \(b,-b\) gives zero
precisely for \(q\mid Lb\). This never
occurs physically at nonzero \(b\).
The wider miniature controls exposed the
exception for \(3\mid L\).

At \(b=a+Uv\) the positive phase is affine
in \(v\bmod C\). Summing those lifts imposes
\[
                  Y=-2Za/\sigma(a)\bmod C .
\]
This function of \(a\) permutes residues
modulo \(C\) by its unit derivative
\(-2Z/\sigma(a)^3\) and its linear reduction
modulo three. The actual \(L<C\) gives at
most one site per class and three lifts of
each successful class as \(a\bmod U\).
There are exactly \(3L\) nonempty positive
blocks.

### One change of Fourier coordinates

View the free interval as a binary indicator
on \(y\bmod q\) supported at \(y=16t+3\).
The companion wave is \(e_{Z_y/2}\).
Consider applying a common invertible
quadratic Fourier transform to both vectors
and pairing by the involution \(z\mapsto z^{-1}\).
We count the terms before the final sum.
Up to permutations, linear terms and
nonzero output phases, use cosets
\(y=y_0+gu\) for \(g\mid q,\ m'=q/g\).
Within each coset multiply by
\((\omega^g)^{c u^2}\) and take an ordinary
length-\(m'\) Fourier transform. Allow any
\(c\) for \(g=1\), require a unit for
\(1<g<q\), and allow \(g=q\) as the
permutation case. The transforms preserve
the pairing since \(m'=1\) in the field.

This includes the usual linear symplectic
changes. For first row \((A,B)\), if \(B\)
is a unit the input chirp has \(c=A/(2B)\)
and the output frequency is rescaled by
\(-1/B\). Otherwise \(A\) is a unit.
Factor the matrix as a lower shear, a
diagonal scaling and an upper shear with
parameter \(\lambda=B/A\). For the upper
shear, Fourier conjugation gives the kernel
\(\sum_p \omega^{p(r-y)-\lambda p^2/2}\).
Summing complete lifts forces \(r=y\bmod g\)
with \(g=\gcd(B,q)\). On that class complete
the square to get a unit quadratic coefficient
\(1/(2\lambda/g)\) in the reduced modulus
when \(g<q\).

Within each active class there are \(\ell\)
consecutive indicator indices at step 16
in \(u\). After chirping, factoring the initial
power leaves a degree \(\ell-1\) polynomial
at distinct roots. At least \(m'-\ell+1\)
outputs survive. Across all classes the
lower bound is
\(\min(g,L)(m'+1)-L\ge L\).

Before relative tracing the two branches
of the companion have opposite nonzero
exponents modulo three, so they cannot cancel
over the field of \(\omega\). After removing
their constant phases the branch exponents
in that field are
\[
       \pm (Z_y-Z)/6=\mp y^2/(4Z)+3P_\pm(y)
\]
for integral convergent ternary series. At
\(g=1\) at least one branch remains genuinely
quadratic modulo three after any common chirp.
For \(1<g<q\) substitute \(y_0+gu\), subtract
the constant and divide by \(g\). The
nonlinear terms are multiples of three, so
the chirp makes both quadratic.

In either case such a complete phase sum is
a nonzero monomial. The phase derivative
has a unique simple zero by lifting its linear
reduction. Translate by it, factor the variation
as \(c'v^2(1+3P(v))\) with \(c'\) a unit,
and substitute \(v\sqrt{1+3P(v)}\), a
permutation by lifting. Opposite nonzero
arguments cancel. Thus all companion outputs
are nonzero before tracing.

For a harder test trace \(c_M e_{Z_y/2}\)
first from the full \(Q\) field to that of
\(\omega\). The surviving odd shifts adding
to \(Z_y/2\) have residue one modulo three.
They run from \(-2M+3\) to \(2M-1\)
in steps of six. The other branch is reflected.
Thus the result is
\[
 \frac{e_{2M+1}}{e_3}
       \left(\omega^{k(y)}+\omega^{-k(y)}\right),
            \qquad k(y)=(Z_y+2)/6\bmod q .
\]
The common factor is nonzero. Now cancellation
is possible, but the overlap remains at least
**\(L-1\)**.

* At \(g=1\) and \(3\nmid c\), the singular
  branch vanishes at every output frequency
  nonzero modulo three by a last-digit shift.
  The other branch survives there. For
  \(3\mid c\), both are nondegenerate and the
  two stationary values differ modulo three
  by a nonconstant quadratic in the frequency,
  by completing their opposite quadratics.
  At least \(q/3\) companion outputs remain
  in either case. At most \(L-1\) indicator
  outputs vanish.
* At \(1<g<q\), a cancellation requires
  \(2k(y_0)=0\bmod g\), since the two phase
  increments are multiples of \(g\). Hence
  \(y_0^2=(N-4)/3\bmod g\). Modulo three
  at most two classes are bad, so at least
  \(\lfloor L/3\rfloor\) original positions
  lie in good classes. If \(g\ge L\) each
  such position supplies \(m'\ge3\) terms.
  With \(L=1\bmod3\) this gives at least
  \(L-1\). If \(g<L\), use
  \(\ell\le2L/g\), so that each good
  coset gives at least
  \((q/(2L)-1)\ell\) terms.
* At \(g=q\) a zero on an actual site
  requires \(Z_y=-2\bmod Q\), or \(T=F(t)\)
  by the no-alias bound. This happens at
  most once.

These estimates cover the displayed single
transform used explicitly on both operands.
They do not require independent random phases.

## Evidence and price

Run [the integer and field checks](prime_norm_window_phases.py)
in the same offline environment.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_phases.py
~~~

The replay checked 1,305 centered groups,
21 two-phase cases, 135 frequency cuts,
84 low folds and four middle counts.
The repeated and triple controls broke 90
predictions when injectivity was removed.
All 40 oriented kernels and eight exceptional
bottom cases matched. Using both orientations
lost 46 results and omitting the unit filter
changed 41. The 480 layers gave 43 marks
in 96 complete answers.

There were 12 paired zeros among 8,088
dual checks, all with the corrected condition.
432 blocks included 27 with multiple sites.
The relative calculation matched 1,053 wave
values. In 315 transforms and 37,179 outputs
there were 574 zeros after relative trace
and two cases of equality in the overlap
bound on the larger panel. All ten certified
dyadic splits among 21 controls had full rank.
The twelve protected coefficients plus five
additional examples passed. The panel covers
all 60 combinations of units modulo 25 and
shifts modulo three.

Independent prime-researchers reported
219,024 phase terms, 1,854 fibers, 7,362
frequency classes, 55 oriented kernel tests,
18,168 wave outputs before relative trace
and 31,266 afterwards, including checks of
the adjoint pairing. Three parent M4 runs,
including the first dual failure, took 4.53
CPU seconds, 4.74 summed wall seconds and
72,957,952 bytes peak RSS. No GPU, cloud,
prime labels or holdout exposure.

In the [existing calendar](prime_norm_window_directions.md)
the remaining acquisition time is
15,838,878–17,388,257 seconds. Reading even
one bit for each of \(L-1\) surviving terms
costs more than a year at 320 GB/s. These
results give no measured gain in prime yield.
