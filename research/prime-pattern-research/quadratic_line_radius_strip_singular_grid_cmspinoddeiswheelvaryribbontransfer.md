# A noncyclic recurrence obstruction for the actual affine word

## Result · 2026-12-19

Try to evaluate the [affine geometric word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
using a finite-field transfer through the upper part of the
intercept. Allow arbitrary eigenvalues, singular transitions,
polynomial output maps and a recurrence chosen separately
on each fiber. In particular there is **no** wraparound
condition at the two ends of the height interval.

Use either \(n=2^{27}, c=4\) or \(n=3\cdot2^{25},c=3\).
Keep the actual squared-denominator sampler, including the
136-bit independent perturbation. Fix the stride variables
and \(k_0=k\bmod S\), where
\[
           S=2^{108000000},\qquad
           k=k_0+Sh,\qquad 0\le h<H=2^{113490596}.
\]
The cut fixes 2,498,353 fewer low bits than the
[chart cut](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md).
This pays for a simultaneous prime estimate
on the actual high progressions. The output vector is
\[
  R(h)=\left(\sum_{i=0}^{n-1} z^{si}O(N_i(h))\right)_{s=1,3,\ldots,2c-1},
  \quad
  N_i(h)=A_{\rm base}+6D(k_0+Sh-Wi),                         \tag{1}
\]
where \(A_{\rm base}=6D(n-1/2)W_0+5D-1\),
\(D=2^{111490646}, W_0=2^{221490614}\), and
\(O(N)=\tau(N)/2\bmod2\) in the label class seven modulo 24.
Multiplication of all addresses by the sampled prime square
preserves these bits by inertness for the form of discriminant
\(-3\). The prime can split for \(a^2+6b^2\). The primitive \(z\)
belongs to the degree-28 binary field.

**Under Dirichlet GRH, on more than .502 of the fibers,
every common homogeneous constant-coefficient recurrence
for (1) has order at least \(2^{113489000}\).**
The shift in this statement is ordinary forward shift.
An order \(r\) recurrence must hold at each of the \(H-r\)
valid starts, with its first \(r\) values unrestricted.
There is no assumption that the output is periodic or that
the prime indicators at different slots are independent.
The argument uses the full word after summation and all
ordinary false marks.

This rules out a particular nonlinear extension as well.
Suppose a fixed affine linear state transition in \(h\)
has at most \(2^{74}\) degree-28 field registers, with
arbitrary initial state and linear maps over the binary
field. Allow a final computation with arbitrary linear
operations, Frobenius maps, constants and **20 layers**
of binary-input field multiplications. Its output has
binary polynomial degree at most \(2^{20}\) in fewer
than \(2^{79}\) state bits. Monomials through that degree
form an invariant space under affine substitution, of
dimension at most
\[
          (1+2^{79})^{2^{20}}<2^{80\cdot2^{20}}
                         <2^{113489000}.
\]
The bound counts padded products of variables and one.
Cayley–Hamilton applied to substitution therefore gives
a forbidden common recurrence. This includes a linear
sum of matrix powers followed by such an output map.
The calculation places no restriction on how the fixed
data are preprocessed to choose the transition.

## A recurrence lemma using disjoint odd moduli

Let a vector sequence \(B(j)\), on \(0\le j<J\), have
a recurrence of order \(r\) in characteristic two. Suppose
that for each of \(m\) pairwise coprime odd moduli \(d_l>1\)
there is an arithmetic progression of **\(r\) consecutive
terms of a single residue class** modulo \(d_l\), all zero,
with its first index at least \(r\). Then either every
term from \(r\) onward is zero or \(r\ge2^m\).

To prove this, extend by the recurrence and take the common
\(r\)-by-\(r\) companion matrix acting on vector-valued entries.
Its nilpotent summand disappears by index \(r\).
Over an algebraic closure the remaining sequence has the form
\[
                 \sum_{\lambda\in E}\lambda^j v_\lambda(j),
\]
where \(\lambda\ne0\) are distinct and the nonzero vector
functions \(v_\lambda\) are periodic of period dividing a
common power of two \(P\). Indeed on each Jordan block
the unipotent factor raised to \(P\ge r\) is the identity.
There are at most \(r\) distinct roots. On a progression
of step \(d_l\) the same matrix raised to \(d_l\) gives a
recurrence of order at most \(r\). The run of zeros
therefore continues forward indefinitely on that progression.

If a root \(\lambda\) is alone among roots giving its
\(d_l\)-th power, take further steps of size \(P d_l\).
The distinct powered bases remain distinct since the
\(P\)-th power map is injective. Vandermonde independence
forces \(v_\lambda\) to vanish at the starting phase.
Doing this for each of the \(P\) successive phases on
the progression kills it everywhere, since \(d_l\) is
odd. Thus every occupied root has another occupied root
whose ratio to it is a \(d_l\)-th root of unity, for
**each** \(l\).

In a coset of the group of roots of unity of order
\(\prod_l d_l\), use the product coordinates from the
pairwise coprime factors. Every nonempty coordinate line
in the occupied subset contains at least two points.
Induct on the number of coordinates. There are at least
two slices with different last coordinate, and every
nonempty slice has the same property in the remaining
coordinates. Hence a nonempty root set has size at least
\(2^m\), proving the lemma. The proof also works for a
scalar sequence or an arithmetic subsequence of the
starting vector, since taking a matrix power does not
increase the state dimension.

## A common divisor of the actual stride

Let \(\mathcal P=(2^{24},2^{65}]\) and
\(\mathcal P_0=(2^{24},2^{33}]\), taking primes in each
interval. With probability exceeding **.5028** there is
a \(p\in\mathcal P\) with \(p\mid W,\ p^2\nmid W\).
Here \(p\) is distinct from the prime in the sampler's
denominator. The bound holds even conditional on that
denominator and the sampled numerator.

In fact \(W=W_0+C(1+2t)\), with \(C\) the prime product
through 97 starting at five, or \(C=1\), and
\(t=\lfloor aY/q\rfloor+u\). Conditional on \(a,q\)
the variable \(u\) is uniform below \(2^{136}\).
For any product \(d\) of the indicated primes, including
squares, \(2C\) is invertible modulo \(d\) and
\[
                 |\Pr(d\mid W)-1/d|\le2^{-136}.
\]
Write \(J,J_0\) for the counts of distinct divisors from
the two bands. The pointwise inequality
\[
   [J>0]\ \ge\ J-\binom J2+\binom{J_0}3-4\binom{J_0}4       \tag{2}
\]
holds since the last two terms together are positive only
at \(J_0=3\), where they equal one and \(J\ge3\).

Let \(a_1,a_0\) be the two sums of reciprocal primes.
The [Rosser–Schoenfeld bounds](https://doi.org/10.1215/ijm/1255631807)
give
\[
   .99<a_1<1.01,\qquad .31<a_0<.33,\qquad
   |\mathcal P|<2^{60},\qquad |\mathcal P_0|<2^{29}.
\]
For the sums, take logarithms of the inverse product
bounds \(e^\gamma\log x(1\pm1/(2\log^2 x))\) at the
endpoints. The correction for powers beyond one costs at
most \(\sum_{j>2^{24}}1/(j(j-1))=2^{-24}\).
The two main values are \(\log(65/24)\) and \(\log(33/24)\).
For the cardinalities use \(1.25506x/\log x\).
Replacing the joint divisibilities in (2) by reciprocal
products incurs total absolute error bounded by
\[
   2^{-136}\left(2^{60}+2^{120}/2+2^{87}/6+2^{116}/6\right)
   <.000009 .
\]
The reciprocal calculation has lower bound
\[
     a_1-a_1^2/2+
      \big(a_0^3-3a_0\,2^{-24}-a_0^4\big)/6
       >.50292 .
\]
For the cubic term remove repeated indices from the
ordered cube before dividing by six. Removing also all
events \(p^2\mid W\) costs at most \(2^{-24}+2^{60-136}\).
This proves the claimed probability with slack.

## Only a few surviving slots on a sampled subprogression

Choose one such \(p\) deterministically from the stride,
for example the least. On every fiber there is a unique
\(h_p\bmod p^2\) making \(p^2\mid N_0(h_p)\).
Use least nonnegative \(h_p\) and write
\[
              h=h_p+p^2 j,\qquad 0\le j<J_p .
\]
Here \(J_p\ge\lfloor H/p^2\rfloor\). At every slot
with \(p\nmid i\) the valuation of \(N_i(h)\) at \(p\)
is exactly one. Its ordinary bit can only be nonzero
if \(N_i(h)=p b^2\) for an odd positive \(b\).
At a fixed slot the square \(b^2\) is fixed modulo
\(DS=2^{219490646}\) since the label changes by
multiples of \(6DS\). Two such odd square roots would
agree up to sign modulo \(DS/2\) by factoring their
difference of squares. But \(b<\sqrt X=2^{166490646}\),
so there is at most one positive \(b\), hence at most
one such height. Altogether **at most \(n\) heights**
are exceptional, without discarding them from the target
table.

The remaining slots are exactly those indexed by
\(i=0\bmod p\). There are at most \(\lceil n/p\rceil\le2c\)
of them for either row. On a nonexceptional height a
nonempty ordinary support thus forces \(R(h)\ne0\).
If all odd moments through \(2c-1\) were zero, their
Frobenius powers would give zero moments through \(2c\).
For a support of size \(s\le2c\) the first \(s\) powers
of its distinct nonzero tags have nonsingular Vandermonde
matrix. This proves the nonvanishing even if more than
the decoder capacity \(c\) are present.

## Nonzero witnesses on the same finite height interval

For a fixed stride and selected \(p\), let
\(X'=X/p^2\) and count primes \(P'=N_0(h)/p^2\)
on the progression just selected. As \(k_0\) varies
below \(S\), these are \(S\) different unit classes
modulo \(6DS\), since \(p^2\) is invertible there:
\[
       P'\equiv p^{-2}(A_{\rm base}+6Dk_0)\pmod{6DS}.
\]
For all classes the same open-left interval has endpoints
\[
       (A_{\rm base}-6D)/p^2,\qquad
       (A_{\rm base}+6D(K-1))/p^2,\qquad K=SH .
\]
Indeed membership gives exactly the full \(k\) range
with the specified low class. The endpoints lie in
\([X'/2^{35},X']\). The common main log weight is
\(3H/p^2\). By the [simultaneous character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
the root mean square error over the \(S\) classes is
below \(2^{105}\sqrt{X'/S}\). Its proof applies at
\(X'\) since \(\log_2\sqrt{X'}\) changes by at most 65,
as also in the [rescaled calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycuts.md).
Relative to the main weight the error is bounded by
\[
            2^{105}p\sqrt{X/S}/(3H)<2^{-999000}.
\]
Outside a proportion below \(2^{-1900000}\) of the low
draws the prime count is therefore at least
\(3H/(2p^2\log X)>2^{113490430}\).
Every one of these primes is different from \(p\), so
the ordinary bit at \(N_0=p^2P'\) is one. After removing
the at most \(n\) exceptional heights, the nonzero
witnesses still far outnumber \(2^{113489000}\).
No assertion of prime discovery at a scaled composite
is being used. These witnesses concern the exact field
word on the actual requested labels.

## Many independent zero progressions

Set \(m=113489000\). Use \(m\) disjoint groups of at most
eight primes each, one prime for each surviving slot
\(i=0\bmod p\), chosen in \((2^{39},2^{40})\) in classes
\(13,17,19,23\bmod24\) and different from \(p\).
These are inert for \(a^2+6b^2\) and none is seven
modulo 24. There are more than enough primes. The
[explicit progression estimate](quadratic_line_radius_strip_grh.md)
at the endpoints with modulus 24 gives a total lower
\[
       \frac{2^{39}}{2\cdot40\log2}-8\cdot 4\cdot2^{20}
                   >8m+1 .
\]
The error per endpoint and class is below \(4\sqrt x\)
by direct substitution in equation (39). No lists of
these primes are needed.

For a group \(l\) let \(d_l\) be the product of its
prime squares. Thus \(d_l<2^{640}\). At its assigned
slot force \(N_i(h_p+p^2j)\) to equal the assigned
prime modulo its square. The slope \(6DS p^2\) is a
unit there. CRT gives one residue of \(j\bmod d_l\)
on which all the surviving bits vanish: each label
has valuation one at a prime different from seven
modulo 24, excluding a mark in this class. Equivalently
the inert prime forbids the corresponding norm.
All other slots already vanish outside the at most
\(n\) exceptional heights.

Suppose now that (1) has recurrence order \(r<2^m\).
The subsequence \(B(j)=R(h_p+p^2j)\) has an extension
by a transition of dimension at most \(r\), hence a
recurrence of order at most \(r\). In each CRT class,
even after skipping \(j<r\), there are at least
\(\lfloor(J_p-r)/d_l\rfloor>2^{113489820}\) entries.
Deleting up to \(n\) exceptions breaks this list into
at most \(n+1\) runs. The longest zero run exceeds
\(2^m\) entries in that progression. The recurrence
lemma now forces \(B(j)=0\) for all \(j\ge r\), which
contradicts the prime witnesses. This proves the
claimed common order lower. If the components have
separate recurrences, their product annihilates the
vector, so the sum of their orders has the same lower.

## The original chart cut and smaller blocks

One can also use \(S=2^{110498353}, H=2^{110992243}\)
exactly as in the chart calculation. The same proof
with \(m=110991000\) has enough room for the zero runs.
Here a direct count gives a smaller proportion of
witnessed fibers. Over **all** \(k\), the prime \(P'\)
is in one class modulo \(6D\) over the common interval,
giving at least \((1-2^{-100})3K/(p^2\log X)\) primes
by the progression bound. On any fixed low class the
interval Brun–Titchmarsh bound from the
[fold argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md)
gives at most \(6J_p/\log J_p\) since the step in
\(P'\) is \(6DS\). With \(J_p\) within one of \(H/p^2\),
the ratio of the mean count per class to this uniform
upper exceeds .1666, using
\((110992243-131)/(2\cdot332981292)>.1666\).
Allowing \(2^m+n\) witnesses in each unsuccessful class
still leaves more than .166 of the low classes with
sufficient witnesses. Together with the stride probability
this gives the full noncyclic order bound on more than
.083 of the original chart fibers.

For a transfer that first sums **blocks of slots**,
there is a different conclusion on every chart fiber.
Let any block have at most 1,677,722 slots. It may
use arbitrary fixed or height-dependent weights on
actual representations in \(a^2+6b^2=qN_i(h)\), so
zero representations always give zero contribution.
For each of 80 disjoint groups choose one inert prime
per slot from the same four classes in \((2^{30},2^{33})\).
The corresponding main lower
\((2^{33}-2^{30})/(2\cdot33\log2)\) less
\(32\cdot 2^{33/2}\) exceeds 160 million, whereas
\(80\cdot1677722<135000000\). They avoid the prime
in \(q\). Forcing valuation one at each assigned prime
in a group gives a zero progression of modulus below
\(2^{66\cdot1677722}=2^{110729652}\).
The lemma applies directly in \(h\) without selecting
any divisor of \(W\). Thus every such block with
recurrence order below \(2^{80}\) is identically zero
after at most its first \(2^{80}\) heights. This works
for a division of the longer row into 80 nearly equal
blocks and for any finer fixed partition.

## Scope and cost

This is a paper argument. Its CRT sets and witness counts
are existential, with no arithmetic jobs, training or
charged production speedup. Even a list of \(2^{80}\)
field elements exceeds the reader's \(2^{74}\)-entry
comparison. The result concerns exact recurrences on
the full indicated height intervals. A method that
rejects every hard fiber in the first bound cannot
reach half even with perfect success on all other
fibers. An approximate reader could deliberately omit
the sparse witness classes inside a fiber. In particular
the progression \(p^2\mid N_0\) itself has probability
at most \(2^{-48}+1/H\) given the stride and low data.
Deleting it is cheap in probability. A transfer using
other nonlinear height operations, computing a single
height directly or charging such exceptions remains open.
