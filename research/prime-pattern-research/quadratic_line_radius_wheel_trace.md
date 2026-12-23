# Replacing binary channels with one wheel character

## Protocol · 2026-12-18

Use the same periods, boxes, tags and offsets as
the [binary filter study](quadratic_line_radius_newton.md).
Let \(Q_0=3^{209590343},\ h=Q_0/3^{j+1}\)
at drops \(j=3,7\). The alias ranges in units
of \(8h\) are \([-9,18]\) on the full boxes
and \([-729,1049]\) on the trimmed ones.
Every alias of every slope has the same residue
\(A^2+8hk\) at each prime of the wheel \(L\).

* Try to prescribe an exact Jacobi sign simultaneously
  at every unwanted offset. Restrict to primes
  \(\ell\mid L\) where **all** these residues are
  nonzero including \(k=0\). Solve a binary linear
  system with one column per prime, one row per
  nonzero offset. Try to span the whole space,
  then solve for the all-ones vector. Stop at
  full rank or 128 extra admissible columns.
  Also seek a one- or two-prime solution for the
  27-offset case by a complement lookup across
  the wheel. Compare signs via Euler's criterion
  and independent integer Jacobi symbols.
  No large candidate powers. Report ranks,
  conductor sizes and the cost of building the
  masks. A missing or wrong sign rejects the mask.
* Predict two separated factors per sign instead of
  16 and 883, by keeping matching character signs.
  Also try an exact binary expansion into just
  one-sided small-period corrections. Check a
  one-channel orientation for \(3\nmid ut\),
  and the failure of using it on the other slopes.
  Check the different one-channel identity with
  symmetric signed weights modulo four. Charge
  each prime, the longer period, the geometric
  lengths, all signs, preparation and replay.
* For odd \(9\le a\le29\) at one ternary drop,
  take the first valid one- or two-prime conductor
  from split primes through 127 fitting below
  \(\sqrt{X-2}\), in order of conductor.
  Include \(u=1,3,5\) and the first at most
  17 positive odd slopes in range. Enumerate
  actual factor pairs at every alias with
  both unit tests at three. Compare the selected
  bits and full tagged words. Count failures
  when omitting the character or one side of
  the linear correction. Include synthetic
  blocks with split and unsplit sign at three
  if needed. Use one low-priority local thread.
  No accelerator, new prediction data or cloud.

A separate cost check will compare a periodic
weight on either side of the rational product
tree. Prefer integer bounds to any production
symbol table. This is a test of exact acquisition,
with the success and proof budget of the
[complete radius](quadratic_line_radius.md).

### Refinement after the sign replay

Both matrices reached full rank. The selected
primes are all \(1,7\bmod8\), so two is a square
at each. Predict exactly half the nontrivial
Fourier values of a single local nonresidue
indicator vanish in characteristic two.
Find the reduced common denominator of both
finite endpoints using polynomial gcds and
its exact degree for both full-rank solutions
and the complementary prime pair. Test with
\(\{7\},\{17\},\{7,17\},\{7,23\}\), starts
1 and 7, step 24 or 96, lengths 11, 39 and 75,
primitive phases of orders 27 and 81. Compare
the rational pair of common numerators with a
literal sum, before and after the gcd. Check
all baby-step substitutions and three giant
blocks, including the weighted-outer alternative
on a whole period. Require a failure from using
the starting instead of the terminal numerator.
Use field arithmetic only on the small controls.

## A common mask for every draw and slope

Put \(X=2^{166096417},\ A=X-1\) and take the
[complete radius](quadratic_line_radius.md)
\(N_t=A^2-X(Lut)^2\) for positive odd \(t<16384\).
In the [ternary formula](quadratic_line_radius_ternary.md)
at order \(3h\) keep positive odd factors
\(d=e=\pm1\bmod8\), \(3\nmid de\). The relative
trace over the decoder field keeps exactly the
terms with \(h\mid de-N_t\), multiplying them by
\(\omega^{(de-N_t)/h}\) for a primitive cube root
\(\omega\). Thus every term to consider satisfies
\[
 de=N_t+8hk,\qquad de=A^2+8hk\bmod L .
\]
The first relation has an integer offset in the
specified short interval. The second has **no
dependence on the slope or seed**.

For each \(\ell\mid L\), exclude the prime from
the construction if \(A^2+8hk=0\bmod\ell\)
at even one allowed offset. This test uses the
unique root of the linear polynomial modulo
\(\ell\), and the two ends of the interval.
For the remaining primes form
\[
       C_{k\ell}=[( (A^2+8hk)/\ell )=-1],\qquad k\ne0 ,
\]
with Legendre symbols. Solve \(Cx=\mathbf 1\)
over the binary field and let \(P=\prod_{x_\ell=1}\ell\).
Write \(\chi(v)=(v/P)\) for the Jacobi symbol.
The arithmetic certificate is the identity
\[
        \chi(A^2+8hk)=
        \begin{cases}1& k=0,\\-1& k\ne0.\end{cases}
\]
There is no extrapolation from small labels.
All these identities for the target are checked
using powers reduced modulo the chosen primes
and then independently modulo their product.

### Measured construction at the production exponents

Use primes in ascending order and pivot on
the highest remaining row, indexing the offsets
in increasing order with zero omitted. Reduce
the all-ones right side against that basis.
The [replay](quadratic_line_radius_wheel_trace.py)
includes the complete construction.

| Boxes, drop | Nonzero offsets | Columns used | Rank | Selected primes | Largest | Bits in \(P\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full, 3 | 27 | 28 | 27 | 15 | 409 | 117 |
| Trimmed, 7 | 1,778 | 1,782 | 1,778 | 889 | 42,337 | 12,645 |

At drop three the two primes **264391 and 347951**
also suffice together. They have a 37-bit product.
Searching for complementary columns took most of
the small-system setup time. A smaller denominator
in the phase calculation results from the 15-prime
solution. The two full row ranks allow any prescribed
pattern of signs on these nonzero offsets.

### Two binary channels per sign

Define \(a_\ell(v)=[(v/\ell)=-1]\), assigning
zero at a multiple of \(\ell\), and
\(a(v)=\bigoplus_{\ell\mid P}a_\ell(v)\).
On every surviving term both factors are units
at all primes in \(P\). Therefore the two
expressions
\[
 [\chi(d)=\chi(e)\ne0],\qquad 1+a(d)+a(e)
\]
are equal there in characteristic two. Their
value is exactly \([k=0]\). A difference at
other terms is immaterial because the trace
kills those terms. In particular the linear
expression needs no unit sieve modulo \(P\).

Let \(D(d)\) be the [binary orientation](quadratic_line_radius_orientation.md).
The exact binary polynomial uses the weight
\[
    D(d)(1+a(d))\cdot1 + D(d)\cdot a(e).
\]
This uses two separated products for each
of the two permitted signs modulo eight.
It can also be implemented as the union of
two equal-sign products with the same selector.
Every unwanted term is removed individually
after projection. The ordinary tag \(\beta_t=\alpha^{t^2}\)
stays outside the binary calculation. One
relative trace gives the full 32-bit word.

The [dyadic rank calculation](quadratic_line_radius_newton.md)
used masks restricted to binary residues. It
required 16 and 883 channels per sign on the
two sets of selected rows. The present counts
are smaller by factors **8 and 441.5** in the
respective channel models. The new weights
use additional prime residues. These factors
do not measure time or candidate enrichment.

### One channel with symmetric boxes

In characteristic four take **all** first
factors and weight by \(\chi(d)\), with a
unit restriction on the cofactor if desired.
The boxes and the trim are symmetric. At a
surviving nonzero offset the two weights of an
unordered pair are opposite and cancel over
the integers. A diagonal is impossible since
\(\chi(de)=-1\). At zero the label is nonsquare
and the weights agree, giving two modulo four
per pair. In the unramified lift of the field,
the order-\(3h\) geometric sum has trace
\(h[h\mid v]\omega^{v/h}\) on exponent \(v\).
Normalize by the odd unit \(h\) and map the
even result to its high bit before tagging.
Equivalently lift the tags to the base ring,
sum and divide the even answer by two into
the residue field. This uses one product per
sign with a different coefficient ring. The
binary endpoint compression below uses the
additive binary signs.

If \(3\nmid ut\), then \(N_t=2\bmod3\).
Every contributing product has that residue
and is nonsquare. Weight every first factor
by \(a(d)+[d=2\bmod3]\) in characteristic
two. The two orientations sum to
\(a(de)+1=[k=0]\), giving a single binary
product for that sublist. At \(3\mid ut\)
this identity fails. One can use the general
two products for that sublist or for the whole
word. For the former, multiply each polynomial
by just its own slope mask before taking the
trace. An [independent variant](quadratic_line_radius_wheel_anchor.md)
uses a second Jacobi character and different
right sides to orient each slope.

## The cost of the local character weights

Inside a progression \(v_i=v_0+pi\) of the
box construction, the step \(p\) is a power of
two times at most a power of three, hence a unit
at every selected wheel prime. For a singleton
one may choose such a step as well. The local
bits have period \(\ell\), so set
\[
 A_{\ell,b}(Y)=\sum_{i=0}^{\ell-1}
         a_\ell(v_{b+i})Y^i,\qquad
 H_b(Y)=\sum_{\ell\mid P}\frac{A_{\ell,b}(Y)}{1+Y^\ell}.
\]
The entire weighted geometric sum of length
\(J\) equals \(H_0(Y)+Y^J H_J(Y)\). The
endpoints use a common denominator. The
unreduced least common multiple has degree
\(1+\sum_{\ell\mid P}(\ell-1)\).

### Half of each primitive period vanishes

Take a primitive \(\ell\)-th root \(\xi\)
in characteristic two. The sums of its powers
over the two quadratic classes add to one.
Squaring either sum leaves it fixed since
\((2/\ell)=1\). Thus one sum is zero and the
other one. At every nonzero frequency the
affine progression permutes the input by a
translation and a scaling. Translation only
introduces a nonzero phase. Scaling permutes
the two classes. Exactly half the nontrivial
frequencies therefore survive. This support
is the same at both endpoints.

All poles are simple since \(\ell\) is odd,
and different prime denominators share only
the root one. At one the residue is
\((\ell-1)/2\bmod2\). Consequently the exact
degree of the common reduced denominator is
\[
   M=\sum_{\ell\mid P}(\ell-1)/2+
       \left(\#\{\ell\mid P:\ell=7\bmod8\}\bmod2\right).
\]
The three degrees for the 15-prime, two-prime
and 889-prime solutions are **1,880, 306,170
and 10,106,756**, respectively. Before reduction
they are 3,761, 612,341 and 20,213,513.
A product tree with gcd reduction constructs
both endpoint numerators and the denominator
using quasi-linear polynomial work in their
unreduced size. No sweep of length \(P\) is
needed for these rational functions.

### Rational blocks with a weight on either side

On each [rectangle](quadratic_line_radius_box_phase.md)
write \(J\) for the length of the side carrying
\(a\) and \(K\) for the other length. Split both
progressions at three so that only unit terms
remain. Their steps have at most one factor of
three, hence every inner ratio at the required
primitive phases has order at least three, a
power of three coprime to all primes in \(P\).
No denominator is zero at these points. Singleton
progressions can use the same choice of steps.

* With the weighted side outside, take baby
  length \(s=P\lceil\sqrt J/P\rceil\). Its weights
  repeat identically on each giant block.
  Multiply the two original numerator coefficients
  at baby \(i\) by its bit and use the original
  denominator. Form the bits by a Jacobi evaluation
  on units or the XOR of local signs with the
  specified zero convention. This costs
  \(\widetilde O(\sqrt J+P)\) field operations,
  plus generation of at most that many weights.
  If \(J<s\) just take the short tail.
* With the weighted side inside, let
  \(H_b=A_b/D\) after reduction. For outer
  ratios \(Yw^i\) and leading weights \(r^i\)
  in a baby block, combine the fractions with
  denominator \(D(Yw^i)\) and numerators
  \(r^i A_0(Yw^i)\) and
  \(r^i w^{iJ}A_J(Yw^i)\). Multiply the second
  numerator by \(Y^J\) after evaluation. The
  common tree degree is at most \(sM\).
  With \(s=\max(1,\lceil\sqrt{K/M}\rceil)\),
  splitting the tail and evaluating the giant
  steps costs \(\widetilde O(\sqrt{KM}+M)\).
  A direct tail costs at most \(sM\) up to
  logarithmic factors.

Use the cheaper direction. For a progression
of fixed selector valuation \(\lambda\), the
lengths before rounding are bounded by powers
of two whose product is \(O(X^2/2^\lambda)\).
The two geometric tails for
\(\min(\sqrt J,\sqrt{KM})\) meet at \(J=KM\),
giving \(O(M^{1/4}\sqrt X\,2^{-\lambda/4})\)
when summed over shells. Trimming and the
unit splits multiply the number of pieces by
a constant. Singletons and rounding fit in
the additive setup term. The unweighted term
uses the original tree. Altogether this gives
\[
    \widetilde O\left(M^{1/4}\sqrt X+a^2(P+M)\right)
\]
field operations for one supplied phase, with
space bounded by the same order of field elements
using the product and remainder trees. Generating
each outer weight costs polynomial work in
\(\log P\) and the bit length of the arguments.
The \(a^2 P\) rounding allowance is below the
first term even at \(P<2^{12645}\). The factor
\(M^{1/4}\) in the bound is 6.585 and 56.384
for the two full-rank solutions. It is a cost
in a different calculation from the separated
channel count.

### Remaining scale and an absolute limit for this mask

For independently variable tables retaining the
two signs modulo eight, the two Jacobi classes
and arbitrary unit residues modulo \(3h\), the
one-label bilinear rank is \(4\varphi(h)\).
Indeed the equal-sign matrix has rank two per
sign, both classes occur on selected lifts by
CRT, and the [three-lift matrix](quadratic_line_radius_newton.md)
has rank \(\varphi(h)\). This is the equal-sign
implementation. For the full tagged word take
one lift per unit. The 8,192 target permutations
have disjoint supports, giving rank at least
\(4\varphi(h)/8192\) by coverage of the columns.
At drop seven this still exceeds \(2^{332192809}\).
Even a single bit per independent input at
320 decimal GB/s exceeds \(2^{332192742}\)
years. Arbitrary-table rank does not bound
the cost on the particular progression inputs.

There is also a limit independent of the rank
of the small linear systems. At offset \(k=P\)
the product has exactly the desired residue
at every prime used, so the sign is again positive.
Any such rule required to reject **every** nonzero
offset in the entire full or trimmed interval
must have \(8hP\ge X^2\). This implies
\(h>2^{331437381}\) even using the entire
755,450-bit fixed wheel. Allowing primes of
the seed as well gives \(P\le Lu<\sqrt X\),
still requiring \(h>2^{249144622}\).
These conclusions concern a character separating
the whole interval of offsets. They allow other
ways of proving particular offsets irrelevant.
They also leave implicit evaluation of the final
trace open.

The zero-free implementation has a much earlier
cutoff. The offset interval has
\[
 1+\lfloor z\rfloor+\lfloor Bz\rfloor,\qquad
 z=\frac{3^{j+1}}{8(Q_0/X^2)},\quad
 B=2\text{ or }23/16
\]
consecutive integers. At \(j=10\) even the
trimmed interval has 48,031 nonzero rows, more
than the 41,003 available primes. Arbitrary
sign interpolation then fails by dimension,
though a particular right side could still work.
At \(j=13\) the trimmed interval has 1,296,861
integers. Since \(8h\) is a unit at every wheel
prime and each prime is below that length, no
column passes the zero-free test. Both counts
follow by inserting
\(1.123721768784<Q_0/X^2<1.123721768786\).
Thus even a specially chosen right side with a
negative sign needs \(j\le12\) in this construction.

### Replay and discovery budget

Run [the script](quadratic_line_radius_wheel_trace.py)
with the [one-thread command](quadratic_line_supply.md).
It checks the Legendre matrix, the full list of
Jacobi signs and Euler products at both outer
and inner ends and zero. The second run built
the 27-row and 1,778-row solutions in .314 and
.163 CPU seconds including the two-prime search
in the first time. The independent product checks
are included in the total below.

The nine eligible miniature heights used conductors
7, 17, 23, 31 or 103. Two heights were skipped
under the stated nonempty-offset and supply rules.
There were 1,378 ordered pairs, 31 nonzero lifts,
177 labels and 25 tagged words. The matching,
linear and signed modulo-four versions recovered
every bit and word. Omitting the character
changed six labels. Omitting the cofactor term
changed 36. All 82 labels in the one-sided
modulo-three branch passed, and using it for
the other branch broke 16 labels.

The rational tests checked 48 endpoint gcd pairs,
576 giant blocks and 96 weighted outer blocks.
Reusing the first numerator at the terminal
endpoint changed 572 blocks. The initial sign
run used 1.54 CPU seconds, 1.93 wall seconds
and 62,226,432 bytes peak RSS on the M4.
The combined pass used 1.20 CPU seconds, 1.36
wall seconds and 66,699,264 bytes peak RSS.
The finite calculations use ordinary polynomial
arithmetic on small fields.

The polynomial with these two channels is common
to all 1,024 draws. Acquisition must include its
construction, 8,192 phase shifts per draw, the
weighted traces and discarded terms. The same
[conditional floor and accounting](quadratic_line_radius_ternary.md)
allow 17,950–20,120 seconds per draw including
its share of the setup. That model separately
charges the raw positions, 75 reserve days,
a deterministic proof and its independent replay.
No target-size table has been built and no
discovery improvement follows from the sign
identities alone.
