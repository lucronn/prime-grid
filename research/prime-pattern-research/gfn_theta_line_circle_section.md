# One signed section of three norms across every address

## Protocol before the replay · December 21, 2026

On the [positive progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
test whether the [signed minus-eight series](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read)
has the same integer values as the [signed Gaussian](gfn_theta_line_circle_local.md#alternating-the-sign-on-an-ordinary-circle)
and an indefinite norm on **all** slots, including
repeated primes. Predict a relative factor
\((-1)^{(N-1)/8}\) on the Gaussian version away from
one modulo sixteen. Compare to direct conic counts
at every nonsquare one modulo eight through 65,536,
retain the second half for transfer and include
the square-axis, sign and unit-orbit controls.
Check both rational endpoint depths against the
original positive unary product and direct summation.
The real expression should reduce to
\(2T_m-T_k=(N-1)/8,\ 0\le k<m\) of weight
\((-1)^m\) for triangular numbers T. Check both
branches modulo three. Reject any discrepancy.

Use the [shared affine lifting idea](prime_norm_half_batch.md)
with rank as the third variable. Test whether one
three-dimensional congruence per folded low coordinate
produces every signed coefficient together. Use actual
positive starts. Predict an affine lift through
\(32D^2\) on the Gaussian branch for \(D=2^r\),
with one extra secant bit. Compare to direct box
enumeration at small widths, test every residue of
the odd start over complete cycles, use an incomplete
cycle and a larger transfer width. Include the fixed
low classes for sign folding, a dropped secant bit,
an extra precision bit and wrong signs. Compare
the predicted average number of modular reports to
the separate reads on the same panel. Require a
full bound on empty classes, rejected modular reports
and extraction of both endpoint powers. Charge any
fixed-dimensional solver at its actual complexity,
including preparation. Reject physical time credit
if only abstract counts improve. Aim for less than
one low-priority M4 CPU second. Use no physical
power, label fitting, GPU or cloud computation.

## Three equal signed counts

For any positive nonsquare \(N=1\bmod8\) put
\[
 \begin{aligned}
 J(N)&=\sum_{x^2+8b^2=N}(-1)^b,\\
 S(N)&=\sum_{x^2+16b^2=N}(-1)^b,\\
 R(N)&=\sum_{\substack{x^2-8b^2=N\\4b<x}}
                   \chi_4(x)(-1)^b .
 \end{aligned}
\]
All three sums range over positive x and b. Then
\[
 \boxed{J(N)=R(N)=(-1)^{(N-1)/8}S(N).}
\]
Writing \(T_k=k(k+1)/2\), the common first two
values also equal
\[
 \sum_{\substack{0\le k<m\\ 2T_m-T_k=(N-1)/8}}(-1)^m.
\]
Indeed set \(x=2k+1+4b,\ m=k+b\) in R. Then
\(N=2(2m+1)^2-(2k+1)^2\). At \(N=2\bmod3\)
exactly one of \(2m+1,2k+1\) is divisible by
three, with the two possible cases already
realized at 17 and 41.

Here is a proof of the signed transfer. The
[ordinary ideal counts](prime_norm_window_wheel_quarticthreeforms.md#exact-criterion)
give one representative per conjugate pair in
each of the fields \(\mathbb Q(\sqrt{-2})\),
\(\mathbb Q(i)\) and \(\mathbb Q(\sqrt2)\),
using imaginary or second coordinate \(2b,4b,2b\)
respectively. The real generator is totally positive.
Multiplication by \(3+2\sqrt2\) changes x to
\(3x+8b\) and b to \(x+3b\). Both factors of
the real sign flip. This sign is thus invariant
under changes of totally positive generator and
under conjugation. For the Gaussian use a generator
with odd first coordinate. Each sign is multiplicative
on elements with the displayed coordinate divisibilities,
by the two product formulas. Nonsquare excludes an
axis and every self-conjugate ideal here.

For a split prime p choose one of its two prime
factors and write its generator as \(a+c\sqrt d\)
in the indicated field. Use odd a, c even in
the Gaussian case and a totally positive generator
of norm p in the real case. The real choice exists
using the unit \(1+\sqrt2\) of norm minus one.
Conjugating this one factor changes the product's
second coordinate by twice c times an odd number.
In the real field the first coordinate changes
by a multiple of four. Thus in the three fields
the signs flip precisely for \(p=3,5,7\bmod8\)
respectively. In each such case, at exponent e,
the \(e+1\) allocation signs alternate. Odd e gives
zero. At \(e=2f\) their sum equals \((-1)^f\)
times the central allocation's sign. Inert primes
need even exponents and give only the central
allocation. This yields for \(p^{2f}\)

| p modulo eight | J | S | R |
| ---: | ---: | ---: | ---: |
| 3 | \((-1)^f\) | 1 | \((-1)^f\) |
| 5 | 1 | \((-1)^f\) | 1 |
| 7 | 1 | 1 | 1 |

For instance at seven the real central sign
\(\chi_4(p^f)=(-1)^f\) cancels the alternation
factor. This calculation is before dividing the
global ideal sum by two. If some non-one prime
class has odd exponent all three counts vanish.

At \(p=1\bmod8\) every allocation has the same
sign. To compare the three generators put
\(c_p=2^{(p-1)/4}\bmod p\), interpreted as a
sign. For \(p=x^2\pm8b^2\), \(x/(2b)\) is
a square root of \(\mp2\) in the field modulo p.
Thus \(c_p=(x/p)\), where parentheses denote
Legendre or Jacobi symbols. Indeed \((2b/p)=1\)
by reciprocity, since p is a square modulo the
odd part of b. In the two cases reciprocity gives
\((8/x)=(2/x)\) or \((-8/x)=\chi_4(x)(2/x)\).
In both,
\((2/x)=(-1)^{(p-1)/8+b}\).
Consequently each J and R prime sign is
\((-1)^{(p-1)/8}c_p\).

For the Gaussian put \(i=x/(4b)\bmod p\), so
\(2=-i(1+i)^2\). Then
\[
 c_p=(-1)^{(p-1)/8}\left(\frac{x+4b}{p}\right)
     =(-1)^{(p-1)/8}\left(\frac{2}{x+4b}\right)
     =(-1)^b .
\]
Here \(p=x^2+16b^2\) is twice a square modulo
\(x+4b\). The sign \((-1)^{(n-1)/8}\) multiplies
on integers one modulo eight, including the prime
squares in the table. Combining all local factors
and dividing the ideal sums by two proves the claim.
The Legendre calculation proves the identity without
requiring a prime factor list for the reader.

## A common coefficient with no precision loss

Take \(n=2^{23},\ s=112000000,\ X=2^{166096418}\),
\(H=2^s P w\), with P the product of primes from
five to \(2^{25}\) and \(w=w_0+6j\) odd uniform
on the [actual interval](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
It has \(W>2^{171700000}\) starts. For \(0\le i<n\)
put \(k_i=1+3i,\ N_i=1+Hk_i,\ t_i=Hk_i/16\)
and \(h=3H/16\). Every \(N_i\) is two modulo
three, one modulo sixteen and below \(X^2\).
Therefore by the [signed coefficient identity](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read),
for both \(a=1,2\),
\[
 \begin{split}
 [q^{t_j}]\frac{E(q)\sum_{v\in\mathbb Z}q^{12v^2+v}}
                       {(1-q^h)^a}
 &=\sum_{i=0}^j(j-i+1)^{a-1}S(N_i)\\
 &=\sum_{i=0}^j(j-i+1)^{a-1}R(N_i).
 \end{split}
\]
The first endpoint \(t_0<h\) excludes earlier
terms. No division or guard digit is needed.

The Gaussian numerator can also be written at
these t as
\[
 [q^t]\left(\sum_{v\in\mathbb Z}q^{4v^2+v}\right)
       \left(\sum_{b>0}(-1)^b q^{b^2}\right).
\]
On a physical slot \(x^2=1\bmod16\), so exactly
one choice of sign gives \(x=8v+1\). This identity
holds before division by either rational mask on
all contributing indices. A literal sparse scan
still has exponentially many summands. Instead
one can evaluate every endpoint by a common set
of affine sections below.

## All ranks inside one affine section

Choose \(D=2^r,\ L=32D^2,\ r+4\le s\).
For the actual choices also \(s+25<2r+5\).
Use a signed x with \(x=1\bmod4,\ -X\le x<X\).
Of the two signs of b with \(0<|b|\le X/4\)
take the one whose low class
\(\ell=b\bmod D\) is in \([0,D/2]\).
If \(\ell=0,D/2\) take b positive. Thus every
positive Gaussian pair is represented once and
has sign \((-1)^\ell\).

There are \(D/2+1\) sections. In one section
put \(b=\ell+Dj\). Determine \(x_0=1\bmod4\)
with \(x_0^2=1-16\ell^2\bmod L\), unique modulo
\(L/2\). For any target one modulo eight, start
at one modulo four and add \(2^{a-1}\) if needed
to lift a root modulo \(2^a\) through one more
bit, since the square changes by \(2^a\bmod2^{a+1}\).
The exact modular test for this section is
\[
 x=x_0+x_0^{-1}
   \left(\frac{H}{2}(1+3i)-(16\ell D+8D^2)j\right)
                                      \pmod{16D^2}.
\]
Indeed the correction to \(x_0\) is divisible by
\(2^{r+3}\), so its square vanishes modulo L.
Also \(16D^2(j^2-j)\) vanishes. Squaring gives
\(x^2+16b^2=N_i\bmod L\), and uniqueness in the
chosen x class gives the converse.

The three integers j, i and the quotient in this
linear congruence obey interval constraints on
b, i and x. For interior \(\ell\) the b interval
can include zero as that class cannot realize zero.
Thus a [fixed-dimensional integer feasibility test](https://doi.org/10.1287/moor.8.4.538)
suffices for **the whole clipped section**, including
empty sections. Bounds of polynomial bit length
on the quotient follow immediately from the box
and least residue coefficients. To list points,
bisect each coordinate range recursively and prune
at infeasibility. For a box of total coordinate
bit length B this needs at most one root test plus
\(2B\) tests per report, rounding lengths upward.
Every visited internal node that branches has a
report below it, and the depth is at most B.
An equivalent basis search can use the
[three-coordinate enumeration technique](prime_norm_window_joint.md).
The complexity claim here uses the fixed-dimensional
test only. No price for polynomial bit arithmetic
is assumed.

Verify the integer equation at every modular report.
Accumulate \((-1)^\ell\) at the report's rank only
on equality. A single pass serves both endpoint
powers. For a required precision of ten bits a
packed vector of n residues needs 10 MiB, plus
the solver workspace. Two successive prefix sums
give the two rational replies. If only the parity
vector is needed this takes 1 MiB. Counting only
the true equality hits would omit the dominant
rejected work.

## Price over the actual starts

Fix \(i,\ b>0\) and put \(a=v_2(k_i)\le24\).
A necessary condition at x is
\[
 v_2(x^2+16b^2-1)=s+a .
\]
This is a square congruence with target
\(1-16b^2+2^{s+a}\) modulo \(2^{s+a+1}\).
It selects one x class modulo \(2^{s+a}\)
with x one modulo four. There are exactly
\(2X/2^{s+a}\) such x in the box. Each then
requires one odd w class modulo \(L/2^{s+a}\),
because \(P k_i/2^a\) is odd. On the progression
\(w_0+6j\) the period is \(L/2^{s+a+1}\).
The modular report mean per rank over a full
cycle is exactly
\[
 \frac X4\cdot\frac{2X}{2^{s+a}}\cdot
 \frac{2^{s+a+1}}{L}=\frac{X^2}{L}.
\]
The folding of b is bijective, with square and
sign unchanged. For a partial cycle the relative
error is at most \(L/(2^{s+a+1}W)\), below
\(2^{-62000000}\) at both physical choices. This
bound uses no model of prime labels, and includes
all rank multiplicities even at highly even \(k_i\).
No truncation of the number of reports is required.

For q ranks count the leading sections and expected
reports together as the work proxy
\[
               D/2+1+qX^2/(32D^2).
\]
The counts refer separately to a section setup
and a modular report, which have different costs.
A fixed polynomial in the input length per counted
object suffices for the whole procedure, including
the bisection overhead above. The minimum over
binary D follows by comparing adjacent exponents,
since the successive differences increase.

| Scan | r | Leading sections | Mean reports on full cycles |
| --- | ---: | ---: | ---: |
| One rank | 110,730,944 | \(2^{110730943}\) | \(2^{110730943}\) |
| All ranks together | 110,730,952 | \(2^{110730951}\) | \(2^{110730950}\) |

Counting each object once, the separate full scans
use \(2^{110730967}+n\) and the joint one
\(3\cdot2^{110730950}+1\), up to the report
errors above. The leading ratio is \(2^{17}/3\),
or 43,690.67× and 99.99771% fewer counted objects.
The individual searches can use two variables
instead of three. This comparison uses the same
full box for every slot. It measures the count
proxy for this specific construction, not a runtime
ratio or an advantage over other prime tests.
Even just the joint roots exceed \(2^{110730951}\)
setups. The [one-year reader budget](gfn_theta_line_circle_prefix.md#prices-and-independent-checks)
is 10,295,930.931 seconds, after generation and
reserves, deterministic proof and independent replay.
No measured campaign saving, 0% and 1.0000×. Keep
the [same matched estimate](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
The [fixed search](gfn_theta_line_circle_prefix.md#a-deterministic-fourteen-call-rule)
can reconstruct every signed query from this vector
with the same .50384049 / .50102081 assumed
nominal / .99 net lower bounds. These odds do not
make the section count affordable.

## Reproduction and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_section.py
~~~

The [replay](gfn_theta_line_circle_section.py)
matched all three integer counts and the triangular
difference for 4,005 and 4,059 nonsquares in the
two halves of the range through 65,536. Dropping
the real character produced 915 and 909 errors.
Dropping the Gaussian relative sign produced 639
and 575. The excluded square 25 gives \(J=0,S=-1\).
At \(H=160,640,1792\) both Euler endpoint powers
matched all 384 queries. Omitting the unit in the
linear weight gave 159 mistakes.

At \(r=3,4,5\), take \(s=r+4,\ P=5,\ X=2^{r+6}\)
and three ranks. Enumerate each section directly
at these sizes, comparing with roots lifted anew
for each b and rank, and a literal box on the first
start. The 56 starts gave 21,504 modular reports,
exactly 384 per start in the full-cycle averages.
The three shortened cycles gave 1,920, 4,984 and
11,160 reports. All 140 true points reproduced
the 168 directly evaluated signed sums with zeros.
Dropping the secant correction changed 21,504
report memberships. Demanding one more bit from
the same linear formula changed 10,752. These are
symmetric differences of report sets. The large
fixed-dimensional solver was not benchmarked.

The final one-thread M4 run took .13 CPU / .14
elapsed seconds. Including the first run, .25 CPU /
.28 elapsed, peak 20,512,768 bytes. No fitted model,
target input, GPU or cloud. The next question is
whether a block of low residues can be handled by
one aggregate before any individual root lifting.
A faster fit per section still leaves the exponential
number of sections.
