# Polynomial probes evaluated separately at each label

## Protocol · 2026-12-18

Can low-degree probes fitted to each individual
input escape the [external product bound](quadratic_line_external.md)?
Allow any fixed library of polynomials in the raw
index \(i\) with arbitrary integer coefficients
including the target power of two. Allow the
choice of many probes, their order and their
multiplicative combinations to change by index
and by earlier answers. Include rational probes
on the locus where the denominator is invertible,
charging denominator failures as hits. Admit
the favorable assumption that every detected
proper gcd leads to free rejection of the input.

1. Prove the quartic \(F(i)=N_i\) primitive
   and irreducible over the rationals at each sign.
   Try to cover every proper gcd of a fixed
   \(G(i)\) by one integer independent of \(i\),
   including content, a zero resultant and
   nonmonic coefficients. Check the bound
   \(4(b+\lceil\log_2(d+1)\rceil)+d(4k+10)\)
   for degree \(d\) and all coefficients below
   \(2^b\) in magnitude. At \(B=2^{67}\) price
   the number of quartic companion probes,
   linear ones and one large degree. Compare
   to the \(2^{26}\)-position scan.
2. On all 2,720 existing labels at \(k=12,14,16,18\),
   use both signs and raw controls. Compare
   the polynomial expansion to direct norms.
   Cross-check resultants by a Sylvester
   determinant. Try the values at neighboring
   positions, opposite sign, doubled position,
   a reflected input, derivative, a constant,
   a linear form, repeated factors, a polynomial
   multiple and zero. Include rational probes
   with nonunit denominators, a mixed product,
   and test all screened incidences. Require
   at least one proper hit, one full multiple
   and a failure of a single fixed-shift table
   when changing the shift.
3. Check a different kind of implicit probe
   suggested by prime-researcher. For the two
   \(k=12\) screened lines use a product of
   all numbers \(\pm1\bmod16\) above the wheel
   and below a common square-root ceiling.
   Compare streamed residues, the positive gcd
   probe, and deterministic primality. Validate
   that a result equal to the entire label also
   certifies a composite here. Include the work
   to acquire residues at target height and the
   worst-case bit length of the reduced probe.
   For the miniature only, if the direct ceiling
   exceeds \(2^{20}\), use an exact blocked
   factorial identity or a smaller instance.
   No target powers or target factorials.

Use one low-priority thread. Report the direction
of the bound and the exact source of any observed
shortcut. No training, new prediction labels or
accelerator.

### Refinement before replay

Also test clearing only powers of two in the
remainder of a probe modulo the quartic. Use
integer pseudo-division, then remove common
powers of two from the coefficients. Compare
the gcds at every index, including degree eight
and an actual multiple of the quartic. For
rational functions first cancel common polynomial
factors. Test the error from skipping cancellation
on \(FG/F\). Compute the miniature split product
using the paired factors \((16j)^2-1\) in blocks
of 128, with boundary terms included exactly once.
Use both signs together and verify the result
of every gcd independently by the small factors
and their counts in the two residue classes.

### Seed-dependent extension after the polynomial replay

A fixed library by itself might miss important
types of probes made from the other positions.
Condition on the entire odd stride and on the
least significant \(252-m\) bits of the uniform
start. At each rank independently allow a new
library with total resultant charge \(2^{67}\)
or \(2^{70}\) bits. These libraries may be arbitrary
functions of the revealed information and the
rank. They may be evaluated adaptively on the
actual input. Use the common-prefix bound
unconditionally, then charge the tail on the
conditional progression of length \(2^m\).
Only a first moment for that tail is available.
Also check an arbitrary contiguous unrevealed
block of \(m\) start bits with both high and
low bits fixed. Charge both wrap endpoints.

Use the earlier cutoffs through \(2^{88}\) and
thresholds 100,000 and 650,000. Allocate fractions
1/8, 1/4 and 1/2 of the common gap to a shortage,
the rest to the tail. Price one draw and up to
307 uniform-marginal draws, one uniform final
guess and the broad mean assumption. For each
budget find the smallest sufficient number of
unknown bits for the tested bounds. Check the
full start and 80, 84, 96 unknown bits. Price
probes consisting of the neighbors, the whole
product of other labels and signed sums of
arbitrary fixed subsets of the scan. Count
every polynomial branch at every possible wrap
point and bound coefficients after translation.

On a period of 32 enumerate every position of
a contiguous unrevealed block of 1 through 5
start bits, fixed outside bits, odd stride and
rank through 7. Test the split-interval bound
at each residue of 3, 5, 7 and 11, including
a failure when the extra endpoint is omitted.
Test all cyclic translations for a signed sum
on the miniature \(k=12\) negative line against
the directly evaluated polynomial pieces.

## A uniform obstruction for polynomial gcd probes

Let \(F(i)=A^2-2(B-c_i^2)^2\) be the actual
[raw quartic](quadratic_line_power.md), where
\(B=K^2+(K+1)^2\), \(A=2K^2-1\),
\(D=2(K+1)^2-1\) and \(c_i=\sigma-K-(L/8+1+2i)X\).
Here \(K=2^k,\ k=83048208,\ L=2^{256},\ X=K/L\).

The leading coefficient is \(-32X^4\), a signed
power of two. The constant is odd. Hence \(F\)
is primitive. At a root, \(c_i^2=B\pm A/\sqrt2\)
has degree two over the rationals and norm
\(B^2-A^2/2=D^2/2\). This norm is a nonsquare.
Thus \(c_i^2\) is a nonsquare in the quadratic
field, so \(c_i\) and its affine preimage have
degree four. This proves irreducibility.

For any integral \(G\) of degree \(d\) and
coefficients of magnitude below \(2^b\) put
\(J_G=\operatorname{Res}_i(F,G)\).

* If \(J_G\ne0\), the Sylvester adjugate gives
  integer polynomials \(U,V\) with \(UF+VG=J_G\).
  In particular \(\gcd(F(i),G(i))\mid J_G\)
  for every \(i\), with multiplicities.
* If \(J_G=0\), irreducibility and Gauss's
  lemma give \(F\mid G\) over the integers.
  This includes the zero polynomial. The gcd
  is always the full candidate. A probe whose
  only signal is finding a **proper** divisor
  gains nothing from this case.
* With \(\|\cdot\|_1\) the coefficient norm,
  \(\|c\|_1<5K/4,\ B<3K^2\) give
  \(\|F\|_1<46K^4\). Hadamard on the four
  rows of \(G\) and \(d\) rows of \(F\) gives
  the conservative bound in bits
  \[
    b_G=4(b+\lceil\log_2(d+1)\rceil)+d(4k+10).
  \]
  The total charge is additive over the
  nonzero resultants. No resultant has to be
  constructed in the target calculation.

Consequently the **one** fixed external product
of the nonzero absolute resultants covers all
proper gcds from this library, even when the
actual choices differ at every index. Multiplying
any subset of the probes cannot create a new
prime divisor. A change involving addition of
selected probes requires coverage of the resulting
polynomial. A method that ranks labels by some
other observation needs a separate argument.

For rational probes cancel common polynomial
factors, then charge the numerator and denominator
of the reduced ratio. Where the denominator is a
unit, a proper gcd equals the numerator gcd. A
nonunit denominator can itself yield a proper
factor covered by its resultant. A denominator
identically divisible by \(F\) cannot be inverted
at any position. Counting the original zero
resultants of \(FG/F\) would miss hits from \(G\).
This matters even in the miniature.

A prime-researcher refinement allows reduction
of any \(G\) in \(\mathbb Z[1/2][i]\) modulo
\(F\) before charging its size. Multiply by
powers of the leading coefficient and subtract
multiples of \(F\) until the degree is at most
three. Clear powers of two. All \(F(i)\) are
odd, so every resulting gcd is unchanged. This
also covers a large formal degree when a small
remainder can be certified independently.

### Capacity of the bound

At \(b=4k+10\), a total resultant budget
of \(2^{67}\) bits covers the following libraries.

| Degree | Charge per probe in bits | Simultaneous probes |
|---:|---:|---:|
| 1 | 1,660,964,214 | 88,848,363,706 |
| 4 | 2,657,542,748 | 55,530,227,199 |
| \(2^{26}\) | 22,293,085,584,322,964 | 6,619 |

One polynomial of degree 444,241,819,600
also fits by the displayed bound. For a fixed
library all of this is granted to **each**
position under the [same external product](quadratic_line_external.md).
The upper probability of tenfold removal on one
draw is below .00008620 including overrun risks.

## Let the probes depend on almost the entire draw

Draw the usual start \(a\) uniformly and stride
\(s\) uniformly odd modulo \(R=2^{252}\).
Reveal \(s\) and all but a fixed block of \(m\)
consecutive bits of \(a\). For each rank \(r\)
allow a **different** library based on the
revealed data and \(r\), with total resultant
charge at most \(B_0\) per rank. Choices within
the library may still use the full label. This
allows much more information than a small fixed
menu.

Conditionally, \(i=(a+rs)\bmod R\) ranges over
an arithmetic progression of \(2^m\) terms with
power-of-two step, split into at most two pieces
by wrap. If the unknown bits are the high bits,
the set is a complete residue class in \([0,R)\),
so use one piece. For odd \(p\) each root hits
at most \(2^m/p+e\) terms, where \(e=1,2\)
respectively for a high block or any block.
The product for this rank is fixed given the
revealed data. Its primes above \(2^z\) hit with
conditional probability at most
\[
 h=4\lfloor B_0/z\rfloor(2^{-z}+e2^{-m}).
\]
This bound uses only degree four and the
conditional progression. Sum over ranks, then
uncondition, obtaining at most \(Wh\) expected
tail hits. No conditional variance assumption
or independence among the ranks is used.

Grant every prime through \(2^z\) for free to
every library, using the [common prefix lower
fraction](quadratic_line_external.md) \(\alpha_z\).
The count of survivors of this fixed prefix
obeys the **unconditional** variance bound.
Put \(g=W\alpha_z-T>0\). The probability of
at most \(T\) labels remaining is at most
\[
 D(\alpha_z,W\alpha_z-fg)+\frac{Wh}{(1-f)g}
\]
by Cantelli and Markov, plus the same capacity
and strike charges as before. Optimize over
the declared \(z,f\). For one uniform guess
among the remaining positions of any selected
draw, allow 307 draws and add the cumulative
prime-count charge \(307\cdot1.30/T\). This
last step assumes the global prime mean ceiling
and the earlier one-millisecond raw cost. Keep
75 reserve days and two 25.721604-day paths.
All polynomial preparation and testing is free
in this optimistic bound.

| Charge per rank | Unrevealed high bits | Prefix exponent | Per-draw risk at \(T=100000\) | Yearly success upper |
|---:|---:|---:|---:|---:|
| \(2^{67}\) | 80 | 80 | .00150319 | .465468 |
| \(2^{67}\) | 84 | 84 | .00032084 | .102487 |
| \(2^{67}\) | 96 | 84 | .00023061 | .074787 |
| \(2^{67}\) | 252 | 84 | .00023059 | .074781 |
| \(2^{70}\) | 80 | 80 | .01072710 | 1 |
| \(2^{70}\) | 84 | 84 | .00154708 | .478944 |
| \(2^{70}\) | 96 | 84 | .00086251 | .268780 |
| \(2^{70}\) | 252 | 84 | .00086233 | .268726 |

The first sufficient widths on this grid are
80 and 84 high bits, or 81 and 85 bits in an
arbitrary fixed contiguous block. At 650,000
the bounds under the full number of redraws
were inconclusive for both budgets, even when
all 252 bits were hidden. The one-draw upper
probabilities there were .003984 and .025402.
A probe selected using an unrestricted function
of all start bits may escape this argument.

### Whole draws as companions

Fix a rank \(r\). Each other position is
\(i+u\) or \(i+u-R\), with \(u=(r'-r)s\bmod R\).
Every translated \(F\) has coefficient norm
below \(2^{4k+10}\) since the translated affine
\(c\) has norm below \(1.5K\). Charging both
polynomials for every other rank gives
356,689,344,384,351,048 bits, covering the
product of **all** other candidates and every
subproduct. The [pair bound](quadratic_line_reuse.md)
is sharper for this special case.

For a signed sum over a subset fixed given
the revealed data, there is at most one
breakpoint per rank in the index \(i\).
All terms change branch only at those ordered
breakpoints. Thus the sum has at most \(W+1\)
polynomial pieces, each of degree at most four
and height below \(2^{4k+36}\). The charge is
178,344,684,486,582,980 bits per signed sum.
Even **827 separately chosen signed sums per
rank** fit the smaller budget. This argument
covers proper-divisor elimination by their gcds.
It requires a new charge for additional possible
sums selected using the unrevealed bits.

## A short, draw-dependent probe with expensive acquisition

Take \(U=2^{2k+1}>\sqrt{N_i}\) on every input.
Form \(M\) as the product of all screened labels
in the draw. Put
\[
 P=\prod_{\substack{2^{36}<j<U\\j=\pm1\bmod16}}j,
 \qquad H=\gcd(P\bmod M,M).
\]
Every screened composite has a prime factor
in this range. Every target prime exceeds \(U\)
and is coprime to \(P\). Hence
\(\gcd(H,N_i)=1\) exactly for the primes, even
if some rejected values give the full gcd.
The reduced \(H\) has at most
\(W(4k+2)=22293083718680576<2^{55}\) bits.
The small output in relation to the library
budget is possible because it depends on the
whole draw. The static \(P\) is far larger.
Even a literal product of the paired factors
\((16j)^2-1\) takes on the order of
\(2^{166096413}\) pairs. Intermediate storage,
reduction and per-label extraction are additional.
No feasible target evaluation follows from the
small size of the output.

## Replay

Use [quadratic_line_probes.py](quadratic_line_probes.py)
with the [one-core command](quadratic_line_supply.md).
All 96 Sylvester determinants and 35,360 raw
gcd comparisons passed, with 1,701 proper
hits, 145 screened proper hits and 8,168 full
gcds. There were 2,671 legal divisions and 49
nonunit denominators. Skipping cancellation
lost 49 proper hits. Applying the one-shift
resultant to different probes failed in 657
cases. The cubic remainders preserved every gcd.
Among 429,312 conditional residue comparisons,
omitting the wrap correction failed 2,624
modulus checks. All 2,048 translated sums
agreed with the direct cyclic evaluations.

At \(k=12\) use \(U=2^{25}\) and wheel through
63. The two signs gave 18 survivors. The blocked
4,194,296-factor product took 0.696 CPU seconds
including the terminal gcd. The 895-bit joint
modulus yielded a 488-bit probe. Each prime-power
valuation was independently counted by the
number of multiples in the two split classes.
There were three primes, eight proper gcds and
seven full gcds on composites. For comparison
the preceding polynomial and miniature control
pass took 1.22 CPU seconds overall. The final
M4 replay used 1.41 CPU seconds, 1.55 wall
seconds and 60,932,096 bytes peak RSS. No large
powers, new prediction labels, GPU or Colab.
