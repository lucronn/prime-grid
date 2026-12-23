# Mixed differences after the Euler rotation

## Protocol · 2026-12-20

Read the [paired scalar](prime_norm_window_radix.md)
using [the Euler coordinates](prime_norm_window_regular.md).
Test a common \(T\)-point block for each signed index
such that both quadratics permute the residues modulo
\(T\). Check the endpoints and shift the horizontal
block by one place to choose the first coefficient
after low-residue selection. Include every rank and
all four translates before pricing the first nonzero
Hasse order. Compare the complete paired sum, the
two mixed differences and the projected high-word
formula on small powers of two. Break the Euler
origin, the choice of horizontal endpoint and the
low-residue carry. Require each error to be visible.

For a second test use only the physically sampled
starts. Vary all 24 free high words by a common
cyclic increment, holding their relative differences
and the passing wheel digits fixed. Test the mixed
finite difference of order \(Y-Y/4096+8\), where
\(Y\) is the free high-word period. Predict a
reduction to 4,096 copies of two eight-rank edges
per quartet. Charge wraps. Check the exact signed
edges on small words, with even and odd masks, and
bound the derivative's probability by the first-prime
sieve on the actual draw under Dirichlet GRH. Target
disagreement above .00003 for every lower-degree
binary binomial polynomial on those orbits. Check
also a smaller error allowance at order \(Y-Y/32768+1\).

Price the acquisition of a full shift word and the
scope of the result for a single desired bit. Use
only tiny offline one-thread arithmetic on the M4.
No fitted model, predictive holdouts, production
labels, accelerator or cloud work. Reject a mixed
identity on any exact mismatch.

### Additional checks before the second replay

Include rank and translate tag masks as well as the
all-ones parities. Add a shift mask at multiples of
\(A^2 M_0\) before projection. Compare its multiplicity
with a direct high-word cyclic product. Test the exact
shift rank against a binary matrix calculation on small
periods and include a repeated-start cancellation.

## Result

The entire signed pair, rank mask and four translates
have one exact finite-difference description. On the
padded Euler product with \(B=A/2\), the paired order
after selecting the required low word is \(2T/B-1\).
The all-rank and all-translate operations add \(32767\)
and \(3P/A\) to this order. The result still has cyclic
shift rank above \(2^{221461847}\), including the first
24 quartets together except on a draw of probability
below \(2^{-91}\). The padding matters to this statement.

On the **actual** paired first answer, let \(Y\) be the
number of free high words. Vary all 24 by the same
cyclic increment. A binary binomial polynomial of degree
below \(Y-Y/4096+8\) disagrees on more than **.00003841185**
of accepted draws under Dirichlet GRH. Its coefficients
can use the entire rest of the draw, including every
relative high word. The error is for reproducing the
first bit. It can occur on a draw with no prime.
This calculation leaves single-input algorithms that
do not build a low-degree shift model open.

## Two permutation blocks in a common product

Put \(r=166096404,\ T=2^r,\ P=T^2/2^{18}\),
\(A=2^{110730963},\ B=A/2,\ K=AM_0\) with \(M_0=WJ\)
as in the [physical draw](prime_norm_window_strips.md).
The [Euler bijection](prime_norm_window_regular.md) maps
all signed sites at even target \(t\) to
\[
     L(w)+E(h)=9t/2,\qquad
     L(w)=12w^2+7w,\quad E(h)=h(3h+1)/2 .
\]
Use \(w=1-T/2,\ldots,T/2\) and
\(h=h_0,\ldots,h_0+T-1,\ h_0=(1-T)/3\).
The latter is integral since \(r\) is even. At the actual
targets \(9t/2<16416P\), so \(|w|<T/8, |h|<T/4\) by
the positive leading terms. The two blocks contain these
ranges. Everywhere in the padded rectangle the sum lies
in \([0,4T^2)\). In particular the cyclic product at
length \(4T^2\) recovers each ordinary answer without
guarded aliases.

The difference quotient of \(L\) is odd. The polynomial
\(E\) is integer-valued. If \(h,h'\) have the same parity,
\(E(h)-E(h')=(h-h')(3(h+h')+1)/2\) has valuation
\(\nu_2(h-h')-1\) when they differ. At opposite parity
equality of residues modulo \(T\) would require
\(h+h'=2h_0-1\bmod 2T\). The sum of two distinct
indices lies strictly between the consecutive permitted
values \(2h_0-1\) and \(2h_0+2T-1\). Thus both blocks
are permutations modulo \(T\).

For any such block \(J\) of exponents, over the binary
field set \(X=1+z\). The first terms are
\[
 \sum_{e\in J}X^e = z^{T-1}(1+u z+O(z^2)),\qquad
 u=\frac{\sum_{e\in J}e-T(T-1)/2}{T}\pmod2 .
\]
Indeed modulo \(z^T\) the sum is the complete geometric
series. The coefficient at \(T\) equals the parity of
the sum of the quotients by \(T\), by Lucas. On the
horizontal block beginning at \(-T/2\) the quotient
sum is \(T^2-T/2-1\), odd. Moving it one place adds
an odd number, because the quotient of the difference
of the endpoint energies by \(T\) is odd. On the Euler
block it is \((T-1)(T-2)/6\), odd. Therefore the two
chosen blocks have combined product
\[
                  z^{2T-2}(1+z+O(z^2)).                \tag{1}
\]

## Selection and finite differences

All shifted levels use the same low residue
\(c=9t/2\bmod B=B/2-1\), which is odd. This follows
from \(9t=A/2-2\bmod A\). Let \(\mathcal C_{B,c}\)
keep exponents \(c\bmod B\) and divide their difference
from \(c\) by \(B\), calling the resulting indeterminate
\(Z\). Apply it to the product in (1), obtaining \(R(Z)\).

Factor out \(z^{2T-B}=(1+X^B)^{2T/B-1}\) before
selection. In the remaining product, modulo \(z^B\)
the only terms are \(z^{B-2}+z^{B-1}\).
The first has precisely the even exponents below
\(B\) in \(X\), and the second has them all. Consequently
the odd residue \(c\) has coefficient sum one. The
selected product has **exact** multiplicity
\[
                       \nu(R)=2T/B-1=2^{55365443}-1
\]
at \(Z=1\). With the unshifted horizontal origin the
first possible term at the odd residue is lost. It
is important to project the *product*, including the
carry from adding its two low residues.

Write \(Q=4T^2/B=2^{221461848}\) and \(\Pi=P/A\).
Use \(Z^Q=1\). For rank polynomial \(C\), translate
polynomial \(D\), and shift polynomial \(V\) whose
coefficients are the corresponding bits, the scalar
at offset \(o=(9t_0/2-c)/B\) is the coefficient at
\(o\) of
\[
      R(Z) C(Z^{-9M_0}) D(Z^{-9\Pi})
                   V(Z^{-9 A M_0}).                    \tag{2}
\]
Here shifts add \(uA^2M_0\) to \(t\). All physical
offsets are inside the ordinary range. With nonzero
masks the multiplicity, capped at \(Q\), is
\[
          \nu(R)+\nu(C)+\Pi\nu(D)+A\nu(V).
\]
This follows from the odd unit multipliers and
\(1+Z^{2^j}=(1+Z)^{2^j}\). In particular the
complete rank and translate masks are the finite
differences of orders \(32767\) and 3 at their own
steps. For a bit-\(j\) tag on a \(2^a\)-term axis
their orders become \(2^a-1-2^j\), since only the
corresponding factor is absent. The two \(T\)-point
axis sums are themselves differences of order \(T-1\)
on the two quadratic indices. Thus (2) combines the
four differences before any per-rank traversal.
The original shift masks use \(V=1\).

To use the 24 starts at once, multiply by
\(\sum_j Z^{-o_j}\) and ask for the constant. Given
the passing wheel digits, each offset independently
has uniform low 100 bits since its free word has odd
multiplier \(9M_0\). Except with probability at most
\(\binom{24}2 2^{-100}<2^{-91}\) these residues are
distinct. Then reduction modulo \(Z^{2^{100}}-1\)
is nonzero, so the extra order is below \(2^{100}\).
The cyclic shifts of any binary word of length \(Q\)
span dimension \(Q-\nu\), since the multiples of its
polynomial form the ideal generated by \((Z+1)^\nu\).
This proves the stated rank on the whole padded orbit.
In particular this low-order cancellation removes
only a small part of a dense shift representation.
The physical range occupies part of that orbit and
requires a separate argument.

## Near-full degree on the actual common shift

Fix the same 24 quartets in the first decision.
For quartet \(j\) write \(z_j\) for the independent
uniform high word of length
\(Y=2^{221229713-\operatorname{bits}(W/J)}\)
in number of choices, with \(Y\ge2^{172345767}\).
Hold the accepted low words and
\(z_j-z_1\bmod Y\) fixed. The common translation
coordinate \(z_1\) is still uniform. The binary
binomial basis is \(\binom{z_1}{i}\bmod2\), \(0\le i<Y\).
Its degree is the largest index used. This also equals
maximum binary monomial weight when bit \(j\) has
weight \(2^j\). Forward difference \(1+S\), with \(S\)
the unit cyclic shift, lowers positive degree by one
and kills constants by Pascal's identity and periodicity.

Take \((J_*,l)=(4096,8)\) or \((32768,1)\),
\(D_*=Y/J_*\). Over the binary field
\[
  (1+S)^{Y-D_*+l}=(1+S^l)\sum_{q=0}^{J_*-1} S^{qD_*}.
\]
For the input to one quartet let \(a=z_j\bmod D_*\).
The shifts \(qD_*\) permute the grid \(a+qD_*\).
Except for \(a\ge D_*-l\), of probability \(l/D_*\),
the extra shift by \(l\) moves every grid point by
exactly \(l\) without a wrap. In the difference of
the two full 32,768-rank masks only the ranks
\[
                   [0,l)\ \cup\ [32768,32768+l)
\]
remain. This reduction takes place on the actual
paired scalar after all cancellations. For an arbitrary
rank mask replace the two edges by the symmetric
difference of the selected indices with their translate.

### Physical moments

Apply the [prime-first inequality](prime_norm_window_translates.md)
and the [linear gap argument](prime_norm_window_zero.md)
to these \(8lJ_*\) labels on a single quartet. For this
application use the whole interval \(0\le a<D_*\), querying
the extra \(l\) ranks even at the last grid point. The
short overhang stays inside the guarded bins because
the extra rank span is below \(2^{159847035}\ll P/32\),
and every rank shift preserves the wheel and guard squares.
Charge the difference from the true cyclic law by \(l/D_*\).

The same \(W/J\) mixed-radix low digit and the shortened
high interval give a contiguous pre-wheel parameter
interval of length \((W/J)D_*\). At fixed low digit the
free word is still longer than \(2^{166096404+6000000}\).
The endpoint errors of the expanded prime-first sieve lose
at most 15 bits before normalization, leaving at least
497 bits in the original \(2^{-512}\) allowance before
the wheel and squared-rate factors. Each off-wheel prime
is odd and exceeds \(2^{25}\). Given the first slot,
second translate and second edge rank, at most one
second grid index can vanish in the gap modulo that prime.
The slope \(K D_*\) is a unit. All distinct labels have
nonzero gaps, by distinct rank offsets and disjoint bands.
Thus the fraction in the rectangular gap average is
at most \(1/J_*\). The earlier bound becomes
\(12.05153+7.382/J_*<12.054\).

With \(p\) the nominal single-slot rate, \(8lJ_*p\)
lies between \(x_-=2(.0175689)\) and
\(x_+=2(.0175691)\). A single genuine prime in the
whole set gives odd parity unless there is a false
mark. Subtracting the ordered pair mean covers all
prime multiplicities above one. With the full false
union and the wrap debit, the chance of an odd
derivative in one quartet is at least
\[
 d=x_-(1-10^{-6}-2^{-23})-12.054x_+^2-2^{-100}
                        >.02025477005 .
\]
Its upper bound \(x_+(1+10^{-6}+2^{-23})+2^{-100}\)
is below one half. The derivatives of separate quartets
are independent on the original draw, prior to
conditioning on the relative words. Their XOR is odd
with probability at least
\((1-(1-2d)^{24})/2>.31466993966\).

On every common orbit a proposed polynomial of
lower degree has zero derivative. The same holds
for an arbitrary cyclic binary recurrence of order
at most \(Y-D_*+l\), since its annihilating polynomial
has multiplicity at one bounded by that order and
the remaining factor is a unit. An odd derivative
therefore needs an error at one of the \(2J_*\)
input shifts. Each shift preserves the original law.
The union bound gives the respective bit-error floors
**.00003841185** and **.00000480148**. If exact
reproduction is required, the proportion of orbits
needing degree at least the given threshold is itself
above .31466993966. A full dense cyclic representation
on such an orbit exceeds the annual traffic allowance
even at one bit per degree. Sparse high-degree formulas
and single-point access are outside this price.

## Calendar and replay

Use the [23-response schedule](prime_norm_window_zero.md)
on 7,340,032 positions with no prior exclusions,
the wheel through \(2^{25}\), 7,284 guard squares
and over \(2^{221229661}\) prime starts per slot
under Dirichlet GRH. The exact formula has the same
.500027405556 conditional net with seed, guard,
digit, false and .002002 execution charges. The
base-3 deterministic primary and independent base-6
replay cost 2,444,125.94 and 2,555,016.36 projected
T4 seconds. After 75 reserve days, one CPU second,
4,700 per real start and .0010003 per position,
19,018,314.47 seconds must cover all acquisition,
input handling, transfer, decoding and overruns.
Even one expanded axis of (2) has \(T\) entries.
No priced scalar evaluator follows from the order
formula. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for .50 on a T4 and
one concurrent M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_mixedsteps.py
~~~

The [replay](prime_norm_window_mixedsteps.py) checked
nine permutation blocks, 1,320 projected sections,
90 mixed orders, 600 extra tag and shift masks,
276 cyclic shift ranks, 360 physical comparisons with
2,296 repeated site visits, 22,428 unwrapped edge points
and 162 binomial thresholds. The wrong Euler start
failed on three blocks, the horizontal endpoint missed
15 leading terms, and the dropped carry changed 168
replies. Of 1,764 wrapped tests, 770 differed without
correction. A second run stopped on a missing iterator
import in the extra mask test. The corrected run used
.45 CPU seconds and .46 wall seconds. Three timed
M4 runs used 1.08 CPU seconds, 1.11 summed wall seconds
and peak 20,250,624 bytes RSS. These were internal
arithmetic checks, with no GPU, Colab, production
labels or predictive holdouts.
