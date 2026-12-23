# A single dyadic coefficient for the translated pairs

## Protocol · 2026-12-20

Use the [clipped pair construction](prime_norm_half_lottery_guard.md)
with its inert prime 11, TF25 and \(g=2^{2k-30}\).
Pad the number of starts to \(R=2^{22}\), keeping both
core labels per start. Test a simultaneous arithmetic
change of coordinates for both unary inputs. The
hypothesis is that the 23 varying bits of all addresses
can be read by a single high Hasse coefficient of two
translated binary polynomials with 23 additional
register factors. Require a proof for every drawn
slope. Compare the 64, 65 and full 69 projected bits
using the same pair and pilot price assumptions.
Charge the final colliding address and any guard alias.

* As an alternative to listing the original supports,
  distribute the address factors between the two inputs
  before the Taylor expansion at one. Allow arbitrary
  translations and cancellation. Test whether every
  such single-factor expansion still needs more than
  \(2^{127000000}\) nonzero terms at the physical sizes.
  Try bounding repeated low keys and occupied high
  buckets by counting differences of the two quadratic
  sequences separately. Test the passage from unique
  low keys to occupied high Hasse degrees. Check the
  failure of this inference without a uniqueness
  condition. No claim on finding just the intersecting
  terms without expanding a whole side.
* On \(g=512,1024,\ B=4,\ R=4,8\), use step \(F/B=3,5,7\).
  Take the first two origins with \(e_0=1\bmod4\)
  and exact valuation one at 11 in guard two. Keep
  \(e_{R-1}<g/2\). Also test every fourth degree from
  one through 61 as origin with no guard requirement
  when the same clip allows it. Compare direct positive
  counts, clipped sums and the actual binary Hasse
  transform with the degree-69 arithmetic. Check
  dropping the inverse, upper bit and guard and using
  a binary period of only \(g\).
* Separately test every odd dilation modulo 64 on both
  unary supports through 39. Split two address factors
  arbitrarily, try three translations and include the
  high factor. Compare the actual transformed support
  with a second direct binomial computation. Check a
  false inference on repeated keys. Use exact arithmetic
  at the physical scale only on exponents, prices and
  probabilities. No production primality runs.

### Arithmetic refinement before measurement

On the small grids the step is a unit at eleven.
Protecting the first guard alone leaves the other
guards free. Compare their exact extra terms and
require actual errors. Add grids at \(g=65536\)
with the same odd steps multiplied by \(121\).
Use the least protected origin on each and require
every guard to vanish. In the small transformed
support test drop the factor \(1+T+z^g\) when
counting the low half of the result and multiply
by its constant there. Use \(D=16,\ g=64\)
for splitting low and high, test the three shifts
0, 1 and 31, and check the whole transform through
\(2g-1\).

### Follow-up on support after the first replay

The first size bound passed. An independent
prime-researcher proposed counting the low collisions
using short divisors, high collisions by a nineteenth
moment, and allowing all shift lists to coalesce
at the low modulus via a rank bound. Try
\(D=2^{k+384}\) and up to \(2^{23}\) arbitrary
distinct cyclic shifts with nonzero field weights.
Aim for \(2^{156000000}\) occupied high Hasse
blocks on every valid unit dilation. Then fix the
dilation by inverting the entire odd multiplier
modulo \(2g\). For this canonical choice try to
average high-bucket collisions over the actual
slope word by counting signed products of the
odd slope and the small modular difference.
Require more than \(2^{k-630}\) occupied blocks
except on probability below \(2^{-65}\).

* At \(g=64,128,\ J=8,\ D=8,16\), take
  odd wheel surrogates 3, 5 and 15, both unary
  sequences through \(\lfloor4g/3\rfloor\) and
  every slope. Compare the pair count conditioned
  on the inverse with the signed product count.
  Include zero residues and a counterexample to
  discarding the odd wheel factor. Check all binary
  nonempty rotation masks through length eight
  before and after Taylor translation. Test both
  rank and support-union bounds including a
  support with rank smaller than the shift count.
  Keep the previous panel and run only the new
  controls and integer bounds in the follow-up.

The first sharper run stopped at the combined
counter check. On the clipped grids the short
quadratic differences cannot be a nonzero
multiple of \(g\). Keep them as they are, report
the exact zero count and add the artificial pair
\(0,g\) to test the diagonal-residue term in
isolation. Verify the wheel omission at individual
differences as well as on aggregate counts.

At physical degree also check the forward decoding
convention on the blank, both endpoints, a pair
crossing the middle boundary and a triple. Compare
all lifts at 65 and 69 bits. Check the duplicate
endpoint explicitly. Rerun the full small control
after this addition.

## Result

One coefficient at degree \(2g-1\) of a binary
Taylor expansion with register-valued weights gives
all three power sums on a rectangle of **4,194,304
translated pairs**. The address mask uses 23 binary
choices, with no feedback denominator. Reading 65
projected bits gives a conditional floor above
**.50385589**. All 69 bits give **.52523032**.
Both require affordable evaluation of the coefficient.

On the actual inputs, any explicit expansion of
even one of the two factors after distributing the
mask has **over \(2^{156000000}\)** nonzero terms,
uniformly in all unit dilations and monomial shifts.
For a specified full odd inverse the bound improves
to **over \(2^{166095790}\)** except on draws of
probability below \(2^{-65}\). These bounds permit
arbitrary sparse masks in the original cyclic
variable. They concern the cost of producing whole
transformed lists. Selecting a weighted sum of
complementary indices implicitly remains open.

## Normalizing the two coordinates

Use the [exact clipped construction](prime_norm_half_lottery_guard.md)
at \(H=2k=332192840,\ X=2^H,\ g=2^{H-30}\),
\(m'=11m=2^{d+1}11W_0\) and \(Q=2g\).
The extra factor 11 lets the first label at every
start satisfy \(A_i+48g=11\bmod121\).
Take \(R=2^{22}\) starts, independent uniform
\(0\le a<K=2^{k+400},\ 0\le b<J=2^{k+368}\)
and put
\[
  e_i=(A_0+m'a-7)/24+iF,\qquad
  F=m'(2b+1)/24=Bf(2b+1),\qquad
  B=2^{d-2},\quad f=11W_0/3.
\]
The larger rectangle still has \(2RJ<K\),
\(e_{R-1}<.334g\) and distinct labels
\(24(e_i+jg)+7,\ j=0,1\). The odd part \(f\)
is integral. In the common clip
\(I=g+e_{R-1}\), let \(U,V\) be the two
binary unary polynomials with exponents
\(a_u=2u(3u-1),\ b_v=v(v+1)/2\) respectively.
The entire product has degree below \(3g\).
In residue \(e_i\bmod g\) the offset two
is impossible by the valuation at 11, even
for the partially clipped diagonal.

Choose \(c\) with \(cf(2b+1)=1\bmod Q/B\).
For the stronger typical support estimate choose
the inverse modulo the full \(Q\). In either case
\(cF=B\bmod Q,\ cg=g\bmod Q\). Work in the
[degree-69 register](prime_norm_half_lottery_window.md)
with variable \(T\), adjoin \(z\) modulo \(z^Q\)
and put \(y=1+z\). Thus \(y^Q=1\).
For shifts \(s+t=-ce_0\bmod Q\) use
\[
   U_*=y^s U(y^c),\qquad V_*=y^t V(y^c).
\]
All of the label tests and their addresses are
encoded by
\[
 M=y^{Q-1-B(R-1)-g}(1+T^2+z^B)^{R-1}
                         (1+T+z^g).
\]
The requested word, before projection, is
\[
 \boxed{\displaystyle [z^{Q-1}] U_* V_* M
     =\sum_{0\le i<R,\ j=0,1} T^{2i+j}[x^{e_i+jg}]U(x)V(x).}
\]
Indeed \(1+T^2+z^B=T^2+y^B,\ 1+T+z^g=T+y^g\).
All binomial coefficients in row \(R-1\) are odd.
Factoring by the 22 binary places of \(R-1\)
gives the advertised 23 choices. The term of
\(M\) at address \(2i+j\) is
\(T^{2i+j}y^{Q-1-Bi-gj}\). The coefficient at
\(z^{Q-1}\) in \(y^h\) is one just when
\(h=Q-1\bmod Q\). The test therefore accepts
exactly \(a_u+b_v=e_i+jg\bmod Q\). The single
possible extra lift when \(j=0\) is already
excluded. This proves the identity without
testing separate starts. A compact input still
requires forming the odd inverse and handling
the two quadratic supports.

## Probability and price of the extra address

Use **forward** indices \(2i+j\) when decoding
the roots. At \(P=2^{23}-1\) the last position
has the same register value as position zero.
Credit only the first \(P\) labels and debit the
entire event that position \(P\) is marked. This
is a conservative coupling, including simultaneous
marks at both endpoints. All other addresses
are distinct.

Assume Dirichlet GRH and zero prior exclusions.
The [between-start proof and fixed-gap sieve](prime_norm_half_lottery_slope.md)
apply because \(2RJ<K,\ R<2^{25}\) and \(m'\)
has the same prime support. Each credited slot at
every slope has over \(2^{k+377}\) proof-eligible
prime anchors. Write \(L=2^{21},\ V_0=.2811039304,\)
\(C=.0790194197,\ \epsilon=8.4\cdot10^{-9}\)
and let \(\eta\) be the fixed-gap sieve upper,
below \(5.81\cdot10^{-13}\). Exactly \(P-1\)
ordered pairs of distinct credited labels share a
start. With \(F_{P,b_*}\) the guard-free
[window lower bound](prime_norm_half_lottery_window.md)
at output width \(b_*\), and triple credit \(t_{b_*}\),
the adjusted lower bound is
\[
 F_{P,b_*}
 -(P-1)(1/2-t_{b_*}/3)(\eta-C/L^2)
 -(V_0+\epsilon)/L .
\]
At 69 bits keep the seed and tie debits for
comparison. The underlying full register has
zero collision loss on distinct three-or-fewer
supports. The probabilities include .002002 for
execution and \(2^{-60}\) for the proof-distance
guard. No assumption of independent prime flags
enters this calculation.

| Bits | Net floor rounded down | Lifts |
|---:|---:|---:|
| 64 | .49784073 | 32 |
| 65 | .50385589 | 16 |
| 69 | .52523032 | 1 |

The budget uses 41,524,218 bytes at 16–80 seconds,
10,800 seconds for setup and 75 days reserve.
Charge the [primary and independent signed replay](prime_cube_compact.md)
each at 546,863,877 squares and 761,534,917
linear actions, priced .0066899224 and zero
to .001 T4 seconds respectively. Allow .001
seconds each for \(2R+R+69\) streamed actions
and for every counted visit. Charging \(2R\)
packed visits leaves **16,184,124–17,707,258**
seconds. Separately charging 65 or 69 visits
per slot leaves 15,647,253–17,170,387 or
15,613,699–17,136,833 seconds. Wheel and
origin construction, inverse, all coefficient
acquisition, traffic, decoding and retries must
fit. The support estimates below rule out
materializing these transformed lists.

## How much can cancel before multiplication?

This calculation is for each unary separately.
Take any one of the three field components of
the register. Before expanding at one, allow
multiplication by **any** nonzero polynomial
\(W(y)\bmod y^Q-1\) on at most \(2^{23}\)
cyclic shifts. Include any translation in \(W\).
This covers assigning any of the 23 factors of
the mask to either side, and arbitrary field
coefficients after merging duplicate shifts.
The transformations of the original mask are
units since \(T\ne1\) in each component.
The ordinary scalar case is included.

Write \(\mathcal A\) for the set of degrees
on the chosen unary. It has size between
\(2^{k-30}\) and \(2^k\) by inversion of the
quadratic at \(g<I<1.334g\). All differences
satisfy \(|t|<2g\). Each nonzero signed difference
occurs at most \(4\tau(|t|)\) times by the
[two factorizations](prime_norm_half_lottery_merge.md).
For the triangular input allow the two signs
and \(\tau(2|t|)\le2\tau(|t|)\).

### Isolating the low residue

Use \(D=2^{k+384}\). For every residue modulo \(D\)
the number of ordered pairs of *different*
degrees with that difference residue is
\[
                    < 2^{270}g/D .
\]
To see this strip the two-part of \(|t|\) from
the divisor count at a loss at most \(2k+1\).
Use the [short divisor bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorbit.md)
\(\tau(u)\le16\sum_{v\mid u,\,v\le u^{1/3}}d_8(v)\)
on the odd part. Here \(d_j\) counts ordered
factorizations into \(j\) positive factors.
For odd \(v\le(2g)^{1/3}<g/D\), there are at
most \(4g/(Dv)+1\le5g/(Dv)\) possible signed
differences in the required progression divisible
by \(v\). Use \(\sum_{v\le2g}d_8(v)/v\le
(1+\log(2g))^8<2^{224}\). The prefactor
\(4\cdot16\cdot5(2k+1)2^{224}\) is below \(2^{270}\).

Group the shifts by their residues modulo \(D\)
and select any one nonempty class. For each
original degree \(a\) in that class discard it
from the **counting argument** if another degree
in any class has the same low key
\(ca+\text{shift}\bmod D\). Because \(c\) is odd,
each competing shift specifies just one difference
residue. The total discarded is below
\(2^{23+270}g/D=2^{166096299}\). Different
shifts in the selected class acting on the *same*
degree remain together. There are more than
\(2^{k-31}\) isolated degrees, each with its own
low key and no contributions there from other
degrees.

### Occupied high blocks and rank

Represent a cyclic residue as \(r+Dh,\ 0\le r<D\).
For one fixed shift in the selected class count
the distinct high indices \(h\) of the isolated
degrees. If two hit the same \(h\), then their
difference \(t\) has \(ct\bmod g\) represented
in \((-D,D)\). There are at most \(8D\) possible
nonzero \(t\) even before checking which are
realized, since each residue modulo \(g\) has
at most four representatives in \((-2g,2g)\).
For \(p=19\), the ordered-pair upper including
the diagonal is
\[
  2^k+4(8D)^{1-1/p}
      \big(4g(1+\log(2g))^{2^p-1}\big)^{1/p}
      <2^{k+9600000}.
\]
Use Hölder and \(\tau(n)^p\le d_{2^p}(n)\),
by assigning copies of every prime to the
\(2^p\) membership patterns of the selected
divisors. Sum by bounding one of the factors
by the total divided by the product of the
rest. Cauchy–Schwarz gives at least
\(2^{2(k-31)}\) divided by this pair upper
many distinct high indices.

View the coefficients as a matrix with rows
indexed by \(r\) and columns by \(h\). For each
isolated degree its row is one cyclic shift of
the **same** nonzero high mask on \(Q/D\) places.
If \(H_*\) distinct shifts occur, their union
of supports has size at least \(H_*\), following
one fixed nonzero coefficient. A row basis must
cover that union and each basis row from this
collection has at most \(2^{23}\) entries. Thus
the rank of the entire matrix is at least
\(H_*/2^{23}\), including when rotations coincide.
The substitution \(y=1+z\) acts by invertible
Pascal matrices separately in the two coordinates
because \(y^{r+Dh}=(1+z)^r(1+z^D)^h\). Its
output has at least as many occupied high columns
as this rank. The resulting lower bound exceeds
**\(2^{156000000}\)**. It is simultaneous over
every odd dilation and sparse mask. An independent
prime-researcher supplied the short-divisor,
nineteenth-moment and coalesced-mask refinements
to the original \(2^{127000000}\) test.

### A stronger bound for the full odd inverse

Choose \(c=(f(2b+1))^{-1}\bmod Q\). Large
concentrations in the high blocks require many
pairs with **small modular difference**. An
average over \(b\) controls these differences
even though the dilation uses the same slope
as the labels. To avoid dependence of the
unary clip on \(b\), first enlarge both lists
to degrees below \(2g\). The same difference
bound holds. Use the full enlarged pair count
for every clip and every choice of sparse mask.

For a nonzero raw difference \(t\) the test is
\(t=f(2b+1)r\bmod g,\ |r|<D\).
The residue \(r\) is unique when it exists.
If \(r=0\), only \(t=\pm g\) occurs, contributing
at most \(8\tau(g)\) pairs per slope. Otherwise
put \(m=(2b+1)r,\ M=2JD\). Each nonzero
\(|m|<M\) has at most \(\tau(|m|)\) such
decompositions, including the correct sign.
Retain all pairs of signed integers
\[
 0<|t|<2g,\quad 0<|m|<M,\qquad t=fm\bmod g .
\]
For each \(m\) there are at most four \(t\), and
for each \(t\) at most \(3M/g\) choices of \(m\)
because \(f\) is odd and \(M>g\).
On this relation the sum of \(\tau(|m|)^2\)
is at most \(8M2^{84}\), and that of
\(\tau(|t|)^2\) is at most \(12M2^{84}\).
Indeed \(\tau(n)^2\le d_4(n)\) and
\(1+\log M<2^{28}\). Consequently the
total over all slopes at nonzero \(r\) is at
most
\[
      4\sum_{t,m}\tau(|t|)\tau(|m|)
        \le 4\sqrt{8\cdot12}\,M2^{84}<2^{90}M .
\]
Divide by \(J\) and include \(r=0\) and the
diagonal. The expected pair count per unary
is below \(2^{92}D\). The total exceptional
probability for either count exceeding
\(2^{160}D\) is below \(2^{-67}\).
This event bounds all choices of translations
and masks on both factors at once. The same
rank argument now gives more than
\[
       2^{2(k-31)}/(2^{160}D\,2^{23})
           =2^{k-629}=2^{166095791}
\]
occupied high blocks per side outside that event.
The exception pertains only to the stronger
cost bound. The word identity holds on every draw.

Even one bit of traffic per entry at 320 decimal
GB/s costs over \(2^{155999933}\) years under
the weaker, uniform bound. The estimates charge
explicit expansions in the Hasse basis. A single
coefficient of the product can depend on just
part of each expansion, and the argument does
not bound the number of **complementary** nonzero
index pairs.

## Reproduction

Use the [single-thread command](prime_norm_half_mix.md)
with [this replay](prime_norm_half_lottery_hasse.py).
All 203 transformed answers agreed with the
2,432 independent core checks after accounting
for the 105 extra terms. Unprotected wraps
changed 85 words, including eight with only the
first start protected. All 36 guard tests on
the grids with a second factor of eleven were
empty. Omitting the inverse changed 202 words
and losing the upper bit changed 180. On the
degree-69 forward decoder the five prescribed
supports were among the shortest in every panel.
The 65-bit test used 80 lifts and gave 22
valid answers in total. At full width all
five were unique. The duplicate endpoint
agreed with address zero.

Direct submask expansion verified 768 transforms
and 1,276 forced high blocks. A repeated low
key in \(1+y^{16}\) cancels the constant term
after translation. Among 65,260 cyclic-mask
checks, 5,031 sets of rotations were dependent.
The signed product count gave 6,730 ordered
pairs in 24 panels, enclosing 3,668 actual
same-block pairs. Omitting the wheel factor
altered 12 totals. The clipped grids had no
nonzero raw difference congruent to zero. The
separate synthetic difference \(g\) gave the
expected 96 slope incidences. Four timed runs
including the counter stop used **3.44 M4 CPU
seconds**, 7.83 summed wall and 56,770,560
bytes peak RSS. No GPU, cloud or production
prime work. The [direct projection](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one
M4 thread and one T4 under its pilot assumptions.
