# Pairing the two roots before counting signs

## Protocol · 2026-12-20

Keep the aligned ternary law and no-alias
rectangle of the [direction test](prime_norm_window_directions.md).
Use its TF25 sieve, zero prior exclusions, ordinary
T4 calendar and independent replay. The objective is the
actual norm parity at each requested address. No new
prime labels, tuning, GPU or cloud work. Use one
low-priority local thread.

* Compare direct integer energies, both modular roots,
  four real cosine factors and a proposed pair of real
  factors using just one normalized root. Test every
  residue around both boundaries, including the switch
  between the two root signs. Use exact integer
  comparisons throughout. Check the orientation and
  the dropped nonunit factor as failure controls.
* Compare multiplication over the three possible
  high digits of a root and over the three real
  embeddings that fix the lower field. Check for
  missing signs at lower conductors, including a
  zero exponent. Test direct signed products against
  the parity of the whole rectangle. Compare the
  [dyadic signature argument](prime_norm_half_lottery_sines.md).
  Require an exact criterion for dropping a full
  ternary level when only squares and factors from
  that level may be removed. Check linear ranks,
  collisions between targets and complete triples.
* Try replacing many primitive factors by one
  contiguous segment of a doubling orbit. Also
  test any single geometric ratio or additive
  step chosen after seeing the target. Bound the
  longest run after projection and the minimum
  number of segments with cancellation. Include
  the exceptional steps that fix the projected
  index. Price the result even at one bit per
  segment and one shared schedule. Keep the
  identity-embedding question distinct.
* Try to compute lower-precision products by
  pairing free coordinates with equal squares.
  Count complete periods, leftover intervals and
  the zero-square branch at every valuation, then
  check their parity supports against enumeration.
  Test whether a low product suffices for the
  exact bit. Require an explicit counterexample
  on failure. Compare the cost of reading all
  surviving sites with the cost of counting them.
* Use exhaustive small powers of three, signed
  axes of dyadic lengths, and a larger translated
  and singular panel. Check the merged identity
  on the full cyclic domain, the rank on every
  label congruent to one modulo three through
  modulus 729, and exact rectangle counts on
  physical-style boxes. Check growth symbolically
  at physical sizes. Reject any identity on a
  single discrepancy. Treat researcher checks
  using different factorizations as independent
  controls on arithmetic only.

### Refinement before the progression tests

The first paired-sign replay found five wrong
lower bits on the original rectangle. Clipping
each energy at the target restored all answers.
Test the limits of this repair at the next
lower modulus and with the parity of the sum
as an extra constraint.

The second-difference test suggested by the
researchers gives a square-root length bound.
Try high integer differences of the oriented
free variable on the unit stratum instead.
For \(n=104795162,\ K=2n\), write
\(e+1\) for the ternary valuation of the
normalized additive step or ratio minus one.
For \(1\le e\le n-2\) try the largest
\(r\) among \(3^a,(3^a+1)/2\) up to
\(3^{16}\) with \(r(e+1/2)\le2n-3\).
Increase \(e\) to the first \(E\ge e\)
with \(rE>n+.631(r+1)\). Require
\(E-e\le3\) and
\(rE+v_3(r!)<2n-2\) over every range.
Test additive and geometric schedules
with both step signs, multiple depths,
ordinary and large differences, truncation
at the modulus, and an order outside
the proposed Lucas set. Reject a bound
that overlooks wrapped or fixed orbits.

For mixed steps try the researcher's
three-point bound on **expanded length**.
Test unequal distances, common divisors,
geometric and additive walks, and an
omitted normalization. Check all claimed
physical exponents by small integer or
rational inequalities. Also count pairwise
overlaps between distinct target triples,
test the divisor bound, and calculate the
effect of arbitrary reuse of individual
primitive factors across all slots.

Also repeat the range calculation with
the factorial contribution in the *lower*
valuation test and maximum order \(3^{17}\).
Try to cut the longest permitted run to
\(3^{17}\). Keep the strict upper limit on
the valuation even with that larger order.

## Result

One interval on a single modular root gives
the **exact number** of accepted roots for each
free coordinate. Reducing the modulus by three
also works after a change of the two intervals.
Multiplying all the conjugates above the smaller
modulus can change the sign. On the original
rectangle the product's signs across embeddings
require at least \(M/4\) primitive factors up
to squares and arbitrary lower-field factors.

There is a much shorter bound on how long
consecutive groups of those factors can run.
Even after an adaptive choice of one common
ratio or one common additive step, a run on
the nonsingular stratum has length at most
**129,140,163**. At the physical size this
forces over \(2^{166096370}\) segments for
one answer in that representation. A direct
formula for just the desired real sign is a
different possibility.

### One interval instead of two

Take the [aligned law](prime_norm_window_directions.md)
with \(m=166096402,\ M=2^m,\ n=104795162\),
\(U=3^n,\ Q=U^2=3^K,\ K=2n\). Thus
\(1.0188<U/M<1.0191\). Write
\[
 G=2r^2+r,\quad F=24t^2+9t,\quad Y=16t+3,\quad
 N=32T+31\equiv1\pmod3 .
\]
The physical box is \(-M/2\le r<M/2\),
\(-M/8\le t<M/8\), with
\(M^2/4\le T<.250001M^2\).
The [no-alias bound](prime_norm_window_directions.md)
makes the congruence \(G+F=T\bmod Q\)
equivalent to integer equality. Choose \(Z\)
with \(Z^2=N-3Y^2,\ Z=1\bmod3\), and put
\(W=Z/4\bmod Q\) in \([0,Q)\).
All divisions inside residue classes are modular.

For the two normal roots \(R_\pm=(\pm Z-2)/8\)
we have \(2R_-=-1-2R_+\). Doubling the signed
interval gives the even residues of \([-M,M)\).
The other branch gives the odd ones. Hence at
most one sign is accepted, and
\[
 \#\{\text{accepted roots}\}
 = [\,2R_+\in[-M,M)\bmod Q\,]
 = [\,|2W-Q|<2M\,].                                      \tag{1}
\]
The last comparison uses ordinary integers.
It is invariant under \(W\mapsto-W\bmod Q\).

For \(q=3^k,\ \zeta_q=\exp(2\pi i/q)\) use
\[
 u_q(j)=\zeta_q^{-j/2}(1+\zeta_q^j)
       =2\cos(2\pi[j/2]_q/q).
\]
Here brackets with a subscript give least
nonnegative residues. The sign is negative
precisely at \(q<4[j/2]_q<3q\).
The pair
\[
             P_q(M,W)=u_q(M+W)u_q(M-W)
        =2\cos(2\pi M/q)+2\cos(2\pi W/q)
\]
has negative sign at exactly the central
\(2M\) residues when \(2M<q\). For comparison
the original expression for a single \(R\)
is twice the difference of the two cosines in
the protocol above, with arguments \(\pi M/q\)
and \(2\pi(R+1/2)/q\). It equals
\(u_q(M/2+R+2^{-1})u_q(M/2-R-2^{-1})\)
because modular halving of one adds half a turn.

### What an actual descent can save

Write \(j=2r\) at \(r\ge0\) and \(j=-2r-1\)
otherwise. Then \(G=j(j+1)/2\) for
\(0\le j<M\). Restrict \(G,F\) separately
to \([0,T]\). In (1) replace \(M\) by
\[
             D=1+\lfloor(\sqrt{1+8T}-1)/2\rfloor
\]
and take only the \(t\)'s with \(F\le T\).
Each allowed \(j\) corresponds to the two
possible residues \(2W=\pm(2j+1)\). Exactly
one orientation is tested by (1). Since
\(|G+F-T|\le T<Q/3\), using \(q=Q/3\)
is exact. Alternatively retain the original
rectangle and force \(G+F=T\bmod2\) along
with the lower congruence, since
\(2Q/3>.625M^2\). At \(Q/9\) even the
extra parity constraint can fail on clipped
boxes. Modulo four cures that failure by
\(4Q/9>T\), with the cost of enforcing it.

On the natural clip \(j=1\bmod3\) is impossible.
Set \(j=3v\) or \(j=-3v-1\), as appropriate.
Then \(G/3=v(3v+1)/2,\ F/3=8t^2+3t\).
This recovers the [earlier Euler
convolution](prime_norm_half_lottery_euler.md).

### Two different products of three

Set \(b=Q/3\). Odd complete lifts give
\[
 \prod_{i=0}^2 u_Q(j+ib)=u_b(j),\qquad
 \prod_{i=0}^2 P_Q(M,W+ib)=P_b(M,W).
\]
These identities follow by multiplying
\(1+\zeta_Q^j\) over the three lifts and
collecting phases. For the field norm the
three automorphisms multiply **both** indices
by \(1+ib\). As \(M,W=1\bmod3\), only
\(x=M+W\) is a unit and \(z=M-W\) is
divisible by three. Therefore
\[
             \mathcal N(P_Q)=u_b(x) u_Q(z)^3 .
\]
The correction to the fixed-endpoint product
is \(u_Q(z)^3/u_b(z)\). It can be negative.
At \(z=0\) this ratio is four. In particular
a successful interval reduction gives no
license to take the field norm as the answer.

### Counting projected roots exactly

For \(q=3^k\), equal \(W\bmod q\) means
equal \(Y^2\bmod q/3\). Let the free interval
be any integer interval. For \(2h<k-1\)
put \(t=c+3^h u,\ 16c+3=3^h d\), inducing
\(a\le u<a+l\). Keep only units \(16u+d\)
modulo three. Set
\[
 p=3^{k-1-2h},\quad r_0=l\bmod p,\qquad
 \delta=(-d/8-2a-r_0+1)\bmod p .
\]
A matching \(u'\) is \(u\) or
\(-d/8-u\bmod p\). Complete periods cancel
in pairs. For the remaining length \(r_0\)
take its difference with its reflection.
One representative of each odd class lies in
\[
 [a+\max(0,\delta+r_0-p),\,
                      a+\min(r_0,\delta)).
\]
Delete the same nonunits. The remaining
zero-square class contributes once precisely
when the number of sites with
\(3^{\lfloor k/2\rfloor}\mid Y\) is odd.
This gives a count with \(O(k)\) arithmetic
steps of varying precision, including singular
sites. It does not give the product of the
signs in the resulting intervals.

On a **full** stratum the roots run over
all lifts of one residue modulo \(3^{2h+2}\).
Indeed after division by \(3^{2h}\) the
squares run over every unit one modulo three.
The product over that set is one pair at
the smaller modulus. At \(q=U,\ C=U/3\),
the unit stratum of the actual free interval
has \(p=C,\ r_0=M/4,\ \delta=(C+5)/8\),
so only about \(C/12\) distinct odd roots
remain there. That is already too many for
direct access. At the original precision
there is no such cancellation.

### A basis for the signs

Index real embeddings by
\((\mathbb Z/Q)^\times/\{\pm1\}\), cyclic
of order \(b\). The \(b\) sign vectors of
the primitive \(u_Q(j)\), one per class,
are a binary basis. To see this, 2 generates
modulo \(3^k\) since \(v_3(4^{3^a}-1)=a+1\).
The columns are cyclic translates of one word.
A circulant is invertible exactly when that
word is coprime to \(X^b-1\) over the binary
field. Projecting its coefficients by summing
each triple gives the analogous lower word by
the norm. At modulus three the single sign
is negative. At each subsequent stage the
three lifted half angles differ by thirds of
a turn, so the signs are mixed. Thus the word
does not consist of three identical thirds.
It cannot be divisible by
\(1+X^{b/3}+X^{2b/3}=\Phi_b(X)\), which
is irreducible because 2 is primitive modulo
\(b\). Induction deals with all smaller factors.

All elements of the lower field have constant
sign across each triple. The primitive products
on complete triples span this entire sign
subspace, by the basis result one level down.
Thus, up to lower-field factors and squares,
the tested product is represented by its binary
primitive multiplicities modulo constant
triples. Vanishing is also sufficient for
descent in this multiplicative family. Complete
triples multiply into the lower field, and
even multiplicities are squares. Nonunits
already lie in that field.

Orient primitive indices by \(x=2\bmod3\).
The \(M/4\) indices \(x=M+W_t\) are all
distinct even modulo \(b\). A collision
would force \(F(t)-F(t')=0\bmod b\).
The \(F\)'s are distinct integers and
\(0\le F<.375M^2<2b\). Otherwise
\[
           |t-t'|\,|8(t+t')+3|=U^2/9 .
\]
The first factor is a power of three below
\(U/3\), hence at most \(U/9\). The second
must then be \(U\), since it is less than
\(2M\). Neither sign of \(U\equiv1\bmod8\)
is three modulo eight. Every occupied triple
therefore has a single entry. Each requires
at least one primitive factor even with free
lower-field data.

### Reuse between targets

For any subset of \(T\equiv0\bmod3\) on
the full cycle, top signs cancel exactly for
unions of complete target triples modulo \(b\).
The map \(W\mapsto(16W^2-4)/32=T-F(t)\)
is bijective from roots one modulo three to
multiples of three modulo \(Q\), preserving
triples by the unit difference quotient.
Divide the energies by three. In the binary
ring of period \(b\) the histogram becomes
\[
        \left(\sum_T X^{T/3}\right)
        \left(\sum_t X^{-F(t)/3}\right).
\]
Constant triples mean vanishing at a primitive
\(b\)-th root. The second factor cannot vanish
by distinctness and its power-of-two weight.
Irreducibility again gives the criterion.
The rank over all targets is exactly \(2b/3\).
All distinct targets in the physical band are
independent in this quotient.

More quantitatively, for different targets
in the band an overlap requires
\[
 (t-t')(8(t+t')+3)=(T-T'+ib)/3
\]
with at most three nonzero right sides of
magnitude below \(M^2\). Each gives at most
twice its divisor count by choosing a signed
divisor and then solving both linear equations.
For every integer \(a>0\),
\(\tau(a)\le4^6a^{1/4}\), by
\(l+1\le p^{l/4}\) for primes at least 16
and \(l+1\le4\cdot2^{l/4}\) for the other
six. Thus a pair shares fewer than
\(2^{15}\sqrt M\) triples. Even among all
\(15\cdot2^{22}\) addresses, each **distinct**
target has over \(M/4-2^{41}\sqrt M\) unique
primitive triples. Repeated draws may be
deduplicated. These bounds concern individual
primitive coordinates and products that match
all the signs across embeddings.

### Allowing whole progressions as single terms

Allow a segment of successive \(u_Q(x)\)
under a fixed multiplier or additive step,
and arbitrary starts, ends, overlaps, inverses
and cancellations. Charge just one operation
per segment. A multiplier is a unit and can
be oriented to be one modulo three. Normalize
\(x=2\bmod3\). An additive progression of
step coprime to three splits into at most two
primitive segments of step three times the
original one, after reflection and reversal.
Other additive steps can also be reversed.
In the quotient each entire segment creates
at most two changes along the chosen permutation,
counting a change after transporting the three
lift labels. This follows by adding the segment
to its one-step translate in characteristic
two. It holds with arbitrary cancellations.

Let \(W_0\) be the root for \(Y=0\).
From \(W-W_0=-3Y^2/(16(W+W_0))\),
the only classes of \(x\bmod9\) are
\(M+W_0\) and \(M+W_0+3\). The latter
contains \(S\ge M/6-1\) distinct triples
coming from \(3\nmid Y\). A step changing
the class can be oriented to increase it
by three. Each of the \(S\) sites is then
followed at once by a missing class and
preceded two steps earlier by a missing
class. The intervening edge sets are disjoint
for different sites. At least \(2S\) changes
are required, including for doubling oriented
as multiplication by \(-2\).

Otherwise put \(e+1\) equal to the valuation
of the step or of the multiplier minus one.
For \(e\ge n-1\), including a fixed projected
index, the oriented \(y=\pm Y\equiv1\bmod3\)
on this stratum lies in a single class modulo
\(3^{n-1}\) on each orbit, since
\[
            3y^2=N-16(x-M)^2\bmod b.
\]
There are fewer than 13 possible integers
in \((-2M,2M)\) on each such orbit.
This counts even constant or wrapped runs.

#### Higher differences shorten every other run

Suppose \(1\le e\le n-2\). On \(r+1\)
occupied sites spaced \(3^{E-e}\) steps
apart let \(z=3^E i\) for \(0\le i\le r\),
\(u=(x_i-x_0)/3\), and \(w=x_0-M\).
Here \(x_0\) is an actual starting site.
For an additive walk \(u\) is a unit times
\(z\). For a geometric walk the new ratio
is \(1+3^{E+1}c\) with \(c\) a unit by
ternary lifting. In the 3-adic integers,
\[
 u(z)=x_0\sum_{\ell\ge1}
     \frac{3^{\ell-1}c^\ell}{\ell!}
        \prod_{j=0}^{\ell-1}(z-j3^E).
\]
The coefficients converge and the series
reduces to a unit times \(z\) modulo three
since \(\ell-1-v_3(\ell!)\ge1\) for
\(\ell\ge2\). The oriented \(y_i\) equals,
modulo \(3^{K-2}\), the value at \(z\) of
\[
       f(z)=(y_0^2-32w u(z)-48u(z)^2)^{1/2}
\]
on the branch through \(y_0\). Its integral
formal series reduces modulo three to
\((1+c'z)^{1/2}\) with \(c'\ne0\).
The ternary digits of \(1/2\) are \(2,1,1,\ldots\)
from the units up. Factoring the binomial
series into the corresponding Frobenius
powers shows a unit coefficient at every
\(r=3^a\) and \(r=(3^a+1)/2\).

For such \(r\), if \(V=rE+v_3(r!)<K-2\),
the \(r\)-th integer difference has valuation
**exactly** \(V\). Powers below \(r\) cancel,
the leading one contributes \(r!\) times
a unit times \(3^{rE}\), and each higher
power contributes a multiple of \(r!\)
by the Stirling identity and has at least
one additional factor of three. Yet the
absolute integer difference is below
\(2^{r+1}M\). It cannot be zero or reach
\(3^V\) when \(V>n+.631(r+1)\), since
\(M<U\) and \(2^{1000}<3^{631}\).

The [integer range check](prime_norm_window_signs.py)
uses \(v=v_3(r!)\) and the permissible
interval
\[
 \left\lfloor\frac{1000(n-v)+631(r+1)}{1000r}\right\rfloor+1
       \le E\le \left\lfloor\frac{2n-3-v}r\right\rfloor .
\]
At 34 orders from 2 to \(3^{17}\) these
cover every \(e\) except \(131,394,1183,3549\).
For these take \(E=e+1\) and respectively
\(r=797162,265721,88574,29525\).
Consequently every run has length at most
\(r3^{E-e}\le3^{17}\). A whole nonzero
cycle is impossible here since it could be
traversed repeatedly. Every run forces at
least two changes, so the original segments
number at least \(S/(2\cdot3^{17})\) even
allowing the additive split. This estimate
also covers arbitrary steps if each segment
uses only genuine projected support on the
unit stratum. It gives no such bound on
mixed steps with extraneous cancelling terms.

#### A price for mixing the steps

The independent researcher supplied a bound
on expanded length \(L_0\) for \(k_0\)
arbitrary segments. Let
\[
 n=6d+2,\quad E=4d+2=69863442,\quad
 H=3^{2d-2}=3^{34931718}.
\]
If \(e>E\), there are at most \(1+4M/3^E\)
distinct unit sites on the orbit. Otherwise
split the normalized indices modulo \(3^{E-e}\)
and each resulting sequence into blocks of
\(H\). Three genuine hits in one block at
relative indices \(0<i<j<H\) would give
the integer
\[
 A=\frac{j(y_i-y_0)-i(y_j-y_0)}{\gcd(i,j)},
 \qquad |A|<4MH<3^{2E}.
\]
The same power series argument now needs
only its quadratic coefficient, a unit.
The linear term cancels and every higher
monomial in the numerator contains
\(ij(j-i)\). Thus
\[
 v_3(A)=2E+v_3(ij(j-i)/\gcd(i,j))
            \le 2E+2\log_3 H=K-4.
\]
The bound follows by removing the common
valuation of \(i,j\) and bounding the other
two orders separately. The congruence has
precision \(K-2\) even after division, since
both coefficients were divisible by the gcd.
This contradicts the real bound. Empty
intermediate sites need no integer lifts.

Counting partial blocks and allowing the
two-way split gives
\(S\le2L_0/H+4\cdot3^E k_0\).
For \(k_0\le2^{67}\) this forces
\(L_0>HM/13>2^{221461861}\).
Longer mixed segments evaluated implicitly
are still an open case.

## Reproduction and cost

Run the [integer replay](prime_norm_window_signs.py)
from the project directory on one low-priority
Apple M4 thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_signs.py
~~~

* 77,670 root tests gave 2,264 hits. The
  orientation control lost 1,132. Of 4,315
  triples, 1,887 changed sign between the two
  norm rules. All 121 complete target triples
  vanished in the top projection and all 121
  retained some sign before projection. The
  unit ranks summed to 364 over six depths.
* The rectangle replay counted 300 hits at
  382 addresses and 26,940 sites. Omitting
  the nonunit factor changed 13,449 bits.
  At \(M=64,\ K=8,\ T=1047\) the full
  count is zero and the untrimmed lower
  count is one. All 59 further natural clips
  agreed one level down. Two levels down
  gave 19 parity errors, five after adding
  the parity constraint. At \(128,9,4542\)
  the true count is zero and the three counts
  at multipliers 1, 2 and 4 are 3, 1 and 0.
* 528 translated intervals, 107,655 sites,
  1,440 valuation arcs and 268 odd singular
  cases gave 42,853 distinct odd roots.
  All 20 complete-stratum identities held.
  The divisor calculation reproduced 355
  overlaps across 1,380 pairs. The progression
  checks included 17,280 missing-class cases,
  77,760 nonconstant starts and 448 wraps.
* All 1,620 high differences matched including
  558 truncated at the modulus. Order six
  increased the predicted valuation in 144
  controls. All 7,290 divided differences
  matched. Omitting the gcd changed 2,430
  valuations. The initial 32-order bound was
  \(3^{19}\) and the refined 34-order bound
  is \(3^{17}\).
* Independent prime-researchers reported
  27,960 four-factor checks, 6,543 norm
  triples, 560 translated intervals, 4,244
  direct signed sites, 28,350 unequal-step
  checks, and 288 high differences including
  affine iteration with 180 off-order controls.
  Their arithmetic checks do not estimate
  enrichment. Four parent runs used 3.94 CPU
  seconds, 4.41 summed wall seconds and
  69,320,704 bytes peak RSS. No new target
  labels, holdout access, GPU or cloud cost.

The [conditional calendar](prime_norm_window_directions.md)
still requires acquisition for all 15 aligned
words. At one bit per common-step segment,
even a year at 320 GB/s is insufficient for
one position. No change to the direct calendar
or to the probability of an affordable discovery
has been established.
