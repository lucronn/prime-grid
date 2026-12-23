# Rank of the exact masked address across an input cut

## Protocol · December 20, 2026

Use the [packed panels](prime_norm_window_wheel_repack.md), and
the [shared-slope extension](prime_norm_window_wheel_shared.md)
at the level of a single physical panel. Test whether an exact
20-bit norm reply, including the real early sieve, can be represented
by a small linear recurrence in the intercept, or a small sum
of products separating its low bits from the high bits and slope.
Use the 35-panel, 34-bit schedule and also 32 panels with 262,144
raw ranks, 36-bit strikes, a 116,072 cap and 182,495 padded slots.
Require a rank above the number of bits transferable in a full
Julian year at 320 decimal GB/s. Count only representations
whose explicit states or summands must actually be visited.

* Try opposite CRT digits to make the cross entries vanish and
  use the existing Dirichlet GRH endpoint error to supply a
  prime at every diagonal. Verify the number of necessary
  auxiliary primes and the bit length left for the diagonal.
  Keep the slope fixed for the additive cut. Include every
  rotation on zero or one survivors, and fix valid coins
  retaining the sole real item when padding can omit it.
* For a supplied fixed list including rank zero, try square
  row shifts and one inert prime per other rank. Test this
  on arbitrary gapped lists, including unsieved inputs. For
  the stronger promise of an actual common singleton survivor
  list, try distinguishing each pair of low inputs separately,
  using only mismatch primes above the early sieve and a union
  bound on the second label. Distinguish counting deterministic
  states from linear rank. Check whether the strike history
  itself can separate the first construction.
* Check a miniature by ordinary primality tests, CRT and actual
  sieve lists, using independent direct norm counts at small
  labels. Include the opposite bit direction, a dropped square,
  a split prime and a non-square shift as negative controls.
  Require exact identities on each block. Use one low-priority
  thread, symbolic target sizes and no production draws or
  predictive labels. Report worst-case scope, costs and the
  remaining test for a typical-input producer.

## Result

Under Dirichlet GRH an exact linear expansion across the
specified cut requires at least \(2^{384}\) terms on the
262,144-rank panel, including its actual 36-bit screen. The
fixed-slope translation rank is at least \(2^{2048}\). A reader
required to evaluate the unscreened norm sum on **any** fixed
gapped list of 116,072 ranks containing zero has binary-cut
rank at least \(2^{12000}\). If the input list must be the true
survivors, the same-list construction below proves only a
deterministic state bound. All these are worst-case results.

### Physical labels and prime supply

Use the [long-panel labels](prime_norm_window_wheel_buchstab.md)
\[
 N_i=A+H(v+iw),\quad A=X+1+D(3+18c_0),\quad H=18DP,
\]
where \(X=2^{332192808}\), \(T=\sqrt X=2^{166096404}\),
\(D=2^{110730965}\), \(P\) contains each prime from five to
\(Y=2^{25}\) exactly once, and \(A=1\bmod P\). All labels
are 17 modulo 72. The intercept is below \(V=2^{173058884}\),
and \(w\) is odd in \([1,2R)\), \(R=V/2^{80}\).
All constructions stay below \(3V/4\) in the intercept.
They fit also when its modulus is shortened by the small
remainder in the shared-slope sampler. A single panel can
receive any such intercept by fixing the constant polynomial.
The claim concerns one reply and makes no independence
assumption across the other panels.

On an ordered index list read
\[
 \sum_j(2j+1)F(C_{i_j})\bmod 2^{20},\qquad
 F(x)=948819\prod_{r\in\{0,2,4,8,16,32\}}(x-r),\qquad
 C_i=(1*\chi_{-8})(N_i)/2 .
\]
The [normalization](prime_norm_window_wheel_annihilator.md)
gives one at a prime and zero when an inert prime divides
the label exactly once. In the latter case the local sum
is \(1-1\). These two cases suffice here, including inputs
with other repeated factors. Use zero for an empty reply.
The early mask keeps labels free of primes in \((Y,2^b]\).
The packed rule always retains a sole survivor even with
an adaptive cyclic start. For a list padded with dummies,
fix any valid selection retaining the first real slot on
a singleton. Such choices exist for every positive cap.
Dropping the singleton instead can erase the whole example.

For auxiliary primes use the existing
[explicit cyclotomic bound](quadratic_line_radius_strip_grh.md)
at modulus 8 in the class 7. For \(j=25,36\), put \(L=19,26\)
respectively. On both ends of \((2^j,2^{j+1}]\) the logarithm
is between 17 and \(L\). The count exceeds
\[
 \frac{2^j}{4L}-
 2\cdot2^{\lceil(j+1)/2\rceil}
 \left(\frac L{24}+\frac1{12}+\frac6{17}
              +3\left(\frac16+\frac3{17}\right)\right).
\]
This gives over 404,520 and 658,091,358 primes respectively.
Each is inert and has \(-1\) a nonsquare. Fewer than
300,000 are needed in any construction.

Every large-prime choice below runs over an interval of
intercepts of length \(V/2\) in a specified class modulo
\(B\). Write \(m\) for the number of lifts, at least
\(V/(4B)\). Each class is reduced for the label modulus
\(HB\), as verified below. The smallest margin in the
table gives \(m/T\ge2^{13524}\), even including one
optional extra early prime. Apply the same endpoint error
to the half-open progression interval of length \(mHB\).
Its ends lie between \(X/2\) and \(2X\), with \(HB<X\).
Each endpoint error is below \(2T\log(2X)\) by the displayed
cyclotomic formula. The main term is at least
\(m/\log(2X)\), hence the combined relative error is below
\(4T\log^2(2X)/m<2^{-120}\). This proves existence in
each required progression. It does not locate those primes.

### Fixed slope and additive displacements

Set \(w=1\). For every \(1\le i<l\) assign a different
prime \(q_i\) from the lower auxiliary band. Pick another
\(2d\) such primes \(p_j\). Denote their joint product
including the \(q_i\) by \(B\). Use the \(2^d\) binary
strings \(a\) and let \(e_j(a)\) list each bit followed
by its complement. For each row choose \(0\le u_a<B\)
with
\[
 u_a=0\bmod q_i,\qquad u_a=e_j(a)\bmod p_j .
\]
Choose column \(z_b\) in \([0,V/2)\) by
\[
 A+Hz_b=-Hi\bmod q_i,\qquad
 A+Hz_b=H(1-e_j(b))\bmod p_j .
\]
At \(v=u_b+z_b\), the rank-zero label is a unit at each
auxiliary prime since \(i<Y\), and the physical wheel
already gives a unit at every prime of \(H\). Choose \(z_b\)
in this class making that label prime by the interval bound.

At \(v=u_a+z_b\) every nonzero rank is struck by its \(q_i\).
If \(a\ne b\), some digit has \(e_j(a)=0,e_j(b)=1\), so
rank zero is also struck. On the diagonal only rank zero
survives. Thus the actual masked word on these displacements
is the identity matrix, already modulo two. The same is
true of the mere flag that the early mask is nonempty.
This last fact limits what the example proves about a
reader which receives that mask for free.

Any fixed linear representation of the response as
\(\sum_{\nu=1}^r f_\nu(u)g_\nu(z)\) on all valid sums
must have \(r\ge2^d\). In particular a constant-coefficient
forward linear recurrence of order \(r\) from the start
has such a representation by powering its companion
matrix separately at the two displacements. This argument
also applies to explicit sums of geometric sequences and
to representations over the 20-bit ring by reduction modulo
two. It uses a linear output, with no nonlinear decoder
following the sum.

### A genuine binary split and a bare indexed sum

Let \(I\) be any fixed list of distinct raw ranks containing
zero, with size \(s\). For a masked reply first take **all**
raw ranks. Assign a different lower-band \(q_i\) to every
nonzero member of \(I\), and let \(M=\prod q_i\).
Use another \(2d\) lower-band primes \(p_j\) and let
\(B_0=\prod p_j^2\). Choose \(0\le h_a<B_0\) with
\(h_a=e_j(a)\bmod p_j^2\). Set
\[
 u_a=M h_a^2,\quad
 k=26(s-1)+2E,\qquad E=104d .
\]
Then \(u_a<2^k\), so the row is precisely the low \(k\)
bits of \(v\), with no carry into the column. Select
\(0\le2^k z_b<V/2\) satisfying
\[
 A+H2^k z_b=HM(p_j+1-e_j(b))\bmod p_j^2 .
\]
On the diagonal the rank-zero label equals \(HM(p_j+1)\)
modulo each \(p_j^2\). It is a unit there and at the
physical wheel, so require a prime in this class with
\(B=2^k B_0\). For a mismatch the corresponding prime
divides rank zero **exactly once**.

Complete the column with an odd slope \(w_b\) satisfying
\[
 A+H2^kz_b+Hiw_b=HM\bmod q_i^2\quad (i\in I,\ i>0).
\]
Every \(Hi\) is a unit there. A positive solution below
\(2M^2<2R\) exists by CRT. At \(v=u_a+2^kz_b\) the
nonzero label at rank \(i\) is
\(HM(1+h_a^2)\bmod q_i^2\), of valuation exactly one
because \(-1\) is a nonsquare modulo \(q_i\). The square
lets the low part pay for only one copy of each \(q_i\).

For the complete raw list this proves the same identity
with the actual early mask. Separately, **without applying
any early mask**, the sum over \(I\) has just the odd
address of zero on the diagonal and vanishes elsewhere.
This applies to an implementation offering arbitrary indexed
evaluation even when some inputs are struck, as well as
to fixed unsieved prefixes. For the latter claim one may use
only the primes assigned to the specified indices.
The binary rank bound separates the low intercept bits
from the remaining bits **and the slope**. A fixed-slope
binary split would ask a different question.

### An identical valid singleton list

Suppose the reader receives the true survivor bitmap and
only needs to be correct for that promised input. Use the
full binary construction but now choose \(p_j\) above
\(2^{36}\) in the upper band, and put \(E=148d\).
The nonzero ranks are still struck by the lower primes.
Fix a pair of distinct rows \(a,b\), and choose the
column to give a prime at rank zero in row \(b\). Also
require rank zero in row \(a\) to pass the early screen.
Its norm count is zero by the upper mismatch prime.

For an early prime \(q\), either the two rank-zero labels
agree modulo \(q\), ruling out a hit, or striking row \(a\)
restricts the prime in row \(b\) to one reduced lift modulo
\(q\). The integrated main terms in the restricted and
unrestricted estimates can be taken on **identical real
endpoints** by using the prime interval for row \(b\) in
both. Thus the fraction of diagonal primes lost is at most
\(1/(q-1)+2^{-118}\), with the extra \(q\) included in the
margin. The [early product](prime_norm_window_wheel_repack.md)
\(S=\prod_{Y<q\le2^{36}}(1-1/q)>.69\) gives
\[
 \sum_q\frac1{q-1}\le(1+1/Y)(-\log S)<.39 .
\]
Including the endpoint errors keeps the total below .39.
One continuation therefore distinguishes the pair with
the same valid bitmap, the same list \([0]\), and the same
selection coins. A deterministic machine reading low bits
before the rest of the input needs \(2^{300}\) different
states at this cut. This costs only **300 bits** of retained
state. The continuation can depend on both rows, so this
argument gives no \(2^{300}\) linear rank for the promised
reader. An extra tape giving the full identities of all
striking primes may differ between rows.

### Bit budgets and cost

The margin is a lower bound for \(\log_2(m/T)\), charging
two endpoint bits and an additional 36 bits on the promised
rows. The extra column excludes the binary cut itself.

| Raw ranks | Query | \(d\) | Low bits \(k\) | Extra modulus bits | Margin |
|---:|---|---:|---:|---:|---:|
| 239,674 | Additive | 10,000 | 0 | 6,751,498 | 210,980 |
| 239,674 | Binary, full | 2,048 | 6,657,482 | 212,992 | 92,004 |
| 239,674 | Bare list of 115,372 | 12,000 | 5,495,646 | 1,248,000 | 218,832 |
| 239,674 | Promised pair | 300 | 6,320,298 | 44,400 | 597,744 |
| 262,144 | Additive | 2,048 | 0 | 6,922,214 | 40,264 |
| 262,144 | Binary, full | 384 | 6,895,590 | 39,936 | 26,952 |
| 262,144 | Bare list of 116,072 | 12,000 | 5,513,846 | 1,248,000 | 200,632 |
| 262,144 | Promised pair | 300 | 6,904,518 | 44,400 | 13,524 |

The [shared-slope projection](prime_norm_window_wheel_shared.md)
at 32 panels allows 5.125218 seconds per retained input
after the mask, setup, proof attempts, independent replay
and calendar reserve, conditional on timely acquisition.
At 320 decimal GB/s a whole Julian year transfers fewer
than \(2^{67}\) bits. Materializing a dense rank vector
at one bit per term even once already exceeds that allowance.
Large algebraic rank alone puts no such price on an implicit
representation, a branching algorithm or a sparse evaluation.
The constructed complete masks are extraordinary inputs.
For example forcing the listed \(q_i\) at fixed slope costs
at least \(25(l-1)\) intercept bits up to one bit of rounding.
The result gives no average-time obstruction at .50, and
no reduction of the [direct estimate](prime_norm_window_reciprocal.md).
The next test is a rank or acquisition bound under the
actual mask promise on a set of appreciable draw probability.

### Finite controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_maskrank.py
~~~

The [replay](prime_norm_window_wheel_maskrank.py) used
\(17+72v\) and the existing deterministic small-prime routine.
It checked four prime diagonals and twelve empty crosses,
including all six choices of two padded slots. Omitting
complement digits missed five ordered mismatches. Two
binary examples gave the identity on a gapped unsieved
list and on a genuine common singleton bitmap. A linear
row digit in place of a square permits valuation two,
as does using 5 in place of 7 for the square offset.
Independent direct norm counts on two disjoint intervals
of 256 inputs gave 160 primes and 223 inert witnesses.
There were 23 positive counts with a repeated auxiliary prime
and 17 with a split prime to valuation one. Three local M4
runs used .12 CPU and .22 wall seconds in total, peak RSS
19,267,584 bytes. No fitting, GPU, cloud or physical draws.
