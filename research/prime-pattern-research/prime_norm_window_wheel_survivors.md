# Counting surviving wheel classes before the last equation

## Protocol · 2026-12-20

Continue the [50-coefficient schedule](prime_norm_window_alias_projection.md)
and [single-level wheel](prime_norm_window_free_period.md).
Use the enlarged wheel \(W\) through 105,250,000, all
accepted independent starts, no extra historical exclusions,
and the same proof and replay charges. Test whether a
reader that reaches only the **occupied** conic classes
after a second wheel congruence could fit the one-year
budget. Use \(F=f(x)+c(z)=2x^2+x+9z^2-2z\),
\(T=2^{166096404},\ X=T^2,\ A=2^{110730963}\)
and \(t_i=t_0+AWi\). Clip both unaries below \(X/32\).

For fixed rank zero first impose \(F=t_0\bmod W^2\).
Then allow any fixed positive integer \(M\) and an
upper bit count \(b\ge0\) with
\(\log_2 M+b\le28500460\). Require the congruence
modulo \(MW^2\) and the same leading bin of width
\(X/2^b\) on the norm \(72F+17\) as on \(N_0\).
The split and the extra modulus may differ across
independent starts, specified before seeing a start.
Test both dyadic and odd extra factors, common prime
factors, genuinely composite shifts, and signs.

* A wrong level \(F=t_0+hMW^2\) with a prime
  label \(N_0+72hMW^2\) gives a genuine signed
  conic site. Test \(1\le h\le2^{104}\). Use the
  [first-prime estimate](prime_norm_window_translates.md)
  before conditioning on the wheel, paying the
  rough prime divisors of the extra multiplier and
  of every shift difference. Debit the complete
  leading-bin boundary and endpoint rounding.
  Seek more than \(2^{70}\) false sites with
  probability over .075 on a single start, under
  Dirichlet GRH. Compare a test using all ranks
  with this one-rank estimate.
* Test that these sites give distinct **base**
  conic classes modulo \(W\). Compare the
  [per-class solver](prime_norm_window_wheel_class.md)
  with a direct sum over displacement lines. Count
  all collisions across all ranks, including false
  lifts, using the injectivity of the progression
  of allowed starts modulo \(W^2\). Reject a
  count relying on distinct inputs without this
  check.
* For a reader requiring one stored bit per such
  class, compare the obstruction to a full T4
  year at 320 GB/s. In the sequential tree give
  free success on any cheap start containing a
  prime, and grant the final fallback separately.
  Bound success **before** the first unaffordable
  start. Test both fixed order and strategies with
  extra information. State which strategies the
  argument covers. Reject if the ceiling reaches
  one half or if the resource bound assumes that
  every reader works this way.

Check complete tiny wheel draws and direct signed
lists, prime witnesses by elementary trial division,
the reversible class lift, repeated and singular
coordinates, high-bin cuts, wrong signs and missing
carries. Replay finite stopped laws against dynamic
evaluation. Use exact bounds at physical parameters,
one low-priority local thread and tiny controls,
no production draws, training, GPU or Colab.

### Joint-rank test before numerical checks

For the larger capacity let all \(n\ge2^{16}\) ranks
contribute witnesses. Replace \(2^{104}\) offsets
by \(2^{88}\), and 28,500,460 by 28,500,476.
The rank gaps after dividing by \(72W\) have
magnitude below \(2^{181000000}\). At every prime
above the wheel there is at most one second rank
for each second shift. Split the reciprocal sum
at \(2^{40}\), with a chord bound on the product,
as in the [linear gap proof](prime_norm_window_strips.md).
Use the one leading-bin check for the entire rank
band with its full displacement. Try \(2^{80}\) shifts
and 28,500,484 combined bits at a smaller threshold
of \(2^{68}\) false classes. Then let the shift count
grow again to test how the lower bound scales with
the unused precision. Choose a common starting
design before looking at any production word.

### Final margin tests

Introduce \(w=\operatorname{bits}(W)\) and
\(g=2r-2w\). With matched leading bins, \(M2^b\ge
2^{g-4}\) suffices for exact equality by size.
Compare this with the lower obstruction using the
actual \(w\) symbolically, so rounding the wheel
census does not establish an artificial gap. Test
\(M2^b\le2^{g-L}\) at \(L=132,116,108,100,96\)
for the three populations. At \(L=96\) average the
boundary over the passing classes by completing
whole periods of \(W\) in each interval.

For smaller margins compare the following estimates
for each rank length. Use the exact T4 year in bits,
a convenient threshold \(2^{67}\), and both the
full and one-sided second-moment inequalities.
For positive shifts \(1\le h\le H\) require
\(\delta=72H/2^L<1/2\). First remove all starts
near an upper edge. Alternatively, for **each**
shift count primes only on the portions of the
start interval meeting the leading constraint, with
one GRH error per interval. Leave the second-moment
sieve on the original entire interval. Also try
negative shifts after accounting for the bottom
edge. Test \(H\) dyadic times a sixteenth with
total \(nH\) between \(2^{90}\) and \(2^{96}\).
Seek the smallest sufficient \(L\) in these tests
that forces failure of half odds, using either
uniform or rank-dependent lower bounds. Include
the exact stopped-order calculation if the
shorter starts are less protected than the first
32. Check how many leading and trailing digits
of precision are still left between forced
traffic and guaranteed exactness.

### Weighted wrong levels after the prime controls

The prime-only grid crossed at \(L=81\) with the actual
annual traffic cap and with \(2^{67}\) bits. The first
replay of the signed examples failed when decoding \(u\)
because the test dropped the rank displacement. It now
includes \(-Wi\) and keeps the old expression as a control.

Use the fact that many other wrong labels have several
**different** norm representations. At a shifted label
\(N'=mp\), with \(p\) prime, count all \(w(m)=2^{\omega(m)}\)
sites for squarefree \(m\le2^C\) supported on split
primes above the wheel. This includes \(m=1\). No
such label is to be used to nominate a prime. Seek
a lower bound for \(S=\sum_m w(m)/m\) by stripping
the norm harmonic sum, including a separate debit
for larger repeated primes. Test the weighted diagonal
against \(S^2\). For a pair of labels force both
divisibilities, use the first-prime measure for the
large cofactor and exclude all gap and cofactor primes
from the second sieve. Sum the possible common divisor
loss at each fixed gap and then average over the rank
gap. Test complete small products including nontrivial
gcd, off-wheel common factors, incompatible classes,
repeated large prime obstructions and sign choices.

Initially take \(C\) between one and eleven million
bits in half-million steps. Reduce the sieve exponent
to \(27682000-C\) before summing weighted endpoint
errors. Test the thresholds from \(L=60\) through
81 with \(nH\) in the dyadic grid from \(2^{69}\)
through \(2^{85}\), using the same mantissas, both
signs, the stopped upper estimate and the actual T4
traffic limit. Try the remaining calendar after
reserves and proof as a sensitivity. Compare the two
witness populations on the same draw. Retain a
stronger obstruction only if all endpoint, moment
and disjointness estimates pass independently.

The independent audit suggested a sharper endpoint
allowance. Also test \(z=27682000-3C/4\). At a
fixed pair of labels the endpoint error for the first
large prime has a factor \(m^{-1/2}\). Use
\(\sum w(m)/\sqrt m\le2^{C/2}S\) and
\(\sum w(m)\le2^CS\) against the new \(Z^2\).
The progression modulus for the first prime can
increase by at most \(2^C\). Use exact rational
replay for any chosen parameter after optimizing
the grid.

### Compatible-divisor refinement

The first weighted replay gave a sub-half stopped
ceiling at \(L=64\). The independent researcher
suggested eliminating the gcd penalty. For every
off-wheel prime dividing the gap, a contributing
pair of cofactors must either both contain it or
both omit it. In each class split the harmonic
mass into the part \(a\) omitting it and \(b\)
including it. Test \(b\le2a/p\) and
\(a^2+pb^2\le(a+b)^2\) on complete small supports.
Keep the larger uniform totient penalty to simplify
verification. Test lattice lower masses and point
multiplicities by direct norm counts, including
the factor-three bound for adjoining a prime square.
Compare the new \(L=64\) estimate with \(L=63\)
and retain failed bounds. No change of rank law.

## Result

On the [original single-level draw](prime_norm_window_free_period.md)
let \(w=\operatorname{bits}(W)\), \(g=332192808-2w\).
An occupied class here is a pair of index residues
\((x,z)\bmod W\) with a clipped integer lift passing
the indicated rank tests. Consider an implementation
of each whole-start query that visits every such
class with at least **one bit of memory traffic per
class**, even if its input list is free. Test both
\[
 F\equiv t_i\bmod MW^2,\qquad
 \left\lfloor\frac{72F+17}{X/2^b}\right\rfloor
  =\left\lfloor\frac{N_i}{X/2^b}\right\rfloor .
\]
Here \(M\) is any fixed positive integer. It can share
factors with \(W\). These are two restrictions on the
ordinary signed norm before its last equality check.

* At \(\log_2M+b\le g-64\), the probability of
  success on the sequential 35-start schedule is below
  **.476788** under Dirichlet GRH, even granting a full
  T4 year of memory traffic and free proofs. This is a
  bound for that class-by-class reader.
* At \(\log_2M+b\ge g-4\), equality follows
  immediately by size, since \(72MW^2\) exceeds
  the width of the matched bin. The two results leave
  a **60-bit gap**. Finding the occupied classes
  at the higher precision remains open.
* Keeping only prime labels as witnesses gave a
  .438418 ceiling at \(g-81\), and .503493 at
  \(g-80\). The improvement to \(g-64\) counts
  additional, multiply represented **wrong** levels.
  It does not use these levels as prime predictions.

A direct method of calculating the answer from many
classes together could avoid this traffic. So could
a stronger test integrated before the visit. The
[separate decoder](prime_norm_window_wheel_class.md)
makes one supplied class cheap in number of rounding
steps. The lower bound concerns the work remaining
if all classes passing these two tests are supplied.

### From an occupied pair to one start

Put \(r=166096404,\ X=2^{2r},\ T=2^r\),
\(D=2^{110730965},\ A=D/4,\ Q=105250000\).
Take \(W\) the product of the 6,046,252 primes from
5 through \(Q\), \(B=W/\varphi(W)<11\).
Use uniform passing \(0\le u<Y\) with \(W\mid Y\)
and \(2^{221461823}\le Y<2^{221461824}\). For
\(0\le i<n\le2^{18}\),
\[
 N_i=X+1+D(3+18(u+Wi)),\quad t_i=(N_i-17)/72
     =t_*+A(u+Wi),\quad
 F=2x^2+x+9z^2-2z .
\]
The two summands of \(F\) are each clipped below
\(X/32\). A false site used here is a representation
of \(N_i+72hMW^2\) for \(h\ne0\) in the same bin.
All counted labels are between \(X/2\) and \(2X\),
so every such representation lies inside both clips.
There is no other qualifying rank at this level:
\(W>An\), and every rank displacement is \(AW(i-j)\).

Given the pair and the rank, \(F\equiv t_i\bmod W^2\)
determines \(u=A^{-1}(F-t_*)-Wi\bmod W^2\), with
at most one representative in the draw. To see why
points cannot usually merge into a single base class,
suppose another pair in this class has increments
\(Wd,We\) and rank increment \(j\). Then
\[
            (4x+1)d+(18z-2)e=Aj\bmod W .
\]
For \(d=e=0\) this forces \(j=0\).
With \(d,e\) otherwise fixed, the line contains at
most \(W\gcd(d,e,W)\) residue pairs. Each lifts into
the full signed box in at most \(4T^2/W^2\) ways.
For \(U=T/W\) sum over \(|d|,|e|<U\), omitting
the origin. Expanding the gcd in totients gives
\[
 \sum \gcd(d,e,W)
 \le\sum_{l\mid W,\ l\le U}\varphi(l)
       ((2\lfloor U/l\rfloor+1)^2-1)
 \le 8 U^2 B .
\]
Over all ordered rank pairs in one start, divide by
\(Y/B\). The probability of any collision is bounded by
\(32 B^2 n^2T^4/(W^3Y)<2^{-962326}\), already
using only \(W>2^{48397931+25\cdot3982565}\).
The [stronger separation test](prime_norm_window_wheel_class.md)
also bounds failures of a nearest-plane decoder.
Here a single collision debit per start suffices
even for adapted rank searches on that start.

### Shifts in leading bins

Write \(L\) for a guaranteed deficit,
\(M2^b\le2^{g-L}\). The relative size of a shift
in one bin is at most \(72|h|/2^L\). For the
simple control take all positive \(1\le h\le H_0\)
and debit the whole interval of possible high-edge
failures at once. At unit scale starting at the
first bin boundary, a prefix of length \(s\)
has at most \(\delta s\) in the last \(\delta\)
fraction of its bins. Each full bin gives equality
and the last partial bin gives at most that fraction.
In the first \(\delta\) fraction, the bound becomes
\(2\delta s\) when \(s\ge1/2\), by counting the
leading segments of at most \(\lceil s\rceil\) bins.

Apply this with the cut starting at \(X\), a bin
boundary, and interval length \(18DY\). The initial
offset including the whole rank displacement costs
less than \(2^{-69000000}\) of this length.
For a direct probability bound complete the wheel
periods in each cut. The relative cost from at
most \(2^{b+2}\) endpoints is at most
\(2^{b+2}WB/Y<2^{-40000000}\), since
\(b\le g<28560400\) by the [integer census](prime_norm_window_wheel_class.md).
Thus the direct boundary debit is at most
\(72H_0/2^L+2^{-100}\).

For the stronger test count prime witnesses only
on the allowed subintervals, before wheel conditioning,
and use the unrestricted pair upper bound. If \(b\le14\)
then \(18DY/(X/2^b)<9/16\). Every positive shift
through \(\lfloor.43\cdot2^L/72\rfloor\) fits.
At \(b\ge15\) the initial interval covers at least
\(9/16\) of a bin. Use \(H_+\) positive and \(H_-\)
negative consecutive nonzero shifts with
\(72\max(H_+,H_-)\le2^{L-1}\). For \(H_0=H_++H_-\)
the aggregate loss in relative length is at most
\[
 d_0=\frac{72}{2^L H_0}
 \left(\frac{H_+(H_++1)}2+H_-(H_-+1)\right)
\]
plus the negligible endpoint corrections. Different
ranks may use different intervals **in the proof**.
The actual tests use the specified common bin width.

### Weighting distinct false sites

Denote a shifted label by \(J\). Allow
\(J=mp\) where \(p\) is prime and \(m\le2^C\)
is squarefree with all its prime factors above \(Q\)
and split for \(x^2+2y^2\), including \(m=1\).
Here \(C\le11000000\). The prime \(p>\sqrt{2X}\)
is unique. Each \(J=17\bmod72\), so \(p\) splits
as well. In the Euclidean norm ring
\(\mathbb Z[\sqrt{-2}]\) there are exactly
\(2\cdot2^{\omega(m)+1}\) representations with
both signs allowed. No coordinate vanishes for
these labels. Choosing signs and the congruence
slices as in the [signed norm proof](prime_norm_window_thinning.md)
gives exactly \(w(m)=2^{\omega(m)}\) signed sites
\(F=t_i+hMW^2\). Different offsets or ranks give
different labels. Each indicated site passes both
raw wheel projections. An even number of such sites
can cancel in a parity calculation.

Let \(S=\sum w(m)/m\) on the indicated support.
For a nontrivial cutoff, write \(\rho=1*\chi_{-8}\).
Then \(2\rho(j)\) counts the signed representations
of \(j\) before selecting signs. For \(t\ge2^{32}\),
rounding the two coordinates in the ellipse of
radius \(\sqrt t-1\) moves norm radius by less
than one. Excluding the origin gives
\(\sum_{j\le t}\rho(j)\ge1.11t\).
After partial summation the harmonic sum through
\(2^C\) is at least \(1.11(C-32)\log 2\).
Remove factors at \(2,3\) and the wheel by
multiplicativity. Their full harmonic multiplier
is \(9B/(2\Gamma)\) with
\(\Gamma=\prod_{5\le p\le Q}(1-\chi_{-8}(p)/p)>1.26\).
Indeed the [smaller-wheel value](prime_norm_window_annuli.md)
exceeds 1.3504 and the added reciprocal sum is
below .064. Among the remaining integers, multiples
of a prime square cost at most \(3/Q\) relatively,
since \(\rho(p^2 j)\le3\rho(j)\), also when the
prime is inert. The remaining terms are exactly
the weighted support. Consequently
\[
 S\ge S_-=(1-3/Q)\frac{2\cdot1.26}{9\cdot11}
                1.11(C-32)\cdot .693 .
\]
For the prime-only calculation \(S=S_-=1\).
The diagonal uses \(\sum w(m)^2/m\le S^2\)
because \(\sum_{d\mid m}w(d)w(m/d)=w(m)^2\)
for squarefree \(m\).

### First and second moments

Write \(H=2r+1,\ p_*=3B/(H\log2)\), and
\[
 p_-=14288242377/10^{17},\qquad
 p_+=14288242912/10^{17}.
\]
These are the [bracketing rates](prime_norm_window_free_period.md).
For \(U=nH_0\) shifted labels let \(Z_*\) count their
weighted sites inside their bins. The following bounds
are on the original accepted draw under Dirichlet GRH.
Over the interval of all starts, divisibility by
\(m\) selects one class, and \(J/m\) then has
step \(18D\). Its progression is reduced and
any counted prime automatically passes the wheel.
Apply the [two-endpoint estimate](quadratic_line_radius_strip_grh.md)
on each allowed subinterval, and divide by \(Y/B\).
For \(\epsilon=2^{-100}\),
\[
 \frac{\mathbb E Z_*}{US}
       \ge (1-10^{-6})p_-(1-d_0-\epsilon).
\]
The absolute error per endpoint pair is bounded
by \(2^{r+32}/\sqrt m\). With the interval count,
\(\sum w(m)\le2^C S\) and the start denominator,
the total relative error is far below \(\epsilon\)
even at \(C=11000000\). For an unrestricted first
moment take \(d_0=0\). The diagonal contribution
to the second moment after division by \((US)^2\)
is at most
\[
 \frac{(1+10^{-6})p_+}{U}
 \frac{H}{2r-1-C}\frac{1}{1-x},\qquad x=C/(26Q),
\]
where the last factor is a harmless enlargement.

For two different shifted labels write their gap
as \(\Delta=72W(A(i-j)+MW(h-h'))\).
For \(m,m'\) to contribute, \(d=\gcd(m,m')\)
must divide \(\Delta\). More strongly, every prime
dividing \(\Delta\) and one cofactor divides both,
because the residual primes exceed \(2^C\).
Impose the two congruences on \(u\) modulo
\(l=[m,m']\). The first large prime has step
\(18D l/m\). Drop a nonreduced class, which cannot
contain it. For the second prime use the
[first-prime Selberg square](prime_norm_window_translates.md)
with squarefree divisors up to \(2^z\) coprime to
\(6Wmm'\Delta\). The relative density for a divisor
\(a\) is \(1/\varphi(a)\) by CRT and the nonzero
gap. Stripping these forbidden factors gives the
usual harmonic lower bound for the normalizer.
The first step costs at most \(\exp(x)\) in added
totient factors and the rough sieve at most
\(\exp(2x+\lambda_\Delta)\), where
\[
 \lambda_\Delta=\sum_{p\mid\Delta,\ p>Q}1/(p-1).
\]

The common divisor penalty cancels in the sum.
Partition cofactor weights \(w(m)/m\) by their exact
intersections with the processed gap primes.
A class of mass \(a+b\), where \(b\) contains
the next prime \(q\) and \(a\) omits it, has
\(b\le2a/q\) by deleting that prime. Requiring
agreement at \(q\) replaces \((a+b)^2\) by
\(a^2+qb^2\le(a+b)^2\), multiplied by the same
previous divisor in both expressions. Induction
gives \(\sum_{\rm compatible} w(m)w(m')/l\le S^2\).
The inequality also holds for truncated cofactor
sets as long as deletion stays inside the set.

Take \(z=27682000-3C/4\) at the tested cutoffs.
The largest modulus is below
\(2^{110730965+5+C+2z}<2^r\). After charging all
Selberg pairs, \(\sum w(m)/\sqrt m\le2^{C/2}S\)
and \(\sum w(m')\le2^CS\), the raw endpoint
error divided by \(YS^2\) is at most
\(2^{r+32+2z+3C/2-221461823}<2^{-1000}\).
The earlier choice \(z=27682000-C\) also passes.
All sieve exponents here are for analysis only.

### Numerical bounds and failure before discovery

For ranks \(n\ge2^{16}\) the non-wheel part of a
nonzero gap has magnitude below \(2^{181000000}\).
Consequently \(\lambda_\Delta<181000000/(26Q)<.067\).
Above \(2^{40}\) the corresponding upper bound is
\(181000000/(40(2^{40}-1))\). For the smaller
primes above \(Q\) fix the first rank and both
shifts. Each prime permits at most one second rank
since \(A\) is a unit and \(n<Q\). Summing even
over integers between the cutoffs bounds the mean
log contribution by \(10/(n-1)\) over distinct pairs.
The full mean is below .000157. On this interval
\(\exp(x')\le1+1.04x'\) for \(0\le x'\le.067\).

Thus the second moment of \(Z_*/(US)\) is bounded
by its diagonal above plus
\[
 p_+^2 \left(\frac{H^2}{(2r-1-C)z}
 \frac{1+1.04\cdot.000157}{1-3x}+\epsilon\right)
       +\epsilon .
\]
For the prime-only control use the full earlier
sieve exponent 27,682,509 and the sharper
\(12.003p_+^2\) off-diagonal coefficient. The
first endpoint denominator \(2r-1\) covers even
the negative shifts below \(X\). At a single rank
the gap has rough part dividing \(M(h-h')\);
its bit length is at most \(28560400+104\) for
the positive-shift example. The coefficient 12.14
suffices there. For the simple prime-only test the
diagonal is at most \((1+10^{-6})p_+/U\).

Write \(l_1,l_2\) for the normalized lower first
and upper second moments. For a threshold \(R_0\)
put \(t=R_0/(U S_-)\). When \(l_1>t\), apply
the one-sided variance inequality to get
\[
 \Pr(Z_*>R_0)\ge
       \frac{(l_1-t)^2}{l_2-2t l_1+t^2}.
\]
The expression is conservative at the lower
mean, and \(S\ge S_-\). Debit \(2^{-100}\)
for any collision. For a positive-shift test on
the unrestricted label range also subtract the
whole boundary debit instead of reducing the mean.

| Ranks | Positive shifts | Deficit \(L\) | False classes above | Probability above |
|---:|---:|---:|---:|---:|
| 1 | \(2^{104}\) | 132 | \(2^{70}\) | .0823103 |
| 65,536 | \(2^{88}\) | 116 | \(2^{70}\) | .0832498 |
| 65,536 | \(2^{80}\) | 96 | \(2^{68}\) | .0782663 |

These use primes alone. For the weighted estimate use
\(R_0=8\cdot320000000000\cdot31557600\) bits, counting
one year at the T4 bandwidth assumption. At \(L=64\)
take the following concrete choices when \(b\ge15\).
The column \(U\) counts rank-shift pairs. Set
\(H_0=U/n,\ H_-=\lfloor H_0/3\rfloor,\ H_+=H_0-H_-\).
At smaller \(b\) use the all-positive .43-bin choice
at the same cutoff. The final column is a lower bound
common to the two cases.

| Rank count \(n\) | Cutoff bits \(C\) | \(U\) | Probability over budget |
|---:|---:|---:|---:|
| 262,144 | 8,500,000 | \(22\cdot2^{70}\) | .03437561 |
| 131,072 | 11,000,000 | \(27\cdot2^{69}\) | .02597550 |
| 65,536 | 11,000,000 | \(19\cdot2^{69}\) | .01677950 |

The search for cutoff values used floating point
for ordering trials only. Each selected estimate and
the subsequent recursion used exact fractions. A
different choice of cutoffs can only improve the
available lower bound. The full-year calculation
at \(L=63\) gave a ceiling .522474, too high to rule
out .50. Charging the actual 19,905,350 whole
remaining seconds instead gives .491157 at that
margin. At a larger \(2^{67}\)-bit threshold,
\(L=65\) gives .471472. With the shorter fixed
sieve exponent \(27682000-C\), the full-year
result at 64 is .493062.

To convert these events into a discovery ceiling,
call a start expensive when the number of distinct
required classes exceeds \(R_0\). Let \(d_n\)
be the lower probability above. Give free discovery
on every cheap start containing a prime. This
probability is at most \(p_n=n(1+10^{-6})p_+\)
by the ordinary rank rate. On an expensive start
the first whole parity cannot finish within the
budget. The cheap-success and expensive events
are disjoint by definition. Grant a free transition
to the next independent start in every other case.
With \(v\) a remaining upper probability the new
upper bound is
\[
                       p_n+(1-d_n-p_n)v .
\]
It increases with the probability of cheap success.
Start with the final unqueried 65,536 ranks at
\(v=p_{65536}\), then fold one small, one medium
and 32 large starts in reverse order. The full
weighted bound at 64 is **.476787386809** rounded
up. It requires no independence between class cost
and primes inside a start. The rank order must be
the stated one. The chosen tests may depend on
past independent starts and independent randomness.
Pre-inspection of the current seed to choose a
split, skipping expensive starts from side data,
or partial success without reading all occupied
classes would require additional analysis.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_survivors.py
~~~

The [replay](prime_norm_window_wheel_survivors.py)
checked 10,358 lifted sites, 3,200 prime shifts,
16,018 ordered collisions, 5,640 line counts,
2,112 boundary counts and 1,092 stopped words.
The first attempt at start inversion omitted
the rank term. The corrected run records 7,665
wrong results under that omission. Another 9,249
tests required the class carry. The weighted
extension matched 359 sites at 115 labels,
checked 268 shared factors, 516 incompatible
pairs, 24 nonempty mass splits and 1,758 square
bounds. Independent review gave the contraction
and the sharper endpoint estimate. Four low-priority
M4 runs including the first failed control used
1.01 CPU and 1.08 summed wall seconds with peak
RSS 20,283,392 bytes. No production or training
labels, GPU or cloud.

The [35-start plan](prime_norm_window_alias_projection.md)
still has .500453645426 conditional net credit
with timely exact answers. After proof, independent
replay and the earlier setup allowance its residual
is 398,107.02 seconds per answer. These bounds
retire visiting a partially screened list at the
specified precisions. An exact locator remains
open. The [wider progression](prime_norm_window_wheel_extension.md)
has a different rank step and its own acquisition
problem.
