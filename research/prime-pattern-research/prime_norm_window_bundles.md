# Choosing one prime after seeing relative starts

## Protocol · 2026-12-20

On the [guarded 56-quartet draw](prime_norm_window_strips.md)
try to improve the blind limit of 22 arbitrary binary
answers and one nominated proof by allowing the nomination
at every leaf to depend on the input. Give away every
wheel word, the lowest \(j\) and highest \(\ell\) bits
of every high word, and every relative difference of the
remaining middle words modulo their range inside each
group of quartets. The groups may depend on the first
three disclosures. Allow all independent training and
coins, unlimited computation on public data and fully
adaptive answers. A single proof must use a slot on
this draw. Count even an unverified true prime as success
for an upper bound. Keep the full conditional schedule
for comparing lower bounds with 23 answers.

Test the following sequence on paper before any large
search. No physical labels or holdouts.

* Use a smoothed Dirichlet GRH second moment over wheel
  and low words. Charge excess prime mass instead of
  treating conditional rates as equal. Try
  \(j+2\ell\le61979578\), with \(s=.017569\) per
  quartet of 131,072 positions. Compare independent
  groups with arbitrary dependence inside them.
  Test the 23 plus 9 and 24 plus 8 thresholds for
  \(2^{22}\) nominations.
* Average the covered fraction of the unknown middle
  word over the public relative shifts. Try the
  second moment of this fraction and the true union
  bound on each group as separate constraints. Test
  group sizes through 29. For a self-correlation
  \(J\) at a random displacement try to improve
  \(\mathbb E J^2\le s^3\) to \(15s^4\) by replacing
  just one member of the additive quadruple by a
  nonnegative Selberg square. Require a proof of its
  cyclic Fourier bound at every nonzero frequency
  including rational near-coincidences. Use formal
  support through \(2^{26000000}\), charge padding
  after trimming, and test the inequality on the
  worst partitions with 56 quartets. Reject the
  information limit if the gross upper estimate
  reaches .50. Check whether the same estimate fails
  at 30. Test a full 56-way relative disclosure with
  one fewer answer.
* Verify by finite Fourier enumeration of small
  squares, CRT products, nontrivial progression steps,
  partial periods, the conditional cancellation at a
  fixed prime, and false period and sign controls.
  On small exhaustive shifts compare actual
  capacities, first and second moments, products
  of failure probabilities and optimal selections
  with the proposed inequalities. Include omitted
  shifts, duplicate hits, clipping, padding, wrong
  carry and an adaptive proposal which uses forbidden
  absolute information. Require exact agreement of
  integer or rational identities, and numerical
  Fourier agreement within \(10^{-9}\). Use one
  low-priority M4 thread, offline. These are toy
  checks of analytic upper bounds. No learned
  enrichment is claimed.

## Result and scope

Assume Dirichlet GRH. Before extra answers, a ranking
using the adaptive edge disclosures below and all
relative middle words gains at most **3.3 parts per
billion** in expected prime yield over uniform ranking.
For fixed \(j+2\ell\le61,979,578\) and groups of at
most 40 quartets, the chance of nominating a prime
with 22 additional answers is **below .499847**.
The initial calculation through 29 gives .499042.
With one fewer answer
and all 56 in one group it is below .281111. The
price of computing the disclosures, answers and
proof can be zero for these upper bounds. The
result concerns the specified information on one
draw. A selector that uses the remaining absolute
words, redraws or multiple proof attempts has a
different resource model.

### Public inputs

Use \(r=166096404,\ X=2^{2r},\ P=X/2^{18}\),
\(A=2^{110730963}\) and the [linear draw](prime_norm_window_progressions.md).
Let \(W\) contain all primes from five through
\(2^{25}\), \(J\) the product of the 7,284 repeated
guards, \(K=AWJ,\ C=W/J,\ L=221229713-\operatorname{bits}(C)\).
The [wheel product](prime_norm_window_middle_lanes.md)
and the [guard size](prime_norm_window_translates.md)
give \(\log_2(WJ)<48518972,\ J\ge2^{116054}\),
so \(L\ge172942849\). There are \(A_4=C\prod_{p\mid C}
(1-4/p)>C2^{-28}\) passing wheel residues.
On each of 56 independent quartets draw a uniform
such \(y\) and independent uniform \(z<2^L\).
For \(0\le i<32768,\ 0\le d<4\) use
\[
 N_{i,d}=X+1+4A(3+18(c_*+J^2(y+Cz)))+72(iK+dP).
\]
These are the 7,340,032 slots, with no prior
exclusions. All lie in \([X,2X)\), already large
enough. A slot is good exactly at primality here.

Write \(z=u+2^j(x+Hv)\) with \(H=2^{L-j-\ell}\),
\(u<2^j,\ x<H,\ v<2^\ell\), all nonnegative.
Fix the slice sizes before drawing. Reveal all
\(y,u,v\), then choose the partition from those data
and independent coins. In each group reveal the
differences of all \(x\)'s from its leader modulo
\(H\). The remaining leaders are independent uniform.
Each member's hidden \(x\) is just a cyclic shift
of its leader. Averaging over the disclosed differences
is equivalent, for any rotation-invariant quantity,
to averaging independent uniform shifts of the
members. This order matters when the grouping is
chosen. The proof allows arbitrary further use of
the differences in the selector.

### Trimming rare classes

Set
\[
 s=.017569,\quad p=s/2^{17},\quad
 V_- = .03240017066179,\quad M=72K2^j .
\]
For a fixed \(v,i,d\), all the \(A_4 2^j\) choices
of \(y,u\) give distinct reduced classes modulo
\(M\). Indeed the variable part below \(M\) is
\(72AJ^2(y+Cu)\). They share one interval of length
\(B=MH=72K2^{L-\ell}>X2^{-19-\ell}\), beginning
with the label at \(y=u=x=0\) and this same top
word. Each class has exactly \(H\) terms there.
The [wheel estimate](prime_norm_window_mobius.md)
gives \(\varphi(M)/M>V_-\).

Apply the [smoothed character estimate](prime_norm_window_gap.md)
to the upper envelope of this interval \([a,b)\).
Convolve \([ae^{-\delta},b]\) with the uniform
logarithmic interval \([1,e^\delta]\), using
\(\delta=2^{-64-\ell}\). Its ordinary integral
is at most \(B+8\delta X<(1+2^{-40})B\).
The per-character error for the von Mangoldt sum
is less than \(2^{60}\sqrt{2X}\). In detail the
Mellin transform at a nontrivial zero \(w\) is
bounded by
\(6\sqrt{2X}\min(|w|^{-1},\delta^{-1}|w|^{-2})\).
The first \(65+\ell\) zero bands in the cited
calculation each cost at most \(48\cdot2^{28}\)
in square-root units, since
\(\log(4X/\delta)<2^{28}\). The remaining bands
cost at most \(\sum_{k\ge0}96\,2^{-k}(2^{28}+k)\).
Here \(65+\ell<2^{25}\), leaving room for the
trivial zeros and the omitted primes of induced
characters. Each omitted prime costs at most
\(\log(4X)\) and there are fewer than \(2^{29}\).
Keep all prime powers in the upper estimate.

Divide the weighted counts by \(H\log X\). The
main term is below \((1+2^{-40})/(V_-\log X)<p\).
Character orthogonality bounds the **sum** of
squared class errors by the squared per-character
bound. Restricting to the displayed classes, the
true prime fraction \(p_c\) satisfies
\[
 \mathbb E_{y,u}(p_c-p)_+^2
 \le\frac{2^{121}X}{A_4 2^j H^2(\log X)^2}
 <2^{67+2r-221229684-L+j+2\ell}\le 2^{-80}.
\]
We used \(A_4 2^L>2^{221229684}\) and
\(\log X>2^{27}\). This is uniform in the top
word for every slot.

Keep an arbitrary fixed subset of at most
\(\lfloor pH\rfloor\) prime-producing middle words
per slot, dropping only the excess. Cauchy and
a union bound charge the probability of **any**
removed prime occurrence by
\[
 56\cdot2^{17}(2^{-40}+1/H)<.000006675721<2^{-17}.
\]
There is no need to condition on a good public
draw or to assume independence of the prime flags.
These subsets and all padding below are devices
for a probability bound. No candidate is discarded
from an actual search.

### What a list can cover

Freeze the disclosures and any independent coins.
At 22 answers an adaptive binary tree can name at
most \(2^{22}\) distinct slots across all leaves.
A true nomination needs a hit somewhere on this
list, even if the answers can encode the location
of a prime perfectly. Let \(y_i\) be the retained
success probability of the list within group \(i\)
and \(n_i\) its number of nominations. The hidden
leaders are independent, so
\[
 \Pr(\text{list hits}\mid\text{public})=1-\prod_i(1-y_i),
 \qquad y_i\le n_i p,\qquad \sum_i y_i\le t=32s .
\]
For group size at most \(b\), \(y_i\le bs\).
Moving mass from a smaller entry to a larger one
until an endpoint is reached increases the union.
Thus at \(b=23\) it suffices to fill 23 and 9
quartet equivalents. Including trimming this gives
.498320035194 rounded up. At 24 and 8 it gives
.502950081609. At \(b=1\) the corresponding bound
is .432898572279. With 21 answers the total mass
alone gives \(16s\) before trimming, for all
group sizes.

### A uniform Fourier bound for the retained sets

Fix \(y,u,v,i,d\). As a function of \(x\) the label
is \(a_0+Mx\). Put \(Z=2^{26000000}\). For squarefree
\(d'\le Z\) coprime to \(M\), including one, use the
[Ramanujan square](prime_norm_window_sampler_smooth.md)
\[
 G=\sum_{d'}\frac1{\varphi(d')},\qquad
 F(n)=\frac1G\sum_{d'}\frac{\mu(d')c_{d'}(n)}{\varphi(d')},
 \qquad \nu(n)=F(n)^2 .
\]
Here \(c_q\) is the Ramanujan sum, with
\(c_p(n)=p[p\mid n]-1\) at a prime. Every true
prime label exceeds \(Z\) and gives \(F=1\).
The harmonic bound by grouping on the radical
gives \(G\ge V_-\log Z\). On a full CRT period
the summands are orthogonal, with
\(\mathbb E c_{d'}^2=\varphi(d')\), hence
\(\mathbb E\nu=1/G<13p-2^{-80}\).

For a prime \(q\) in this support, at \(q\mid n\)
the two terms with indices \(d',qd'\) cancel when
\(q\nmid d'\) and \(d'\le Z/q\). The remaining
indices exceed \(Z/q\) and avoid \(q\). Orthogonality
on the other coordinates now gives
\(\mathbb E(\nu\mid q\mid n)\le 1/G\), where the
conditioning event is divisibility by \(q\).
For any nonconstant Fourier character choose such
a prime \(q\) in its reduced denominator. On that
coordinate the square depends only on whether
the residue is zero. The average of the local
character on the nonzero residues is \(-1/(q-1)\).
Taking absolute values after this average bounds
the coefficient by
\[
                 (1/q+1/(q-1))/G\le2^{-24}/G .
\]
Multiplying the argument by \(M\) and translating
permutes these characters up to phase. Each
denominator divides the least common multiple of
two supported integers and is at most \(Z^2\).

Use normalized Fourier coefficients on \(\mathbb Z/H\).
Evaluate the progression on \(0\le x<H\) before
using a cyclic transform. The old rational frequencies
are spaced by at least \(Z^{-4}\) on the circle.
At a grid frequency \(k/H\) the contribution of
frequency \(\theta\) is weighted by the finite mean
of \(\exp(2\pi i(\theta-k/H)x)\), at most
\(\min(1,1/(2H\|\theta-k/H\|))\) in magnitude.
Except for the nearest frequency the sum of these
bounds is at most \(2Z^4(1+4\log Z)/H\), by ordering
the distances. This is below \(2^{-100}\) since
\(\log_2 H\ge110963271\). The old constant contributes
zero at a nonzero grid frequency. Thus for each
slot the nonnegative cyclic majorant \(\nu_*\) obeys
\[
        \widehat{\nu_*}(0)\le13p,\qquad
        \max_{k\ne0}|\widehat{\nu_*}(k)|\le 13p\,2^{-22}.
\]
No integer period is assumed to divide \(H\).
This argument only bounds a formal square. It never
constructs its terms at physical size.

### Replacing just one of four factors

For a quartet let \(A_0\) be the union of all
retained sets of middle words and \(a=|A_0|/H\le s\).
Pad it fractionally to
\[
 f=1_{A_0}+\frac{s-a}{1-a}1_{A_0^c},\qquad
 J(d)=\mathbb E_x f(x)f(x+d).
\]
Then \(0\le f\le1,\ \mathbb E f=s,\ 0\le J\le s\)
and \(\mathbb E J=s^2\). The sum of the slot
majorants plus the constant \(s\) dominates \(f\).
Call it \(g\). Its mean is at most \(14s\) and
its nonzero Fourier coefficients are at most
\(13s\,2^{-22}\) in magnitude. Using nonnegativity
for the replacement, then Fourier expansion,
\[
 \begin{aligned}
 \mathbb E_d J(d)^2
 &\le\mathbb E_{x,y,d} f(x)f(x+d)f(y)g(y+d)\\
 &\le14s^4+13s\,2^{-22}\sum_{k\ne0}|\widehat f(k)|^3\\
 &\le14s^4+13\,2^{-22}s^3<15s^4 .
 \end{aligned}
\]
The last inequality uses
\(|\widehat f|\le s,\ \sum|\widehat f|^2\le s\).
Simultaneously replacing all four factors would
pay for a much larger mean.

### Averaging the opportunity to choose a group

For \(b\) quartets with padded functions \(f_i\)
and independent shifts \(u_i'\) define their total
covered fraction
\[
 C_b=1-\mathbb E_x\prod_i(1-f_i(x+u_i')) .
\]
It is invariant under a common rotation. Thus it
depends only on the public relative differences
after the wheel and slice disclosures. Every
list has \(y_i\le C_b\) for its group, including
a list selected after seeing those differences.
Writing \(q=1-2s\), the first two moments satisfy
\[
 \mathbb E C_b=1-(1-s)^b,\qquad
 \mathbb E(1-C_b)^2=\mathbb E_d\prod_i(q+J_i(d)).
\]
The second identity uses two test points with
uniform displacement \(d\). Apply Hölder to
bound the right side by the largest single
\(\mathbb E(q+J_i)^b\). For \(k\ge2\) use
\(J_i^k\le s^{k-2}J_i^2\). This gives
\[
 M_b=q^b+bq^{b-1}s^2+
       15s^2((1-s)^b-q^b-bq^{b-1}s),\qquad
 \operatorname{Var}(C_b)\le V_b=M_b-(1-s)^{2b}.
\]
For comparison using just \(\mathbb E J_i^2\le s^3\)
replaces \(15s^2\) by \(s\).

Let \(a=t/2=16s\). If all list probabilities are
at most \(a\), packing to \(a,a\) suffices. If
one probability \(y\) exceeds \(a\), use a union
bound on the others and group independence to
get \(y+(1-y)(t-y)=t-a^2+(y-a)^2\).
Only groups of size above 16 can contribute this
excess. When the largest size is at least 24,
at most two such groups exist. Through size 28
enlarge those groups to 28 each by adding fresh
independent uniform translates of arbitrary
admissible shapes, including an artificial second
group if necessary. This increases each capacity
pointwise. At 29 the corresponding sizes are
29 and 27. The two enlarged capacities are
independent before the relative shifts are
revealed. For \(U=C_b-a,\ V=C_c-a\), use
\[
 \max(U_+^2,V_+^2)\le
       (U^2+V^2+|(U-V)(U+V)|)/2 .
\]
Writing \(u=1-(1-s)^b-a,\ v=1-(1-s)^c-a\)
and \(w=V_b+V_c\), Cauchy gives the gross upper bound
\[
 t-a^2+\frac{u^2+v^2+w+
       \sqrt{((u-v)^2+w)((u+v)^2+w)}}2 .
\]
All group choices here precede the relative shifts.
Sizes through 23 already have the direct bound.
The table includes the expected trimming loss and
rounds upward.

| Largest two sizes after padding | Using \(s^3\) | Using \(15s^4\) |
|---|---:|---:|
| 27 and 27 | .498236479918 | .495391598776 |
| 28 and 28 | .501120740625 | .497966016621 |
| 29 and 27 | .501780468629 | .499041667894 |
| 30 and 26 | .503477840884 | .501270267210 |

The last row exposes a cost omitted by the estimate.
A list can spend mass on slots that hit the same
middle words. The [independent extension](prime_norm_window_private_slots.md)
charges each selected slot and bounds the fraction
covered by only one quartet. It reaches 34 and 22
with an upper bound of .499846030539. I checked
its group packing, the factor of two in the
variance bound from invariance under common shifts,
the use of the slot majorant for one exclusive
moment and the handling of duplicate slots.

## Replay and search implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_bundles.py
~~~

The [replay](prime_norm_window_bundles.py) used
three CRT periods. It checked 1,728 unit residues,
ten conditional cancellations, 32 denominator
classes, 3,493 exact reconstructions, 336 cyclic
Fourier coefficients and nine additive energies.
Treating a partial period as complete broke 335
coefficients. The sign control broke 316. In
73 relative-shift cases there were 418 list-length
checks, three clipped entries, three duplicates
and four padded sets. Two second moments changed
when just the first shift was used. All 512 optimal
list comparisons satisfied the packing inequality.
There were 686 middle-word permutations and 539
failures of the wrong carry. An eight-singleton
example gives \(1/8\) for a fixed choice and one
for a choice using the absolute word. The physical
bounds used rational arithmetic and upward rounding
of square roots. The first run used .27 M4 CPU
seconds, .29 wall seconds and 18,137,088 bytes
peak RSS. No physical labels, GPU, Colab or
predictive holdouts.

The [23-answer plan](prime_norm_window_zero.md)
has over \(2^{221229661}\) prime starts per position
under Dirichlet GRH. Its .500027405556 net floor
requires timely exact acquisition and includes seed,
guard, digit, false-mark and .002002 execution
allowances. Charge up to 1,548,608,600 input bytes,
2,444,125.94 projected T4 seconds for base-3 proof
and 2,555,016.36 for independent base-6 replay,
75 reserve days, one CPU second, 4,700 per real
start and .0010003 per position. Acquisition, input,
transfer, decoding, records and overruns must fit
19,018,314.47 seconds. There is no measured timely
reader. The [direct model](prime_norm_window_reciprocal.md)
still gives about 138,222 years for .50 on one
T4 plus one concurrent M4 thread.

A next test is to increase the formal square
cutoff by bounding each rational coefficient
according to its denominator. Test whether the
resulting smaller mean can control actual overlaps
between selected slots even when much larger
groups share relative words.

## Registered refinement after the first replay

Expand the same square with support through
\(Z=2^{51700000}\). At a reduced denominator
\(q>1\) in its full CRT period try the bound
\(3^{\omega(q)}/(\varphi(q)G)\) by distinguishing
primes in the left factor, right factor or both.
Test each local type by exact orthogonality.
Sum the near and far terms separately in dyadic
denominator ranges. Seek a cyclic majorant of
mean at most \(6.43p\) with nonzero Fourier
coefficients at most \(6.43p\,2^{-22}\).
Use the nonconstant Fourier modes of the padded
function to target \(\mathbb E J^2\le6.5s^4\).
Check the earlier lower cutoff in the same
calculation for comparison. The single large
group extension should then cover at least 39
quartets by the previous price .437. For 40
through 56 the smaller groups have total budget
at most \(16s\). Test the exact convex endpoint
bound at price .48 using the excess above the
quadratic and a variance estimate. Check the
candidate bound on small rational grids including
the point at which the larger endpoint changes.
Report the first failure, including all trimming.
Compare a single 56-way group directly using a
price near .36. Use no production-sized expansion.

### Larger denominator check

The \(q^{-.93}\) estimate gives a projected bound
slightly above .50 at 40 quartets. Try
\(Z=2^{55480000}\) instead. Group primitive fractions
in each large denominator range by a common divisor
\(d\) of their denominators, improving separation by
\(d\). For every ordered partition of the prime factors
of \(q\) into three parts, omit the part with largest
product. This bounds \(3^{\omega(q)}\) by three times
a divisor sum over \(d\le q^{2/3}\). Require
mean \(\le6p\) and nonzero spectrum \(\le6p2^{-22}\)
after summing all dyadic ranges. Try \(6.01s^4\)
on the second moment. Test 40 and 41 by the same
convex endpoint argument and check the former bound
as a control. On toy periods compare the partition
count, spacing within denominator classes and
the cyclic sum against direct enumeration.

## Refinement through 40 quartets

The improved square works over the same disclosures.
Take \(h=\log_2 H\ge110963271,\ z_*=55480000,\ Z=2^{z_*}\).
The [harmonic lower bound](prime_norm_window_sampler_smooth.md)
now gives \(1/G\le1/(V_-\log Z)<6p-2^{-80}\).
The original spacing bound \(Z^{-4}\) alone is too
small at this cutoff.

### Denominators sharing a factor

For a rational frequency of reduced denominator
\(q\), the full-period coefficient of the square satisfies
\[
                 |c(q)|\le\frac{3^{\omega(q)}}{G\varphi(q)} .
\]
Here the notation denotes the coefficient at any
fixed numerator. To prove it, expand the two
Ramanujan sums. A prime outside \(q\) must occur in
both indices or neither by orthogonality. The product
\(d\) of those occurring twice contributes
\(1/\varphi(d)\) after averaging. Summing over
possible \(d\le Z\) costs at most \(G\) before the
normalization \(1/G^2\). At a prime \(p'\mid q\)
there are three possibilities. Its local coefficient
has magnitude \(1/(p'-1)\) when used once and
\((p'-2)/(p'-1)^2\) when used twice. This gives
the estimate, also after the invertible affine
substitution. Each denominator is squarefree.

For denominators below \(2^{512}\), keep just the
closest frequency as before using spacing
\(2^{-1024}\). At a nonzero discrete frequency the
constant contributes zero and the closest nonconstant
coefficient is at most \(2^{-24}/G\). All other small
frequencies together cost below \(2^{-100}/G\).
At zero take the constant exactly and charge the
same small tail.

For \(Q=2^m,\ 512\le m\le2z_*\), consider
\(Q\le q<2Q\). An intermediate bound uses
\(3^{\omega(q)}/\varphi(q)\le q^{-.93}\) from
\(p'>2^{25}\). The finite Fourier kernels on one
range sum to at most
\(1+8Q^2(1+\log(4Q^2))/H\). Multiplying these
bounds and summing works at \(z_*=51700000\),
where \(1.07(2z_*)+120<h\). It gives \(6.43p\)
for the mean and \(6.43p2^{-22}\) off zero.

To reach \(z_*=55480000\), partition the prime
factors of \(q\) into three ordered parts and delete
one having largest product, breaking ties by index.
The remaining product \(d\) satisfies \(d^3\le q^2\),
and the two remaining parts can be reconstructed
in \(2^{\omega(d)}\) ways. Hence
\[
 3^{\omega(q)}\le3\sum_{d\mid q,\ d\le q^{2/3}}\tau(d).
\]
Also \(q/\varphi(q)<2\) since its log is at most
\(2z_*/(25(2^{25}-1))<\log 2\). For fixed \(d\),
distinct reduced fractions in this range with
denominators divisible by \(d\) have circular
separation at least \(d/(4Q^2)\), by taking the
cross difference. Put \(D=(2Q)^{2/3}\). The sum
of absolute contributions on this range is at most
\[
 \frac6{GQ}\sum_{d\le D}\tau(d)
 \left(1+\frac{8Q^2(1+\log(4Q^2))}{Hd}\right)
 \le\frac6G\left(2^{29-m/3}+2^{87+m-h}\right).
\]
For the last step use
\(\sum_{d\le D}\tau(d)\le D(1+\log D)\) and
\(\sum_{d\le D}\tau(d)/d\le(1+\log D)^2\).
Even multiplying the worst two terms by \(2^{27}\)
ranges gives a total below \(2^{-100}/G\).
Consequently the new majorant has mean at most
\(6p\) and off-zero coefficients bounded by
\(6p2^{-22}\). The proof charges the finite
interval and the cyclic wrap simultaneously.

For the unpadded quartet indicator of mass \(a_0\le s\),
the energy bound with mean factor \(\kappa\) gives
\(\kappa s a_0^3+\kappa s2^{-22}a_0^2\).
Padding changes the constant Fourier coefficient to
\(s\) and multiplies all others by a number in
\([0,1]\). Therefore
\[
 \mathbb E J^2\le s^4+\kappa s a_0^3-a_0^4+
                   \kappa s2^{-22}a_0^2 .
\]
The right side increases up to \(a_0=s\).
Use \(6.5s^4\) at \(\kappa=6.43\) and \(6.01s^4\)
at \(\kappa=6\).

### Exact endpoints of the slot price

Use the [priced maximum](prime_norm_window_private_slots.md)
\(D_b=\max_{\mathcal L}(y-\lambda x)/(1-\lambda)\)
over all lists within the largest group, where \(x\)
charges \(p\) per slot and \(y\) is covered mass.
Its variance is at most \(v=bs^2/8\). To reproduce
the mean bound \(d_b\) there, replace the factor
13 by \(\kappa\) in the exclusive second moment
and 15 by the new energy factor in \(M_m\). All
other hypotheses on the slot and quartet functions
are identical. For sizes 35 through 39 keep
\(\lambda=.437\) and the two-group Cauchy bound.

For \(b\ge40\) every other group together has
mass at most \(16s=a=t/2\). If \(y\ge a\) in
the large group, the upper probability
\(y+(1-y)(t-x)\) decreases with \(x\). Use
\(x\ge\max(y,(y-(1-\lambda)D_b)/\lambda)\).
Up to \(y=D_b\) the resulting expression increases.
Beyond \(D_b\) it is convex until
\(y=\lambda t+(1-\lambda)D_b\). If the lower
endpoint is \(a\) use \(t-a^2\). If \(D_b>t\)
the increasing branch alone suffices. Including
the case \(y<a\), the bound is thus at most
\[
 \max\left(t-a^2+(D_b-a)_+^2,\ \lambda t+(1-\lambda)D_b\right).
\]
Take \(\lambda=.48\). At \(D_b\le a\) the first
term dominates. Above \(a\) the difference of the
second and first is \((t-D_b)(D_b+\lambda-1)\).
Only \(D_b>1-\lambda\) can require a correction,
of size at most \((t+\lambda-1)^2/4\).
For \(a\le d_b<1-\lambda\), shift \(D_b\) upward
to mean \(d_b\) in the increasing bound and apply
the one-sided variance inequality to the correction.
The gross upper estimate becomes
\[
 t-a^2+(d_b-a)^2+v+
 \frac{(t+\lambda-1)^2v}{4((1-\lambda-d_b)^2+v)} .
\]
For the single group of 56, separately use just
\(\lambda t+(1-\lambda)d_b\) at price .36.

These upper estimates include \(2^{-17}\) for
trimming. Entries above .50 mean this test fails
to exclude the proposed information budget.

| Largest group | Cutoff exponent 51,700,000 | Cutoff exponent 55,480,000 |
|---:|---:|---:|
| 35 | .494303694501 | .493842864662 |
| 36 | .495478426972 | .494954758252 |
| 37 | .496764824746 | .496176774576 |
| 38 | .498152773137 | .497498170259 |
| 39 | .499641739898 | .498918424186 |
| 40 | .500134978922 | .499217628299 |
| 41 | .502038900388 | .501037188503 |
| 56 | .529157174024 | .526623839349 |

Combining the bounds for the smaller groups with
the new column, **every partition with maximum
size at most 40** stays below .50. The .499217628299
entry refers to a largest group of exactly 40.
For example, the earlier estimate at 34 was
.499846030539. No information from a price that
depends on the unknown middle word has been used.

The added [replay](prime_norm_window_bundles.py)
checked 37 denominators, 51,938 cyclic gaps and
102 local coefficients. On 1,170 packing cases
the linear endpoint won twice and discarding
it broke one bound. The first extended run mixed
a floating zero into a rational equality, triggering
an assertion. With the zero kept rational the
replay passed. Including the original run, three
checks used .86 M4 CPU seconds, .90 summed wall
seconds and 21,135,360 bytes peak RSS.

A next test should try to use visible overlap
information constructively. On the largest group,
check whether one query can identify the missing
absolute translation for just the selected positions
without expanding the whole table. Count physical
arithmetic needed to obtain that query as well as
each proof attempt.

## Direct ranking test before the final calculation

Measure the expected number of real primes in any
top \(k\) positions before giving additional answers.
Use all relative middle words across 56 quartets.
Try to exclude even \(1.000002\)-fold enrichment
over a uniform list for every \(1\le k\le7340032\)
using the same smoothed estimate. Also allow a
common slice chosen adaptively by requesting the
next high or low bit of every word, with a charge
of two or one respectively and total 61,979,500.
Give the relative middle differences at the end.
Use Cauchy on selected entries and sum square
errors over possible terminal widths. Verify the
conditioning on every stopping cell of a small
adaptive tree, including early stopping, rotations,
clipping and ties. Include a control in which
the terminal slice is chosen from the hidden bits.
Compare the fixed full-budget result, largest
and smallest lists, and the information needed
for 10-fold enrichment.

### Tighten the baseline before rerunning

The coarse comparison passed. Remove the slack
from \(p\) and from the lower rate by carrying
the same exact wheel ratio \(V\) on both sides.
Use the lower two-endpoint error at a fixed passing
wheel word before any exposure and the smoothed
upper envelope on terminal cells. Test a relative
excess below four parts per billion at the adaptive
budget. Retain the first replay as a control.

## Expected yield of a ranking on the same screened pool

With **no extra answers**, one can condition on
all 56 relative middle words at once. The resulting
bound applies to every algorithm that ranks using
the specified inputs, even if trained on independent
data. Under Dirichlet GRH the gain in expected prime
yield at any fixed cutoff is below **3.3 parts per
billion** for the following adaptive disclosure.

Begin with the wheel words and independent coins.
Reveal a column of low bits across the 56 high
words for one unit, or a column of high bits for
two units, proceeding inward from either end.
Decide which column to read and when to stop from
previous disclosures. Stop by \(B_0=61979500\)
units. Only then reveal all relative differences
of the remaining middle words modulo \(H\).
Use any rule for ordering the 7,340,032 positions
and any public tie rule. Include every position
when counting the baseline, keeping the same
sieve history. The metric is expected primes
in the first \(k\) divided by expected primes
in a uniform list of the same size. This avoids
dividing by a realized count that can be zero.

Let \(V=\varphi(M)/M\), the same for all these
moduli, and put \(p_*=(1+2^{-40})/(V\log X)\).
At a fixed terminal pair \(j,\ell\), reaching that
pair depends only on the exposed edges and wheel
words. The conditional distribution of each slot's
middle word is uniform even after the final relative
differences, by the common cyclic translation.
Write \(p_i\) for its conditional prime fraction.
Use the earlier smoothed bound with \(p_*\) in
place of \(p\), before restricting to that stopping
event. Every squared positive excess is nonnegative,
so dropping the stopping indicator costs at most
the full moment for that width. Summing over
possible widths gives for each slot
\[
 \mathbb E(p_i-p_*)_+^2\le
 \sum_{j+2\ell\le B_0} 2^{-61979658+j+2\ell}
 \le (B_0+2)\,2^{B_0-61979658}=\sigma^2 .
\]
For a fixed pair take just its term. This argument
permits different choices of edge at different
nodes. Revealing the final differences earlier
could bias later choices of slice.

Write \(m=7340032\) and let \(I_i\) indicate that
slot \(i\) is in the first \(k\). Since \(\sum I_i=k\),
Cauchy over draws and positions bounds the selected
expected rate by
\[
 \frac1k\sum_i\mathbb E I_i p_i
 \le p_*+\sqrt{m/k}\,\sigma .
\]
At each fixed passing wheel word the [two-endpoint bound](prime_norm_window_translates.md)
on the full \(2^L\)-term progression has count
error below \(2^{r+32}\). Thus a uniform list has
rate at least \((1-2^{-100})/(V\log(2X))\), since
\(2^{r+32-L}\log(2X)<2^{-100}\).
The ratio is at most
\[
 \frac{(1+2^{-40})(2r+1)/(2r)
       +.03240017180909\log(2X)\sqrt{m/k}\,\sigma}
      {1-2^{-100}} .
\]
The first term retains the same wheel on both
sides. Applying separate loose brackets to the
rates had given 1.000001236017 at \(k=1\).

| Disclosure | First slot | First 4,194,304 slots |
|---|---:|---:|
| Adaptive through 61,979,500 | 1.000000003275 | 1.000000003012 |
| Fixed at 61,979,578 | 1.018382823714 | 1.000008978998 |
| Fixed at 61,979,595 | 7.655291997027 | 1.003249657306 |
| Fixed at 61,979,596 | 10.412004202502 | 1.004597081410 |

The bounds decrease with \(k\). For all slots the
ratio is exactly one. At a fixed charge of 61,979,595
even tenfold enrichment is excluded. The next
charge exhausts this estimate at the first slot.
The calculation puts no such cap on predictors
that inspect other functions of the hidden shift.

The two further replays enumerated 4,096 draws in
1,072 terminal cells, including 336 early stops,
864 ties and 3,216 cutoff comparisons. Public
paths retained every common rotation. Stopping
based on a hidden low bit removed half the possible
words in that control. The last two replays cost
.60 CPU and .63 summed wall seconds. All five
parent runs here used 1.46 M4 CPU and 1.53 summed
wall seconds with peak RSS 21,135,360 bytes.
The pricing, status and untouched training and
confirmation sets above still apply.
An independent researcher checked the terminal
conditioning, shape count, matched rates, and the
denominator and price arguments through 40.
