# Repeated reflections on randomly rounded grids

## Protocol · 2026-12-19

The [pair argument](prime_reflection_pair.md) handles at
most three slots at one length. A product of four signs
can have its leading two mixed coefficients cancel at
many positions. Test whether one slot can nevertheless
be isolated at enough positions simultaneously for every
small subset on the [random grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Use the prime-pool size as an explicit assumption,
retaining the existing Dirichlet GRH qualification.
No randomness assumption about primes in the actual
label progressions will be made.

For a shift difference involving \(h\) grid directions
use the rational \(\sum \pm b_j/r_j\) after doubling.
Distinct fractions are separated by their first \(206h\)
binary digits. Price the multiplicity of ordered samples,
then bound the frequency of long constant runs in the
rational via the exact exponential moment on uniform
binary strings. Use Jensen across position blocks and
a union bound over signed differences, before any
observations. Try guard widths 5 through 12 and moment
bases from 1.25 through 2.25. Use the same fixed range
of 66 million positions for all allowed lengths.
Look for a ceiling below half including bad grids for
five and seven slots per length, including at least
512 adaptively chosen measurements if possible. Retain
weaker results and any unsuccessful budgets. Only use
a parameter setting after verifying it by exact rational
inequalities. A choice of analytic bound spends no
predictive holdout.

At an isolated position compare the carry from a guard
of all zeros with that from all ones, after reindexing
by one maximal slot. Check incoming carries from both
sides, adjacent lengths, negative translations and a
control omitting the separation condition. Verify the
moment recurrence by exhaustive strings at small sizes
and compare small rounded shift fractions to direct
bit tests. Check the companion estimates for pairs,
shared profiles and the full vector in a separate
arithmetic replay. Reject any omitted boundary case,
and credit no time saving from an upper bound.

## Extension before the control run

The independent prime-researcher proposed a sharper
probability bound using a nonnegative Fejér polynomial.
Its nonzero frequencies stay far from the exceptional
zero in the [rounded sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Test signed differences at widths 7, 9, 11, 13, 15
and 16 with moment orders \(11h,8h,6h,5h,4h,4h\).
Count **all** isolated thresholds at each bit, using
four extra guard bits to handle misalignment. Try to
cover 1,024 adaptive mixed measurements with every
length allowed to repeat, including one common
length for all of them. The same label at the same
length is used only once. Seek a six-choice ceiling
below .23 and below .36 with 512 lcm bits, including
the exceptional grid probability.

Use exact positive Fourier coefficients at small
degrees to check repeated positions and the stride
condition. Include a shorter stride control. Check
every signed comparison of the mixed Boolean
coefficient by four-corner differences for multiple
subset sizes. Enumerate guard bins and their hidden
low bits. Require exact constant sign when a bin is
used and enough complete bins on both sides. Price
the entropy calculation separately from the stronger
bound. Charge no empirical prime lift.

## Result

Allow **1,024 adaptive observations**, with no spacing
or repeat limit on lengths. Each pair (slot, length)
is used at most once per path. The [original moving
words](prime_reflection.md) and measured bits are unchanged.
For length \(d+1\), \(l-2^{24}\le d<l=83048426\), ask
for the parity of the overlap of reflected ones or the
second binary bit of the reflected distance. The same
length on 1,024 distinct slots is permitted. Adaptive
anchor remainders can be interleaved, with lcm \(Q\).

For six proposals on the all-failure path, the probability
of a prime averaged over **both the grid and anchor** is

* below **.215667** without remainders,
* below **.327364** with \(Q\le 2^{512}\).

The grid law uses 24 ordered distinct primes uniform
from the pool in \((2^{102},2^{103})\) congruent to
five modulo six. The only number-theoretic assumption
is that this pool contains at least \(2^{94}\) primes,
as in the [Dirichlet GRH calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md).
Each numerator \(b_j\) is uniform from one through
\(\lfloor r_j/2048\rfloor\), independently given the
primes. All grid parameters are visible. This upper
bound charges the entire probability of a bad grid
as a hit. It applies to a single uniform draw. Choosing
a deliberately atypical grid or repeatedly redrawing
until one appears changes the model. For each good
grid the sieve bound holds on every observation
transcript. The [pair bound](prime_reflection_pair.md)
for at most three slots per length applies even to
a fixed exceptional grid.

## Separation of the actual low shifts

Put \(k=166096404\), let \(C_e\) denote each moving
word's public shift and let
\[
 I=\{8192,\ldots,8192+66000000-1\},\qquad N=|I|.
\]
For a difference of two distinct tags write the
nonzero direction coefficients as \(\epsilon_j=\pm1\),
their number as \(h\), and
\(\theta=\sum \epsilon_j b_j/r_j\bmod1\).
The [exact rounding identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
gives, in circular distance,
\[
 \left\|(C_e-C_f)/2^i-2^{k+2049-i}\theta\right\|
                        <48W\,2^{-i}<2^{1596-i}.
\]
The denominator of \(\theta\) is exactly the product
of the changed primes. Each has just one nonzero
numerator term modulo that prime. It is odd and
below \(2^{103h}\). For \(g\le16\) the doubled
fraction stays at least \(2^{-103h-g}\) from either
dyadic endpoint \(\pm 2^{-g}\). Thus for all \(i\in I\)
\[
 \left\|(C_e-C_f)/2^i\right\|\le2^{-g}
 \quad\Longleftrightarrow\quad
 \|2^{k+2049-i}\theta\|\le2^{-g}.                             \tag{1}
\]
Equivalently the first \(g\) fractional digits are
identical. Negative differences give the same event.

### First estimate by counting binary strings

After any indicated doubling, at most one distinct
fraction can have a given prefix of \(206h\) bits,
by separation of reduced rationals. Its denominator
specifies the unordered primes. For each of the
\(h!\) assignments the residues specify all numerators.
The probability of the prefix is at most
\(h!2^{-185h}/D_0\), with \(D_0=1-276\cdot2^{-94}\)
accounting for sampling without replacement.
This costs at most \(h!2^{21h}/D_0\) times its uniform
bit probability. Partition the positions in order of
increasing doubling exponent into full blocks of
\(m_h=206h-g+1\), discarding a final tail. If the
close fraction exceeds \(\alpha\), the average full
block count exceeds \((\alpha-.0001)m_h\), since
less than \(4944/66000000\) of the positions are lost.

For fair independent bits and weight \(b>1\) per
close start, let the state be the final run length
capped at \(g-1\). A different bit moves to one and
an identical bit advances, multiplying by \(b\)
when already capped. Take \(v_1=1,\ v_{j+1}=2\lambda
v_j-1\) through \(j=g-2\), \(\lambda>1\). If
\((2\lambda-b)v_{g-1}\ge1\), the one-step weighted
expectation of \(v\) is at most \(\lambda v\).
All entries are at least one, so the moment of
the count on \(206h\) digits is at most
\(\lambda^{206h-1}\).

Apply Jensen to the exponential of the mean block
count and Markov's inequality. For
\(c\le b^{\alpha-.0001}\), summing over
\(\binom{24}h 2^{h-1}\) signed patterns up to
overall negation costs at most
\[
  \frac{c^{g-1}}{2\lambda D_0}\frac{r}{1-r},
              \qquad r=48\cdot2^{21}(\lambda/c)^{206}<1 .
\]
The [replay](prime_reflection_runs.py) obtained the following
bounds using a single isolated reference threshold.
At a separated position the bottom guard of all
zeros and that of all ones force opposite parities.
The high guard avoids the other \(s-1\) thresholds
with probability at least \(1-(s-1)2^{-g}\). Taking
one residue class modulo \(g+1\) and the orthogonality
argument below gives the indicated correlation exponent.

| Maximum even size \(s\) | \(g\) | \(b\) | \(\lambda\) | \(\alpha\) | \(c\) | Grid risk below | Exponent at least |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 6 | 1.8 | 1.06117 | .293 | 1.1878 | .00929 | 7,169 |
| 6 | 10 | 1.9 | 1.01268 | .18 | 1.1223 | .09573 | 246 |

The second exponent alone is already too small to
pay for 512 mixed observations. The next bound uses
the arithmetic of the sampler before the bit count.

### Fejér moments over all bit positions

Put \(R=2^{g-2}\) and
\[
 f(x)=R^{-2}\left|\sum_{j=0}^{R-1}\mathrm e(jx)\right|^2,
 \qquad \mathrm e(x)=\exp(2\pi\mathrm i x).
\]
This lies in \([0,1]\), has nonnegative Fourier
coefficients of sum one, degree \(R-1\) and mean
\(1/R\). For \(\|x\|\le2^{-g}\) the sine quotient
gives \(f(x)\ge8/\pi^2>1/1.24\). Thus the close
indicator is at most \(1.24f\).

For an integer \(F\ne0\) arising in a product of
at most \(24\cdot11\) such factors at the specified
doublings, \(F\) is divisible by
\(2^{k+2049-\max I}\), and \(|F|+2^{103}<2^k\).
For a single random denominator prime \(r\), let
\(v\) be the centered residue of \(F\) modulo \(r\).
No possible \(v\) equals \(F\). Hence each specified
\(v\) has probability at most \(1629000/2^{94}\),
since \(F-v\) has fewer than \(k/102<1629000\)
distinct prime divisors in the pool. The mean of
\(\mathrm e(Fb/r)\) over the numerator has magnitude
at most \(\min(1,1025/|v|)\), interpreted as one at
zero, by the geometric sum. Summing this envelope
through \(|v|\le2^{73}\) costs at most
\(1+2050(1+63\log2)<91700\), by summing trivially
through 1025. Use \(1025/2^{73}\) on the remainder.
The expectation over the prime of the absolute
numerator mean is bounded by
\[
            \epsilon=(1629000\cdot91700+
                                   1025\cdot2^{21})/2^{94}.
\]
For \(h\) directions multiply these bounds on
independent primes, then condition on distinctness
at cost at most \(1/D_0\) **on the nonnegative product
of magnitudes**. This gives
\(|\mathbb E\,\mathrm e(F\theta)|\le\epsilon^h/D_0\).
A zero harmonic must instead be kept with weight one.

Split \(I\) by residue modulo \(g-2\) and put
\(m=\lfloor N/(g-2)\rfloor\). Use moment order
\(p=\kappa h\), with \(\kappa\) from the table below.
Raise the average of \(f\) to power \(p\). Jensen
bounds it by the size-weighted average of the moments
on the separate residue classes. Each moment expands
as the average over \(p\) uniformly sampled positions
with replacement. For a tuple with \(j\) distinct
positions discard repeated factors using \(0\le f\le1\).
In the remaining product only the all-zero harmonic
gives \(F=0\). Indeed the highest nonzero digit
contributes at least \(R^u\) after removing a common
power of two, while lower digits contribute at most
\((R-1)\sum_{v<u}R^v=R^u-1\). This is where the stride
matters. The constant term is \(R^{-j}\), and the
nonconstant contribution is at most \(\epsilon^h/D_0\).

At each successive position the probability of
repetition is at most \(p/m\). Consequently the
tuple average of \(R^{-j}\) is at most
\((1/R+p/m)^p\) by conditioning successively.
Markov, \(h\le24\), and the union over signed
differences now give a grid failure bound
\[
 \frac{B}{2D_0(1-B)},\qquad
 B=48(1.24/\alpha)^\kappa
                 ((1/R+24\kappa/m)^\kappa+\epsilon).          \tag{2}
\]
This bounds the probability that **some** signed
difference has more than fraction \(\alpha\) of
close positions. The union uses
\(\binom{24}h2^{h-1}\le48^h/2\). There is no
\(h!\) cost for these moments. No independence
between positions or between slots has been used.

| Even maximal multiplicity \(s\) | \(g\) | \(\kappa\) | \(\alpha\) | Grid risk below | Correlation exponent at least |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2–8 | 7 | 11 | .10 | .000913 | 15,292 |
| 10–28 | 9 | 8 | .030 | .004502 | 9,657 |
| 30–86 | 11 | 6 | .0097 | .007074 | 5,997 |
| 88–222 | 13 | 5 | .0037 | .004255 | 3,577 |
| 224–500 | 15 | 4 | .00126 | .009233 | 3,207 |
| 502–1,024 | 16 | 4 | .00057 | .029336 | 3,400 |

The sum using unrounded bounds is below .055311.
From now on fix a grid passing all six conditions,
including at differences the selector never uses.

## Every isolated threshold contributes

For a nonempty product of parity signs on a fixed
observation path take the largest \(d\) in the product.
If its multiplicity is odd, the [leading bit](prime_reflection.md)
already gives orthogonal rows on each extended
carry rectangle. Otherwise let \(E\) be the \(s\)
distinct slots at that length. Reindex the anchor
by one such slot as in the [pair proof](prime_reflection_pair.md),
obtaining independent words \(X,Y\) and relative
translations \(C_e',D_e'\), both zero at the
reference slot. Freeze the low-to-high carries
and extend the rectangle before choosing guards.

At a first differing low row bit \(i\), the leading
column bit cancels. At \(j=d-1-i\) the coefficient
of the next column bit in the row difference is
\[
 \bigoplus_{e\in E} b_i(X,C_e')\ \oplus\
 \bigoplus_{e\in E} b_j(Y,D_e')\ \oplus\ \eta ,
\]
where \(b_i(X,C)=[C]_i\oplus\mathrm{carry}_i(X,C)\)
and \(\eta\) is the parity of the multiplicity at
\(d-1\) in the product. This follows by summing
the [two-slot formula](prime_reflection_pair.md) over a
pairing of \(E\), adding the lower diagonal just once.
Equivalently apply the Boolean bit derivative to
each summand. All remaining dependence is on
strictly lower column bits.

At position \(i\) the low carry changes at a threshold
\(-C_e'/2^i\bmod1\) on the circle of low prefixes
\((X\bmod2^i)/2^i\). A threshold at zero represents
the wrap. Since \(s\) is even, the parity change at
the wrap is the multiplicity at zero modulo two.
Let \(k_i\) count thresholds of distance greater
than \(2^{-g}\) from every other threshold. By (1)
and (2),
\[
             \sum_{i\in I} k_i\ge Ns(1-(s-1)\alpha).
\]
Every isolated threshold borders a gap of length
at least \(2^{-g}\) on each side. Their parities
are opposite. Let \(u=g+4\). Every such gap contains
at least \(2^{u-g}-1=15\) complete half-open guard
bins of width \(2^{-u}\). A gap of either sign is
charged at most twice. Therefore **each** low parity
can be forced by at least \(15k_i/2\) complete bins,
independently of all bits below the guard.

Select the residue class of \(i\bmod(u+1)\) with
largest sum of \(k_i\). The \(u\) guard bits just
below each pivot and the pivot itself are disjoint
on each word, including after reflection. All
positions fit for every allowed \(d\). On the high
side at most \(s-1\) guard bins contain a threshold
in their interior because one shift is zero.
Expose the high guard. On success expose the low
guard and retain the pivot when the mixed coefficient
is forced to one. The probability is at least
\[
          (1-(s-1)2^{-u})\,15k_i\,2^{-u-1}.
\]
The decisions are independent over the selected
positions on the extended rectangle. Condition on
the guards and all nonretained bits. The remaining
rows are orthogonal by averaging the column partner
of their least differing pivot. Each retained pivot
therefore contributes a factor \(1/\sqrt2\) in the
separated correlation bound. Averaging the guard
decisions gives an exponent of at least
\[
 .422\,\frac{Ns(1-(s-1)\alpha)}{u+1}
                  (1-(s-1)2^{-u})\,15\,2^{-u-1}.             \tag{3}
\]
Indeed \((1-1/\sqrt2)/\log2>.422\). The replay checks
every even multiplicity through 1,024. The weakest
bound in the table exceeds 3,200 bits.

### Converting to prime incidence

For \(t\le1024\) queries the [pair calculation](prime_reflection_pair.md)
charges \(t+1\) carry intervals, \(2^{27}\) for
reindexing a general additive character, and \(3^t\)
for expanding the mixed binary indicators. At a
fixed transcript the relative nonempty contribution
at any additive frequency is bounded by
\(Q2^{27}(t+1)3^t2^{-3200}\). The empty term has
relative mass \(1\pm Q/2^n\) and nonconstant
frequency bound \(Qq/2^n\) for the sieve denominators
coprime to \(mQ\), now with \(m=SW,\ n=166096853\).
Use sieve exponents \(z=680,420\) respectively,
and total absolute nonconstant coefficient mass
times \(G\) below \(2^{2z+24}\). The relative
error is below \(2^{-100}\) after normalization.
The six-choice bound on good grids is
\(6(1+2^{-100})R_*/(z\log 2)\) with
\(R_*=12.59690,13.2\) respectively, since
\(12.59690\exp(512/(10\cdot1129))<13.2\).
Adding the sum of (2) proves the stated ceilings.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_reflection_runs.py
~~~

The [replay](prime_reflection_runs.py) checked the fair-run
recurrence on 1,344 words and 12 exact kernel
moments including repeats. Reducing the stride
changed ten constants. The three-direction rounded
panel with primes 11, 17, 23 and numerators 1, 2, 2
gave 3,780 exact dyadic tests including 1,020 close
positions. All 98,304 four-corner mixed derivatives
on 48 guard panels agreed, including an optional
adjacent length and signed shifts. Ignoring isolation
would fail the bin inequality on 33 panels.
The replay used .50 M4 CPU seconds, .60 wall
seconds and 50,348,032 bytes peak RSS.

A direct full-length scan of 1,024 scores compares
85,041,588,224 bit pairs before shift construction,
population counts, combining measurements, any
training, ranking and proof. The argument gives
all of this work away when bounding probability.
It uses neither a new prime sample nor a performance
measurement for an actual production search.
