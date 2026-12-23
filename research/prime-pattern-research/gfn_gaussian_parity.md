# Rational character constraints on sparse Gaussian screening

## Protocol before the all-order price test · December 21, 2026

The [independent image calculation](gfn_gaussian_smooth_gate.md#full-cost-comparison)
misses a deterministic parity relation. At every late
prime q condition on the actual Legendre symbols
\((p/q)\) of all odd rational primes involved. In the
group of order \(u=4k\) of m-th powers keep one split
generator uniform, with its conjugate independently
uniform in the parity class forced by the norm. Inert
generators have fixed parity and uniform higher lifts.
Keep \(1+i\) fixed, assume fresh choices across
rational primes and q, and condition on no other
relations. Check the character identities on actual
small positions and the joint image and survival laws
on small complete cyclic examples.

* Use the [36-bit leading inventory](gfn_gaussian_sparse.md)
  and the same J. Give every inert leader free screening,
  even beyond the explicit rows. Charge one powered
  projection in the split groups after a complete free
  B-smooth gate. Keep all g including orders above 512.
  Use the same 18 B and two product budgets. Check
  the .50 and .10 inventory gates with common deviation
  events at .49 and .09. Require the lower gate price
  to exceed 17,689 or 15,827 to reject the respective
  budget. Charge all previous retry, proof and replay
  costs in the price comparison.
* In each even divisor class \(2s\mid g\), group odd
  exponents modulo s, then require the odd squarefree
  kernel of the residual norm to agree. Independently
  recover the prime-researcher's proposed global
  multiplicity caps 131, 7, 5, 2, 2, 2, 2 for s=1
  through 7 and 6, 2, 2, 1, 1, 1, 1 in the tail.
  Check smaller local caps too. Bound the late marginal
  using the existing H. Test relative excess .00005 by
  summing the inverse squares at true q for k from 4,096
  through 131,071 and bounding the rest by an integral.
  Fall back to .000428 from all k if needed.
* Fresh sample of 8,192 late prime positions with
  replacement using the [same rejection scheme](gfn_gaussian_smooth_gate.md)
  with Python 3.12 Random(20261221603). Include all
  prime powers of the permitted base primes, recheck
  64 positions by full factorization. Use two-sided
  Dvoretzky–Kiefer–Wolfowitz with error 9/256 on
  each distinct penalty profile and B. Require total
  sampling risk below .0001. Delete the best 288
  observations when lower-bounding activation curves.
  Use an additional absolute activation error of
  \(10^{-6}\) over all true q for every subset of
  every row simultaneously, allowing strike-dependent
  selection of J. No stratification by g.
* Use a common quadratic deviation bound and the
  secant of the convex function \(n-vA_i(n)\) above
  the mean, where \(A_i\) is mean activation and v
  is a trial price per rank. Search over positive
  integer v no smaller than the required tail price,
  with quadratic penalties \(1/(2a)\) at a=10,14,
  18,22,26,32,40,50,64,80,100,150. Report the
  strongest certified floor on the tested grid only.
  Check rounding and the inequality on an exhaustive
  small inventory. Keep the [earlier model](gfn_gaussian_smooth_gate.md)
  as a control. No target tests or cloud resources.

## Additional test after seeing the first prices

The first run gave 17,563 gates at B=1,021 and .49,
just below one budget. All charged leaders in this
version split. Reprice using the input polytope on
those columns alone. Include methods that use free
tags as filters then compute higher literal character
powers with different orders, requiring the exponent
span of the computed keys to contain each passing row.
Test small mixed determinants independently. Also
allow cutting the powered exponent by a dyadic factor
and matching against every applicable root. Determine
how many root targets remain necessary at B=2, 31,
509 and 1,021 before the gate bound permits each price.
Check the root count by direct enumeration at small
prime positions. Cost no comparisons, table preparation
or repetition in this optimistic test. Check small
multirow activation prices against all possible surviving
and selected lists. Preserve the original floors as
a control.

## A model with the correct norm parities

In \(\mathbb F_q^\times\) the exponent parity of a
projected m-th power in its group of order \(u=4k\)
is exactly the quadratic character of its input. A split
rational prime p supplies two conjugate generators with
product p up to a unit, so their parity sum equals the
bit for \((p/q)\). Parametrize the pair by
\(x,e_p-x+2y\), with x uniform modulo u and y uniform
modulo \(u/2\). Use \(e_p+2y\) for an inert p. The bits
are fixed separately at each q. This preserves the
norm constraint even for p dividing k. Unspecified
higher character relations may still affect the real
screen. The [checks](gfn_gaussian_parity.py) verified
1,565 physical identities including 147 forced matches
when p divides k, 750 complete cyclic difference laws
and 928 two-projection comparisons.

Let \(\Delta\) be the odd cofactor exponent difference
of two labels in a group with a split leader. For a
smooth order \(g\mid u\) with \(4\mid g\), the index
of the random difference image in the cyclic group is
\[
 D=\gcd(g,\{\Delta_\pi-\Delta_{\bar\pi},
            2\Delta_{\bar\pi}\}_{\rm split},
            \{2\Delta_p\}_{\rm inert}).
\]
This follows by substitution of the pair parameters.
The two labels have joint match probability at most
\(D/g^2\), since their common leader is uniform in the
one charged projection and independent of the cofactors.
For odd \(t\mid g\), \(t\mid D\) requires divisibility
of all odd differences by t. For \(t=2s\mid g\), it
requires that s divide all differences and the two
quotients at every split pair agree in parity.

Remove the common odd residues modulo s as in the
[cofactor window](gfn_gaussian_sparse.md#bounding-character-coincidences).
In the remaining \((1+i)^e\zeta^s\), the last condition
is equality of the odd squarefree kernel of
\({\rm N}\zeta\). Inert factors contribute squares
and the ramified prime has been omitted. Group the
moving-window lattice counts by this kernel. For each
bucket it suffices to consider right endpoints equal
to an included size, since reducing the endpoint to
that size can only lower the left endpoint. The global
caps for \(t=2,4,\ldots,14\) were 131, 7, 5, 2, 2,
2, 2 and the tail caps 6, 2, 2, 1, 1, 1, 1. The
independent computation used \(\sum_{d\mid n}\chi_4(d)\)
for the number of unit orbits, dropping \(9\mid n\).
For t=3,5,7 use the previous caps 10, 2, 2, with
tail caps 3, 1, 1. No other divisors can group
distinct labels since \(5^8>199124\).

Write \(C_{t,i}\) for the local caps. For n selected
labels, Cauchy and the divisor sum of D imply
\[
 K_i(g)=g-1+\sum_{t\mid g,\ t>1}\varphi(t)(C_{t,i}-1),
 \qquad A_i(n)=E_q\frac{n}{n+K_i(g(q))}.
\]
Here omitted caps equal one. \(A_i\) is a concave
lower bound on mean activation of a split group.
Every selected label is tested in the same orientation
at every q where its tag matches.

## Survival with dependent orientations

Given the cofactors, each of the two strikes of a
label has probability \(1/u\). Their intersection
has conditional probability zero or \(2/u^2\).
Writing the marginal survival at q as
\(p_j=1-2/u+a_j/u^2\) with \(0\le a_j\le2\),
the [existing harmonic bound](gfn_gaussian_dependence.md#late-marginal)
implies total survival at most
\(\exp(-.8+2/(16\cdot4095))<.45\).

For two distinct labels a same-projection joint strike
has probability at most \(14/u^2\). Some odd exponent
difference has absolute value between one and seven,
and D divides twice this difference. Opposite-projection
joint strikes have probability at most \(2/u^2\)
by the leader's conditional parity law. Bonferroni
on four strikes gives joint survival at most
\(1-4/u+(a_1+a_2+32)/u^2\). Subtracting \(p_1p_2\)
bounds the excess by \((28+8/u)/u^2\). Relative to
\(p_1p_2\) it is at most \(28.008/u^2\) for \(u\ge16384\).
For the entire late range, summing over all k gives
relative excess below .000428. Using the 9,262 actual
prime positions for \(4096\le k<131072\), rounding
each inverse square up in units of \(10^{-18}\) and
adding \(1/(16\cdot131071)\) for the rest gives
\(\sum 1/u^2<.000001578348\). The product excess
is below .000044208. Use .00005.

There are 22,528 explicit inert-leader entries and
1,561 possible tail inert entries before late screening.
Grant these and the previous 266,237 free, for
\(F_0=290326\). For explicit split leaders use
\(T_i=.45c_i\), \(D_i=(X_i-T_i)_+\) and
\[
 E\sum_iD_i^2\le V=
 \sum_i[.2475c_i+.00005\cdot.45^2 c_i(c_i-1)]
 =957948.424542.
\]
The diagonal uses that \(p(1-p)\) increases through
.45. Markov gives a single event \(\sum_iD_i^2\le
V/\eta\) at failure probability at most \(\eta\).
This event can be used for all orders and dual choices.

## Common inventory across all positions

The 8,192 accepted k were distinct in 234,675 proposals.
The little-endian unsigned 64-bit SHA-256 was

~~~text
cf2c452e6dc449530d98c641e8df996c9b65d637621f7d730e46d757ac5b395a
~~~

All orders are retained. The first 64 complete spectra
agreed with direct factorization and prime stripping.
There were 57 different penalty profiles and 1,751
profile and count combinations. For each cutoff and
profile the empirical distribution function of K
exceeds the population function by at most 9/256
except on a simultaneous DKW event of probability
at most \(2\cdot18\cdot57\exp(-2\cdot288^2/8192)
<.000003294\). Delete the 288 smallest penalties,
assigning that mass to infinity. This gives lower
bounds \(L_i(x)\le A_i(x)\) for every x because the
integrand decreases with K. Integer division rounds
each summand and the final mean down to millionths.
At \(K\ge10^{10}\) even \(x=5101\) gives zero after
rounding. This truncation changes no stored score.

For each subset in each group use additive Hoeffding
across all Q prime positions. The [prime count lower
bound](gfn_gaussian_sparse.md#bounding-character-coincidences)
gives log risk at most
\(\log(18N)+5101\log 2-2Q/10^{12}<-5209.14\).
Any J-list uses at most J nonempty groups, so the
loss from expected activation to empirical rank
is at most 1.570382. This simultaneous event permits
selecting the list after the strikes, with their own
tags used in the calculation. The sum of the DKW,
harmonic, count and subset allowances is less than
.00000585, in addition to each separate \(\eta\).

For a trial price v labels per rank let
\(f_i(n)=n-v A_i(n)\), a convex function with
\(f_i(0)=0\). Use upper endpoints
\(z=T_i-vL_i(T_i),\ w=c_i-vL_i(c_i)\).
On \([0,T_i]\) the maximum is at most \(\max(0,z)\).
On \([T_i,c_i]\) use the secant with these upper
endpoints. Let \(\beta\) be the positive part of its
slope rounded up to thousandths. Since \(n\le X_i\),
\[
 f_i(n)\le P_i + D_i^2/(2a),\qquad
 P_i=\max(0,\min(w,z+a\beta^2/2)).
\]
Indeed \(\beta D_i\le a\beta^2/2+D_i^2/(2a)\)
and convexity over the whole interval also gives
\(f_i(n)\le\max(0,w)\). For every split tail row
use the common cap 53, the worst tail penalties and
\(v\ge53/L_{\rm tail}(53)\), making its liability
zero. Starting at the ceiling of that price, increment
v by \(\max(1,\lfloor v/32\rfloor)\) until reaching
at least 5,000. For every tested v and a,
\[
 \overline r\ge
 \frac{J-F_0-\sum_i P_i-V/(2a\eta)}{v}-J\,10^{-6}.
\]
Take the largest bound. This optimization needs no
additional sampling debit. The code checked 17,250
scalar inequalities and all 9,450 small panel cases
including the surviving and selected counts.

## Mixed orders and shortened powers

Every leading column charged here is split. Project
the [input polytope](gfn_gaussian_linear.md#bound-for-the-original-axes-and-norms)
onto precisely these columns. Its normalized volume
is at most \(32^r(3/2)^{r/2}\) for r active groups.
The triangular minor guarantees rank r even if the
paid axis powers use rows different from the labels,
provided those rows span the projected labels. Each
literal character of order \(t\mid u\) has exponent
\(m(u/t)\). An independent set of r such output rows
has determinant magnitude at least \(m^r\) after
including their scalar multipliers, since the unscaled
integer minor has magnitude at least one. The mixed
volume argument gives at least
\[
 (17-\tfrac12\log_2(3/2))r\ge16.707r
\]
nonlinear gates even for different t. This replaces
the earlier general concession of .707 times 589.
Free tags here decide which computations to perform.
The argument needs generic symbolic identities on
the original inputs. Free high-degree formal input
powers or purely finite-field shortcuts would require
a different proof.

For a common exponent cut by \(2^b\) the bound
becomes \((16.707-b)r\), even allowing different
multiples of that shortened exponent. The m solutions
of \(x^m=-j\) exist since \(4m\mid q-1\). They form
a coset of the m-th roots of unity, so at exponent
e the number of image targets is \(m/\gcd(m,e)\).
This equals \(2^b\) at \(e=m/2^b\), with exact
membership by testing against those targets. These
counts concern full root-set matching with a common
cut. They count possible values before exploiting
any special input restrictions. The controls checked
1,984 mixed determinants and 544 finite-field
target sets, testing all inputs at dyadic cuts.

## Prices and boundaries

| B | Mean rank at .49 | First gate floor at .49 | Split floor at .49 / .09 | Minimum root targets at .49, earlier / slower |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 3,176.120340 | 52,647 | 53,063 / 42,276 | 4,096 / 4,096 |
| 3 | 2,880.595332 | 47,709 | 48,126 / 38,955 | 2,048 / 4,096 |
| 5 | 2,664.483078 | 44,099 | 44,515 / 36,309 | 2,048 / 2,048 |
| 7 | 2,503.646434 | 41,411 | 41,828 / 34,323 | 1,024 / 2,048 |
| 11 | 2,381.002907 | 39,362 | 39,779 / 32,759 | 1,024 / 2,048 |
| 13 | 2,275.972157 | 37,608 | 38,024 / 31,408 | 512 / 1,024 |
| 17 | 2,190.001338 | 36,171 | 36,588 / 30,290 | 512 / 1,024 |
| 23 | 2,052.082090 | 33,867 | 34,284 / 28,468 | 512 / 512 |
| 31 | 1,951.895784 | 32,193 | 32,610 / 27,145 | 256 / 512 |
| 47 | 1,809.798705 | 29,819 | 30,236 / 25,242 | 128 / 256 |
| 61 | 1,736.196514 | 28,590 | 29,006 / 24,248 | 128 / 256 |
| 97 | 1,600.337544 | 26,320 | 26,736 / 22,403 | 64 / 128 |
| 127 | 1,518.199282 | 24,948 | 25,364 / 21,282 | 64 / 128 |
| 251 | 1,343.889645 | 22,035 | 22,452 / 18,887 | 16 / 32 |
| 509 | 1,198.741808 | 19,610 | 20,027 / 16,873 | 4 / 16 |
| 1,021 | 1,076.180756 | 17,563 | 17,979 / 15,162 | 2 / 8 |
| 4,093 | 872.960425 | 14,168 | 14,584 / 12,323 | 1 / 1 |
| 65,521 | 622.412243 | 9,982 | 10,398 / 8,814 | 1 / 1 |

For the four reviewed B of 2, 509, 1,021 and 4,093
the best tested v at .49 was 134, 440, 480 and 604,
all at a=26 except the first at 22. An independent
prime-researcher regenerated the sample, computed
the smooth part by gcd with a product of prime powers
and recovered tail scores .732604, .192631, .171659,
.137323. The agent checked both gate conversions from
the supplied ranks and reviewed the secant and rounding.
The entire dual sum has one implementation.

Under this model the .50 inventory gate excludes both
prices through B=1,021 on the grid. At .10 the two
cutoffs are 251 / 509. The [transferred total prices](gfn_gaussian_pivots.md#inverse-price-test)
for .50 inventory include proof, retries and independent
verification. The transfer is proportional to mean
nonlinear work and omits the cost of obtaining tags.

| B | T4-years, earlier / slower | Extra cost | Speedup |
| ---: | ---: | ---: | ---: |
| 2 | 117,571.124 / 131,400.015 | 4.643821% / 4.361947% | .955623× / .958204× |
| 31 | 114,554.478 / 128,383.370 | 1.958865% / 1.966034% | .980788× / .980719× |
| 509 | 112,698.592 / 126,527.483 | .307038% / .492031% | .996939× / .995104× |
| 1,021 | 112,396.529 / 126,225.420 | .038188% / .252124% | .999618× / .997485× |

At B=1,021, changing the transferred gate time by
1.618020% / 11.971111% could exhaust this margin.
The bounds leave larger cutoffs open. No model of
prime yield or implementation price has been validated
for those cutoffs.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_parity.py
~~~

The complete census and all-order prices took 6.73
M4 CPU / 7.50 wall seconds. The additional checks
and repricing of the saved 36 rank values took .36
CPU / .42 wall seconds. Peak RSS 194,134,016 bytes.
Independent kernel and sample checks used 1.20 CPU /
1.45 wall seconds combined, peak 32,358,400 bytes.
No GPU, cloud work or full primality tests.
