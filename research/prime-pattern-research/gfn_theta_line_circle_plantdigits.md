# Fragmented choices of individual bits on a real norm line

## Protocol before the arithmetic replay · December 21, 2026

On any [eligible affine line](gfn_theta_line_circle_plantlines.md)
take a complete H-bit block of consecutive indices with
\(H\ge5600000\). Give the selector every label when it
chooses the line and a score. Test two classes of laws
before screening.

* Fix arbitrary bits with no two consecutive positions
  fixed, and draw the rest independently and fairly.
  Include mixtures, in particular any weighting of
  the 2,800,000 even-position bits at the lower limit.
* Allow any nonnegative density of mean one whose
  Walsh coefficients have absolute sum at most
  \(2^{240}\). Include any rule on 240 arbitrary bit
  parities and their mixtures.

Test whether all nonconstant Fourier coefficients
at odd denominators through \(2^{1400}\) fall below
\(2^{-1454}\). Try a Selberg square through \(2^{700}\)
and the same primitive denominator as on an affine
line. Allow any \(2^{80}\) extra screen primes,
including partial split lines and arbitrarily large
primes. Predict a prime fraction below .079 before
extra screens and below .283 after, even with free
common-content rejection. This would exclude 50%
in two fresh attempts at the generic proof tariff.

Check short phase blocks exhaustively, require failures
upon dropping the gap restriction or allowing even
denominators, and compare explicit weighted prime
labels to the finite square on small lines. Use a
shift-three wheel first. Hold out shift four with
more bits, including screens and common content.
Compare each score on identical levels and screens,
and reject a universal inequality on a single
counterexample. Use one low-priority M4 thread,
target below one CPU second. No fitting, GPU, cloud
or physical prime tests.

### Contiguous parity groups after the first replay

The first tests passed with a prime ceiling below .282328
after extra screens. Test a second extraction of structure.
Give the selector all parity outcomes on an arbitrary
partition of the bit string into at most 3,900 consecutive
nonempty groups. Try the same ceiling even for the most
uneven partition. For four equal 1,400,000-bit groups
try a prime fraction below .0004 after the same extra
screens. Use the exact telescoping product on a cosine
run and a two-step maximum on a sine run. Check all
partitions of the small words, prescribed signs, and
odd denominators. Require an explicit counterexample
to treating a short group as uniformly distributed
modulo a large odd prime. No additional physical inputs.

## Bound on prime yield

Take any eligible rank and affine row of the
[112M-shift progression](gfn_theta_line_circle_plant.md#generating-the-point-first).
A complete row here means an integer progression
\((x_j,y_j)=(a,b)+j(c,d)\) with nonzero step,
\(0\le j<2^H,\ H\ge5600000\), all points in the
real cone and all norms among the prescribed levels.
Each prime has one point. Shorter rows are outside
the claim. The level population is \(2^{23}W\)
distinct integers with zero prior exclusions and
wheel through \(Y=2^{25}\).

There is room for these blocks. At a rank choose a
[local pair](gfn_theta_line_circle_plant.md#local-pairs-with-no-missing-branches)
modulo its step L, and lift y to \([1,L]\). Here
\(L<2^{160403000}\), so the entire horizontal
interval from \(\sqrt{N_0+2y^2}\) to
\(\sqrt{N_{W-1}+2y^2}\) lies in the strict cone.
Its width divided by L exceeds
\((W-1)/(4X)>2^{5693438}\), with
\(W>2^{171789859},\ X=2^{166096418}\).

Within the line weight j by either protocol rule,
or by an arbitrary nonnegative function of the
parities of at most 3,900 disjoint consecutive
intervals partitioning the H bits. Normalize to
total probability one before screening. Draw from
the conditional law on the survivors. Common-content
rejection and either or both norm-zero lines at each
of the additional primes are free. All choices
are fixed for each fresh conditional draw. They
may depend on all labels and earlier failures.

| Scores | Extra primes | Prime probability below | Necessary draws at 50% | T4-years at generic tariff |
| --- | ---: | ---: | ---: | ---: |
| No adjacent fixed bits, or Walsh sum through \(2^{240}\) | 0 | .078763 | 9 | 2.547353 |
| Same | \(2^{80}\) | .282328 | 3 | 1.142144 |
| 3,900 arbitrary parity intervals | \(2^{80}\) | .277579 | 3 | 1.142144 |
| 1,000 arbitrary parity intervals | \(2^{80}\) | .071204 | 10 | 2.781554 |
| 240 arbitrary parity intervals | \(2^{80}\) | .017359 | 40 | 9.807597 |
| Four arbitrary parity intervals | \(2^{80}\) | .000661 | 1,050 | 246.351025 |
| Four equal 1,400,000-bit intervals | \(2^{80}\) | .000396105 | 1,750 | 410.292014 |
| Same equal intervals | 0 | .000110505 | 6,273 | 1,469.585009 |

For a ceiling p the conditional failure probability
over r fresh attempts is at least \((1-p)^r\) by
induction. The first two two-draw ceilings are
.151323 and .484946. Use the unrounded bounds in
the [checker](gfn_theta_line_circle_plantdigits.py)
to price the necessary attempts, 75 reserve days
and one independent replay at 7,390,834.534344016
seconds per full test. The tariff uses the
[base-three certificate with discriminator](gfn_theta_line_linear.md#certificate).
These necessary costs give away all input generation,
choice of features, fitting, inference, screening
and restarts. They assume no prime density model.

## Phase estimates for masks and arbitrary parities

For any odd \(1<m\le2^{1400}\) and \(0<a<m\)
bound \(\left|\mathbb E e^{2\pi iaj/m}\right|\)
under the law before screening. Divide the digits
into 3,988 disjoint windows of 1,404 consecutive
bits and ignore the remaining digits in product
upper bounds. Every nonzero dyadic multiple of
\(a/m\) has distance at least \(2^{-1400}\) from
the integers. This uses odd m even when the
fraction is unreduced.

**Fixed digits.** At free position i the absolute
factor is \(\cos(\pi u_i)\), with
\(u_i=\|2^ia/m\|\) denoting distance to the nearest
integer. At a fixed digit it is one. For free
positions separated by \(g\in\{1,2\}\), if both
distances are below \(1/5\), then the second equals
\(2^g\) times the first. Indeed the unreduced
distance is below \(4/5\), precluding a wrap to
distance below \(1/5\). In each window the first
free position is at local offset zero or one.
There is a free position by offset 1,401 where
the distance reaches \(1/5\), since otherwise
the last free position at or before that offset
has distance at least \(2^{-1400}2^{1399}=1/2\).
There is a further free position in the window.

If that first large distance reaches .22, its
cosine is below .771. Otherwise the next free
distance is at least .12, and the pair contributes
at most \(\cos(.2\pi)\cos(.12\pi)<.771\).
Thus each window costs more than .37 bits of
attenuation. A mixture preserves the bound. For
example any weighting on all even bit positions
alone is a mixture of alternating masks, however
fragmented the corresponding sets of indices.

**Walsh scores.** Write \(F(j)=2^H\Pr(j)\) and
\[
 F(j)=\sum_S c_S(-1)^{\sum_{i\in S}j_i},\qquad
 c_S=2^{-H}\sum_j F(j)(-1)^{\sum_{i\in S}j_i}.
\]
A score on at most 240 arbitrary parities has
support in their binary span, hence at most
\(2^{240}\) coefficients. Each has magnitude
at most one. The argument only needs the sum
of absolute coefficients to be at most \(2^{240}\).

For a single Walsh term the factor at i is
either the absolute cosine or absolute sine of
\(\pi 2^ia/m\). Both are bounded by
\(f(v_i)=\cos(\pi v_i/2)\), where
\(v_i=\|2^{i+1}a/m\|\). Starting at local offset
one, successive distances below \(1/3\) must
double. Consequently some interior position has
\(v_i\ge1/3\), with predecessor and successor
in the same window. Its predecessor is at least
\(1/6\), and its successor is \(1-2v_i\). The
three factors together are at most
\[
 \cos(\pi/12)\cos(\pi v_i/2)\sin(\pi v_i)
 \le \cos(\pi/12)\frac4{3\sqrt3}<2^{-17/40}.
\]
For the maximum use \(2t(1-t^2)\) at
\(t=\sin(\pi v_i/2)\). Both protocol classes
therefore have phase magnitudes below \(2^{-1454}\)
since
\[
 .37\cdot3988>1454,\qquad
 (17/40)\cdot3988-240>1454 .
\]
By Fourier inversion the probability of each
residue modulo m differs from \(1/m\) by less
than the same amount.

## Many contiguous parity groups

For k intervals condition on all their parity
values. The digits in distinct groups then follow
independent uniform laws subject to the parities.
Any score of the parity vector is a mixture of
such laws. For a group of length L beginning at i
write \(t=2^ia/m\). At \(m\le2^{2z}\) the phase
magnitude of a prescribed parity group is bounded by
\[
 \prod_{r=0}^{L-1}|\cos(\pi2^rt)|
   +\prod_{r=0}^{L-1}|\sin(\pi2^rt)|
 \ \le\ 2^{2z-L-1}+2^{-3\lfloor L/2\rfloor/8}.
\]
Expanding the parity indicator gives the two
products. The cosine product telescopes to
\(|\sin(\pi2^Lt)|/(2^L|\sin(\pi t)|)\). The
denominator uses \(|\sin(\pi t)|\ge2/m\).
Each disjoint sine pair is at most
\(4/(3\sqrt3)<2^{-3/8}\).

The group contributes at most
\(2^{-3(L-2z-8)/16}\). For \(L\le2z+8\) use the
bound one. Otherwise each displayed summand is
at most half this last bound. Set
\[
 z=\left\lfloor
 \frac{3(5600000-8k)-1280}{6k+32}\right\rfloor .
\]
For \(1\le k\le3900\) this is between 712 and
442,070. Over the whole word the attenuation is
at least \(3(H-k(2z+8))/16\ge2z+80\) bits.
For four equal groups of 1,400,000 bits instead
take \(z=500000\). Directly the loss exceeds
262,499 bits per group, again clearing \(2z+80\).
This proof covers every irregular partition in
the indicated range, including singleton groups.

## Weighted square on the original indices

Use \(D=2^z\), with \(z=700\) for the first two
protocol classes and the values above for contiguous
parity groups. The [line calculation](gfn_theta_line_circle_plantlines.md#missing-roots-and-common-content-share-a-budget)
disposes of radial lines and fixed divisors. For
the remaining lines, a split prime above Y has
\(r_p\) distinct roots in j, at most two. Write
\(B=\prod_p(1-1/p)^{b_p}>.6\) with \(b_p=1\)
when both coordinates vanish at one common residue
and zero otherwise. The same calculation bounds
the number of such primes by \(2^{24}\) and their
reciprocal sum by .4.

For squarefree d built from split primes above Y
with \(r_p>0\), put
\[
  g(d)=\prod_{p\mid d}r_p/p,\quad
  h(d)=\prod_{p\mid d}r_p/(p-r_p),\quad
  G=\sum_{d\le D}^{*}h(d),\quad
  \lambda_d=\frac{\mu(d)}{Gg(d)}
                   \sum_{\substack{e\le D\\d\mid e}}^{*}h(e).
\]
All starred sums have that same support, including
one. Here \(\mu(d)\) is the Möbius function.
The [harmonic and missing-root bounds](gfn_theta_line_circle_plantlines.md#large-sieve-over-the-parameter)
give \(GB>.0224\cdot.808\cdot.99998(z+1.5)\),
even before a further empirical conditioning loss.
The denominator argument uses \(\log D\) and any
\(z\ge188\). Every D used here is below all levels.

We have \(\lambda_1=1,\ |\lambda_d|\le1\).
For each \(e=dk\) use all \(d'k\) with \(d'\mid d\)
in G. Their h masses sum to \(h(e)/g(d)\), and
these families are disjoint across k. Under the
ideal period law,
\[
 \sum_{d,e}^{*}\lambda_d\lambda_e g([d,e])
 =\sum_f^*\frac1{h(f)}
      \left(\sum_{f\mid d}^{*}\lambda_d g(d)\right)^2
 =1/G .
\]
Indeed \(1/g((d,e))=\sum_{f\mid(d,e)}1/h(f)\),
and Möbius inversion gives the inner sum
\(\mu(f)h(f)/G\). All support indices are at most D.

The square of the sum of the \(\lambda_d\) over
d dividing the norm majorizes its prime indicator.
The lcm in a cross term has at most
\(2^{\omega(d)}2^{\omega(e)}\) root residues.
With \(\epsilon\) the preceding residue error through
\(D^2\), the difference between the actual square
mean and its ideal period mean is at most
\[
 \epsilon\left(\sum_{d\le D}2^{\omega(d)}\right)^2
 \le\epsilon D^2(1+\log D)^2 <2^{-36}.
\]
Use \(2^{\omega(d)}\le\tau(d)\) and sum over
divisors. At \(z=700\) take \(\epsilon=2^{-1454}\)
and \(1+\log D<2^9\). In the other cases take
\(\epsilon=2^{-2z-80}\) and \(1+\log D<2^{19}\).
Thus the prime mass in the original weighted draw
is at most \(1/G+2^{-36}\).

## The screened denominator

The residue error applies simultaneously to all
odd moduli through \(2^{1400}\). Larger primes
need an atom bound. At a prime above \(2^l\),
fix the bits outside any l consecutive positions.
One residue can then capture at most one setting
of those l bits, since its affine stride is a
unit modulo the prime.

For a fixed mask take \(l=150\) or 196 to get
probability at most \(2^{-75}\) or \(2^{-98}\).
For a Walsh score \(F(j)\le2^{240}\). Above
\(2^{360}\) use a 360-bit window under uniform
bits and then multiply by the density bound to
get \(2^{-120}\). For parity groups there is a
360-bit window within one group, as the number
of disjoint such windows exceeds the number
of boundaries. Given all group parities and all
outside bits it retains 359 fair bits. Between
the relevant cutoff and \(2^{360}\) use the
Fourier error for the last two classes. This
proves the same \(2^{-75}\) and \(2^{-98}\) upper
bounds for all classes.

* Without an extra screen, first truncate common
  primes at \(2^{150}\). Through order nine,
  intersections have modulus at most \(2^{1350}\).
  The total error is at most \(2^{216-1454}\).
  The larger primes cost at most \(2^{24-75}\).
  Bonferroni leaves at least
  \(B-.4^{10}/10!-2^{-100}-2^{-51}>.999999999 B\).
* With up to \(2^{80}\) additional primes, combine
  common residues and all extra roots before sieving.
  The [screen estimate](gfn_theta_line_circle_plantlines.md#uniform-bound-after-all-those-screens)
  bounds the sum of forbidden fractions by
  \(.4+\log(88/25)+.0082<1.67\), and period
  survival from below by \(B(25/88)e^{-.0082}\).
  Through order seven on primes up to \(2^{196}\)
  the modulus is at most \(2^{1372}\). Fewer than
  \(2^{7\cdot82}\) residue terms occur, giving error
  below \(2^{-100}\). Larger primes cost at most
  \(2^{82-98}=2^{-16}\). Thus actual survival exceeds
  \[
   B(25/88)e^{-.0082}-1.67^8/8!-2^{-100}-2^{-16}
       >.982 B(25/88).
  \]
  This bound allows selecting just one split line.
  The numerator can only decrease if the menu
  accidentally also removes a prime.

Divide the unscreened prime upper bound by the
applicable survival lower bound. For
\(s=.999999999\) or \(s=.982(25/88)\) respectively
this yields the ceiling
\[
  \frac{1}{s}\left(
   \frac{1}{.0224\cdot.808\cdot.99998(z+1.5)}
                     +\frac{5}{3}2^{-36}\right).
\]
All arguments concern a draw under the stated
law after conditioning on the screens. Scoring
with additional information inside a parity class
or with correlated unknown bits needs its own
phase or distribution estimate.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantdigits.py
~~~

The [checker](gfn_theta_line_circle_plantdigits.py)
uses rational inequalities for the window constants.
The cosine bounds use the degree-four Taylor upper
bound at the lower angle from \(\pi>3.14159\).
Short windows covered 21,360 mask products and
122,880 Walsh products. Their maximum absolute
values were .654284 and .579772 rounded up.
On five- and seven-bit strings 11,340 literal
parity-group Fourier averages agreed with the
product identities through \(10^{-12}\). All 3,900
irregular-group exponents cleared the error margin.
At denominator 15, keeping only positions 0, 4
and 8 free gives \(\cos^3(\pi/15)>.771\).
At denominator two fixing the lowest bit can give
one. Specifying every singleton parity can also
give one at any odd modulus.

The finite labels used trial division on
\((48031+48j,14)\) for eight bits and
\((76853+480j,22)\) for nine bits, with respective
norm residues 41 and 401. Compare uniform weight,
fixing the even positions to zero, and the weight
\({\bf1}_{\mathrm{even\ total\ parity}}(1+2e)\)
where e is the parity on the even positions.
Each row uses primitive points and primes
7, 13, 17, 23 and 29. Entries count weight.

| Step | Law | Input | Surviving | Prime |
| --- | --- | ---: | ---: | ---: |
| 48 | Uniform | 256 | 176 | 42 |
| 48 | Fixed even bits | 16 | 12 | 1 |
| 48 | Two parities | 256 | 176 | 44 |
| 480 | Uniform | 512 | 265 | 66 |
| 480 | Fixed even bits | 16 | 4 | 2 |
| 480 | Two parities | 512 | 270 | 83 |

The two small ranges are disjoint and much shorter
than the theorem requires. They test arithmetic.
The four surviving fixed-mask slots at step 480
do not support a scaling claim. A finite Walsh
transform and explicit Fourier sums agreed in each
row. Squaring on the levels and expanding over
103 moduli per row agreed exactly at \(D=119\),
including the complete-period main term \(1/G\).

The parity M4 replay took .25 CPU / .27 elapsed
seconds, peak 23,756,800 bytes. Including the
first pass, .46 CPU / .50 elapsed seconds. No
physical labels, training, cloud or GPU. The
[matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
still costs 112,704.968230 / 113,828.111210
modeled T4-years. No measured savings, 0% and
1.0000×. The next test uses exact Hamming weights,
where parity conditioning alone loses information.

## Exact Hamming counts after the parity replay

The parity result leaves the exact Hamming count
available to a predictor. Before testing this case,
allow any weighting on counts between .35H and .65H.
Also allow arbitrary weights on the joint counts of
up to ten consecutive groups partitioning the word
when each count is between .45 and .55 of its own
group length. Include the identical post-screens.
Try to retain the .282328 upper bound by extracting
the exact count with an auxiliary Fourier variable
and centering a Bernoulli law at the chosen count.
Test the pairwise contraction at nonzero auxiliary
phases, central count probabilities and direct
weighted prime and square means. Require a failure
at a degenerate count. Use both small levels above
as arithmetic checks and hold out a fresh word
length in the count identity. Allow half a second
of additional CPU time.

### A separated pair survives the count constraint

Both exact-count protocols give prime probability
below .078763 without extras and below .282328
with up to \(2^{80}\) extra primes. The probability
of success in two fresh draws after screening stays
below .484946. The argument again yields the
[phase and atom bounds used for the sieve](gfn_theta_line_circle_plantdigits.md#the-screened-denominator).

Condition on one allowed vector of counts.
On a group of length L and chosen count k start
with independent Bernoulli digits of bias
\(\rho=k/L\). Conditional on count k the law is
uniform on this group of words. The probability
of count k is at least
\[
 \frac{3}{4(2\sqrt L+1)}>2^{-16}.
\]
Indeed k is a mode by the ratio of consecutive
binomial masses. The variance is at most \(L/4\),
so Chebyshev places at least \(3/4\) of the mass
within \(\sqrt L\) of the mean. Here \(L\le H<2^{28}\)
because the nonconstant coordinate has \(2^H\)
distinct values below \(2X\).

To extract count k, introduce a unit-modulus phase
\(\exp(2\pi i\alpha)\) at every digit in this group.
Integrate in \(\alpha\) after multiplying by
\(\exp(-2\pi i k\alpha)\) and divide by the count
probability. Before extraction the phase factor at
position j is
\[
 1-\rho+\rho\exp(2\pi i(\alpha+2^ja/m)).
\]
For each full window of 1,404 bits inside one group,
two consecutive phases have circular separation
\(u=\|2^ja/m\|\ge 1/3\). This follows from the
doubling argument above for any odd \(m\le2^{1400}\)
and any nonzero numerator below m. The product
of their magnitudes is at most the mean of the
two squared magnitudes, hence at most
\[
 1-2\rho(1-\rho)(1-\cos(\pi u))
              \le 1-\rho(1-\rho).
\]
The inequality holds for every auxiliary phase.
For one group the complete conditional phase
magnitude is at most \(2^{16}\cdot.7725^{3988}\).
For at most ten groups at most nine windows cross
a boundary. The corresponding bound is
\(2^{160}\cdot.7525^{3979}\). Each is below
\(2^{-1454}\) by integer comparison.

For a prime above \(2^{1000}\), under the independent
tilted law fix everything outside a 1,000-bit
window. At most one assignment of the window hits
the specified residue. It has probability at most
\(.65^{1000}\). Conditioning on the counts costs
at most \(2^{160}\) overall, leaving probability
below \(2^{-400}\). For smaller primes use the
phase bound. Both the one-residue and phase
estimates pass to arbitrary mixtures of the allowed
count vectors and choices of intervals.

The extended replay checked 660 count identities
using 6-, 8- and 11-bit words and every nonzero
numerator at odd moduli 3 through 11. Direct sums
and Fourier extraction over \(L+1\) auxiliary
phases agreed to \(10^{-12}\). All 25,424 separated
pairs respected the contraction. At count zero
the magnitude is one. Selecting exactly four ones
on each of the original eight- and nine-bit
controls left 49 of 70 and 62 of 126 points under
the same screens, carrying 12 and 18 prime labels.
The 206 additional expanded square terms agreed
with literal squaring. The replay took .29 CPU /
.32 elapsed seconds, peak 24,510,464 bytes.
All three runs together cost .75 CPU / .82 elapsed.
Highly unbalanced counts and overlapping groups
require new estimates.
