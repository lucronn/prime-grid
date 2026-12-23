# Rational projections of the exact real cone

## Protocol before the replay · December 21, 2026

Use the [real quadratic representation](gfn_theta_line_circle_section.md#three-equal-signed-counts)
on every rank of the [112-million-bit shift](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Put \(N=x^2-2y^2,\ 0<2y<x\), and project along
Farey approximants \(c/a\) of order B to \(2y/x\).
Predict that the integer \(u=ax-cy\) belongs to an
interval of length \(X/(aB^2)\) above
\(\sqrt{(2a^2-c^2)N/2}\) for \(X\ge\sqrt N\).
Assign shared boundaries unambiguously. Apply a
sorted list of residues of u allowing an integer second
coordinate modulo the same odd product P, reusing
the list across ranks. Charge list preparation, queries,
all hits, exact recovery, failed directions and memory.

Use \(B=2^{54677610}\) in the physical test. Bound
the expected number of hits over the specified starts
by a second derivative estimate and the sum of local
densities over directions, including every prime at
which the discriminant vanishes. Target fewer than
\(2^{109355250}\) leading operations for the whole
panel in a random-access model with polynomial
bit cost per indexed operation. Compare under identical
sieving and signs with the [shared affine calculation](gfn_theta_line_circle_section.md#price-over-the-actual-starts).
No clock credit for object counts.

Exhaust all fractions at small B and compare with a
literal partition of rational slopes. Include both
mediant ties and both ends of the cone. Check local
projected densities on complete finite fields, including
a singular split prime and an inert prime whose count
exceeds \((p+1)/2\). Compare successor lists with
literal scans across signed endpoints and complete
periods. Test all small signed norm hits against direct
integer enumeration, and an independent positive
definite representation. Shift the inputs through
larger progressions as transfer controls. Drop the tie
convention, a sign and the interval enlargement to
seek failures. Reject any identity on one discrepancy.
Check the derivative exponents with integers. Use one
low-priority local thread and target under a CPU second,
with no physical labels, fitted rates, cloud or GPU.

## A shared list of short projections

Put \(s=112000000,\ Y=2^{25},\
P=\prod_{5\le p\le Y}p,\ H=2^sPw\) with p prime.
Use \(w=w_0+6j\) over the [original interval](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
of \(W>2^{171700000}\) starts, \(k=1+3i\) for
\(0\le i<n=2^{23}\) and \(N=1+Hk\). These nW
distinct integers have no factors through Y.
Use the [primorial widths](quadratic_heath.md#full-target-size-preparation)
\[
  2^{48402916}<P<2^{48402919},\qquad
  m=\pi(Y)-2=2063687,\qquad
  2^{332192808}<N<2^{332192835}.
\]
Set \(X=2^{166096418}>\sqrt N,\ B=2^{54677610}\).

For the [exact signed answer](gfn_theta_line_circle_section.md#three-equal-signed-counts)
sum \(\chi_4(x)(-1)^{y/2}\) at integer points
\[
           x^2-2y^2=N,\qquad 0<2y<x.
\]
Here y is twice the b of the real norm. Every solution
has odd x and even y since \(N=1\bmod8\).
The x coordinate satisfies \(x^2<2N\).

For the slope \(t=2y/x\) take the Farey fractions of
order B between zero and one. Split each adjacent gap
at the mediant. Give a tie to the smaller fraction.
For neighboring \(c/a<d/b\), the determinant
\(ad-bc=1\) and \(a+b>B\). On the part assigned to
\(c/a\), the value \(at-c\) is at most \(1/(a+b)\).
The other side obeys the corresponding bound. Thus
each true point uses exactly one primitive direction
\(0\le c\le a\le B\), with \(|at-c|\le1/B\).

The assignment works with the directions in any order.
At an interior fraction the left neighbor denominator
is the largest positive integer at most B congruent to
\(c^{-1}\bmod a\), the right one uses \(-c^{-1}\).
The determinant equations recover the numerators.
Indeed any fraction between a determinant-one pair
has denominator at least the sum of their denominators.
Handle \(0/1,1/1\) using neighbors \(1/B,(B-1)/B\).

In the chosen direction put
\[
 u=ax-cy,\quad v=2ay-cx,\quad \Delta=2a^2-c^2,
       \qquad L=\sqrt{\Delta N/2}.
\]
Then \(u>0,\ |v|\le x/B,\ \Delta\ge a^2\) and
\[
  2u^2-v^2=\Delta N,\qquad
  0\le u-L=\frac{v^2}{2(u+L)}
       \le\frac{\sqrt N}{\sqrt2 aB^2}
       \le\frac{X}{aB^2}.
\]
Use the entire closed interval \([L,L+X/(aB^2)]\).
Its integer endpoints use two integer square roots,
scaling by \((aB^2)^2\) before the second root.
A rational lower bound in place of a rounded-up L
can include a negative radicand.

At each returned u test \(2u^2-\Delta N\) for an
integer square. Try **both signs** of v, using zero
once. Recover
\[
             x=(2au+cv)/\Delta,\qquad
             y=(cu+av)/\Delta.
\]
Check integrality, the cone, ownership and the
original equality. This tests an entire level with
one square and at most two linear inversions per
returned u. It permits composite and imprimitive
norms. The whole signed vector and hence every
binary mask use this single traversal.

### Preparation and memory

For each \(d\bmod P\) form the sorted list
\[
 \mathcal L_d=\{0\le u<P: 2u^2-d
            \text{ is square modulo every }p\mid P\}.
\]
Include zero as a square. Since \(N=1\bmod P\),
the list for \(d=\Delta\bmod P\) works for every
rank and w. Binary search the two ends, outputting
each covered full period as well. For an empty
list return immediately. Each search costs polynomial
work in the input length plus polynomial work per hit.

Build just one list at a time by scanning P residues.
For each p first group local pairs \(a,c\bmod p\)
by \(2a^2-c^2\bmod p\). While holding the list at d,
take the Cartesian product of the corresponding local
groups, merging both coordinates by CRT. A zero local
group size can be detected before multiplying. Across
all d each direction residue pair modulo P is generated
exactly once. Then enumerate both lifts in the square
\(1\le a\le B,\ 0\le c\le B\) by step P. Discard
\(c>a\) and nonprimitive pairs before endpoint work.
Only \(P^2\) trials for the lists and \(P^2\) CRT pairs
are needed. Since \(B>P\), prefix work for the lifts
is bounded by a constant times \(B^2\). The workspace
is \(O(P)\) indexed words plus polynomial workspace,
with polynomial bit cost per operation in an ideal
random-access model. Even a single list at \(d=0\)
contains at least \(\prod_{p\mid P,\, (2/p)=1}p\)
entries because inert primes require just \(u=0\).
The indexed memory assumption is consequential.

## Counting short intervals over the actual starts

The intervals can be shorter than P. Counting complete
periods only would leave the cost of the two edge pieces
uncontrolled. At fixed rank and direction use the phase
\[
 f(j)=\sqrt{\Delta N(j)/2}/P,\qquad
 |f''(j)|=9\sqrt{\Delta/2}\,k^2\,2^{2s}P/N(j)^{3/2}.
\]
On \(0\le j\le W-1\) its maximum is at most twice its
minimum \(\lambda\) since the relative spread of N
is at most \(2^{-26}\). The size bounds give
\[
             2^{-226000000}<\lambda<2^{-171000000}.
\]
For example the binary log of the displayed expression
is between \(-225886334.5\) and \(-171208629\) using
only the coarse input widths.

Here is an elementary upper distribution estimate.
For \(1\le h\le K=2^{52000000}\) let
\(\mu=h\lambda,\ \eta=\sqrt\mu<1/4\).
Write \(e(v)=\exp(2\pi i v)\). We have
\[
 \frac1W\left|\sum_{j=0}^{W-1}e(h f(j))\right|
       \le64(\sqrt\mu+1/(W\sqrt\mu))<2^{-58000000}.
\]
To see this, split the derivative of \(h f\) into
intervals within \(\eta\) of an integer and the
complementary gaps. It is monotone with absolute
rate between \(\mu\) and \(2\mu\), so there are
at most \(2W\mu+3\) intervals of each type.
Each close interval contains at most \(2/\eta+1\)
integer inputs. On a gap the successive increments
between integer inputs are monotone in one interval
\([l+\eta,l+1-\eta]\). Telescope each exponential
using its forward difference divided by \(e(t)-1\)
at increment t. The real part of the reciprocal
is constant and its imaginary part is a monotone
cotangent divided by two. Its two endpoint magnitudes
plus total variation and one final term give at most
\(4/\eta\). Summing the two bounds gives the estimate.

For any closed arc I of the unit circle this implies
\[
    \Pr_j(f(j)\bmod1\in I)\le 2|I|+2^{-51000000}.
\]
Indeed enlarge the arc by \(1/K\) on each side and
convolve its indicator with the Fejér kernel
\(K^{-1}|\sum_{l=0}^{K-1}e(lt)|^2\). This positive
kernel has unit mass, with at most half at distance
greater than \(1/K\) by integrating \(1/(4Kt^2)\)
on both sides. Twice the convolution majorizes the
indicator even at endpoints. Each nonzero Fourier
coefficient before doubling is bounded by \(1/(\pi|h|)\)
and vanishes at \(|h|\ge K\). The exponential bound
and \(1+\log K<2^{26}\) give the asserted error.

Let \(\rho(\Delta)=|\mathcal L_d|/P\),
\(w_a=X/(aB^2)\). For one allowed residue the number
in the interval is at most \(\lfloor w_a/P\rfloor\)
plus the indicator of a closed arc of length
\(\{w_a/P\}\) for f. This includes a possible extra
endpoint when \(w_a/P\) is an integer. Hence
\[
 \mathbb E_j\,\#\{\text{returned u}\}
       \le 2\rho(\Delta)w_a+P2^{-51000000}.             \tag{1}
\]
Only the uniform start is used, independently of any
score or prime-density hypothesis. The same j occurs
at every rank and direction.

## Averaging the projected wheel

For \(p\nmid\Delta\) let \(\chi\) be the Legendre
symbol at p, with \(\chi(0)=0\). The number of allowed
u modulo p equals
\[
 \frac{p+1+\chi(2\Delta)-\chi(2)}{2}\le\frac{p+3}{2}.
\]
The conic \(2u^2-v^2=\Delta\) has \(p-\chi(2)\)
points by splitting the norm or using the quadratic
field norm. Its \(1+\chi(2\Delta)\) points at \(v=0\)
supply the correction when projecting. At \(p\mid\Delta\)
the count can be all p, so use
\[
 \rho(\Delta)\le 2^{-m}
       \prod_{p\mid P}(1+3/p)\,2^{\omega((P,\Delta))}.
\]
For each divisor \(d\mid(P,\Delta)\) primitivity
implies \((a,d)=1\). The condition \(c^2=2a^2\bmod d\)
has at most \(2^{\omega(d)}\) classes modulo d and
hence at most \(2^{\omega(d)}(a/d+1)\) lifts through
\(0\le c\le a\). Expand the final power of two in
the density bound as a sum over divisors. Summing
over primitive directions gives
\[
 \sum_{a,c}\frac{\rho(\Delta)}a
 \le 2^{-m}\prod_{p\mid P}(1+3/p)
 \left(B\prod_{p\mid P}(1+2/p)
             +(1+\log B)3^m\right)
 < B2^{-m+66}.
\]
In fact, at \(z=1+1/\log Y\) we have
\(\sum_{p\le Y}p^{-1}\le e\log\zeta(z)
 \le e\log(1+\log Y)<3\log19\)
by the Euler product and the integral test.
Thus the two products are bounded by \(19^9<2^{39}\)
and \(19^6<2^{26}\). Also \((1+\log B)3^m<B\).

### Independent angular average

An independent audit tightened this bound at the
same B. At fixed a modulo p, let
\(F(c,u)=c^2+2u^2-2a^2\). Summing \(\chi(F)\)
first over c gives \(-1+p[\,u^2=a^2\,]\)
by counting two factors of a constant difference
of squares. Its sum over u is p for nonzero a,
zero otherwise. The number of zero pairs is
\(p-\chi(-2)\) for nonzero a and
\(p+(p-1)\chi(-2)\) at zero. Thus there are
at most \((p+1)^2/2\) allowed pairs in either
case, including singular directions. Take the
product, pad the c interval to whole P periods,
and discard the coprimality restriction for this
upper bound. It follows that
\[
 \sum_{a,c}\frac{\rho(\Delta)}a
 \le 2^{-m}\prod_{p\mid P}(1+1/p)^2
      \left(B+(1+\log B)P\right)
 < B2^{-m+27}.
\]
This saves 39 bits on the main returned-count
bound. The following price uses the original
weaker estimate throughout.

## Price and comparison

Equation (1) now gives fewer than
\[
 n\left(2X2^{-m+66}/B+2B^2 P2^{-51000000}\right)
        <nB^2\,2^{-30}
\]
expected returned integers over the whole panel.
For instance \(3\log_2 B=164032830\) while
\(\log_2 X-m+67=164032798\). This includes every
failure of the remaining arithmetic checks. The
number of interval requests is below \(2nB^2\).
Together with the \(2P^2\) setup items, at most
\(B(B+1)\) raw direction lifts and the returned
integers, the total is below **\(2^{109355250}\)**
expected indexed items before polynomial factors.
The probability of more than \(nB^2\) returned
integers is below \(2^{-30}\) by Markov. There is
no truncation in the exact method.

The [shared affine scan](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
has over \(2^{110730951}\) root setups alone.
Against this particular count the ratio exceeds
\(2^{1375701}\), with over \(100(1-2^{-1375701})\)%
fewer indexed items. The item types and memory costs
differ. The [higher-degree single-label approaches](prime_cube_quotient.md#a-second-polynomial-lifting-stage)
already use smaller exponents in related designs.
Even a free wheel would leave more than \(B^2/10\)
primitive directions. Indeed among pairs through B
in the positive square, the noncoprime fraction is
at most \(\sum_{d\ge2}1/d^2<.65\), then take one
triangle. The explicit enumeration is unaffordable.

There is no measured campaign saving, 0% and 1.0000×.
The [same-family direct alternative](gfn_theta_line_circle_half.md#cost-and-validation)
remains 1,231,257.695553 / 1,243,694.493227 T4-years.
Setup and reserves take 75 days, the assumed deterministic
certificate and independent replay cost 7,390,834.534344016
seconds each and the reader has 10,295,930.931 seconds.
Keep [112,704.968230 / 113,828.111210 T4-years](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
at nominal / .99 density for just over 50%. No prime
exclusion or claimed discovery uses the projected count.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_unit.py
~~~

The [replay](gfn_theta_line_circle_unit.py) passed 522
slope assignments, 213 ties, 276 finite-field counts,
2,925 list intervals and 7,179 CRT direction pairs.
Five singular rows were full and 75 nonsingular rows
exceeded the tempting \((p+1)/2\) ceiling.
At \(P=5,35,\ s=5,7,9,\ B=3,7,11,19\) as paired
in the code, 192 signed norms agreed with direct
real and positive definite scans. There were 5,029
projected integers, 4,573 nonsquares and 176 true
points. One sign would lose 94. Restricting to the
center alone would lose all 176.

Independent controls at six orders through 13 on
648 toy panels matched 444 real points among
70,330 raw projections. Minimizing the absolute
direction error with a left tie agreed on the points
and 97 synthetic ties. Dropping one sign lost 250
points, omitting denominator-one directions lost
236 and permitting all neighboring arcs added 507.
All 222 nonsingular and 11 singular local controls
passed. The angular average matched 233 fixed-a
local rows with 138 sharp equalities, 172 CRT rows
and 20 weighted sums. The two runs of this note
used .14 M4 CPU / .20 wall seconds, peak 17,956,864
bytes. Independent arithmetic took .18 CPU / .26 wall
seconds, peak 17,399,808 bytes. No full wheel, GPU,
cloud or physical norm was generated.

Next test whether a wider projection modulus or
an exact implicit direction sum can share further
work. Charge storage, successor indexing and all
queries, including the short intervals without hits.
