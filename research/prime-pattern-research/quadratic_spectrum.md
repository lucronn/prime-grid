# Fourier support of the norm sieve and a short-vector count

## Protocol · 2026-12-18

Use the [one-layer family](quadratic_single.md) and the
[prime-specific angular test](quadratic_arcs.md) with the same
100,000-bit bins, one slope's residue data at a time, one
full dyadic seed and its right kernel. Charge the enlarged
denominator in every Fourier estimate. The previous sieve
cutoff had 600,000 bits and gave 97.088% at ten hidden angular
bits over the block. Target a rigorous upper bound below
50% at ten bits, then test a cutoff of 2,400,000 bits for
nine. No new prime holdouts or target-size calculations.

1. For the four residue classes modulo eight, compute the
   Fourier transform of the local absolute norm-zero set.
   Compare every coefficient with a direct transform on
   four small primes, including zero and all partial supports.
   Check the constraints on both real norm coordinates and
   the first row, including conjugate pairs. Test CRT on
   composite moduli including inactive primes. Use exact
   integer or finite-field comparisons as an independent
   control for any floating transform.
2. Use the prime-researcher proposal of a planar count.
   Write the dual numerator as two rows with prescribed
   dot product modulo the old denominator. At fixed first
   row, count the second in a congruence lattice. Average
   the reciprocal shortest length including skew lattices.
   Compare the per-residue area estimate, boundary terms
   and whole weighted count with direct enumeration at
   small heights, including zero rows, nonprimitive rows,
   composite denominators, and intersections. Check all
   finite constants and the Selberg cost. Reject a formula
   on any mismatch. An alternative calculation by explicit
   determinant levels is useful if the planar bound fails.
3. Look for a constructive use of the same local transforms.
   At a fixed start and slope, compare summing the full
   norm-zero transform with grouping by spectral support.
   Charge setup, prediction, empty cases and output. Check
   whether grouping yields any information about which
   seed or angle cell is occupied once the target norm is
   specified. Test a projected query on partial affine
   residues as well as the exact-norm control. State the
   assumptions under which it could improve discovery odds.
4. Use one low-priority CPU thread and small Python checks,
   without GPU, Colab or a full wheel census. Keep the
   [existing cost and proof model](quadratic_single.md).

### Additional constructive test before measurement

For \(q=pp'\) with \(Y/2<p\le Y,\ Y/4<p'\le Y/2\)
test whether the local transform remains nonzero after
combining the entire square. Count how many distinct
directions survive within \(\|\xi\|_\infty\le1/(128T)\)
on the original dual lattices. Use the existing first
moment at a scale defined by the actual determinant to
control the fourth minimum. Compare explicit ray summation
with an implicit geometric sum and an approximation using
few moments, testing both a nonzero phase and the zero-phase
limit. Charge how the moments are obtained. Check whether
the approximation can give exact parity at a single slot
without an unpriced high-frequency remainder. Treat a
bound on explicit enumeration separately from any limit
on implicit aggregation.

### Wheel and range refinement

Use a prime quotient sieve on the two values of the
character of two to bound the log of the split product with
first moments and concavity. This needs only floor-quotient
counts, with no explicit list of wheel primes. Check small
quotients by trial division and the previously recorded
split count at the target. Try a 2,800,000-bit sieve limit
on the same nine-bit test. To gauge further headroom, lower
bound the absolute contribution of the central modes before
using any phase cancellation. Test the cost at 4,500,000
bits where even the improved normalization may fall short
at eight hidden bits. If the absolute sum is large, identify
the exact cancellations a different algorithm could use.

### Ray and moment controls

Use an explicit finite distribution on signed projections
bounded by \(1/16\) of a turn at the end of each ray. Test
dyadic lengths through 65,536, at zero phase, a very small
phase, a phase with a short period and an ordinary rational
phase. Compare the normalized explicit exponential sum with
the closed geometric sum and with degree-12 moments via
doubling. Require agreement within the analytic remainder
plus \(10^{-10}\) for floating point. Price the construction
of the moments separately.

For an exact information check try to embed an arithmetic
progression of 1,024 normalized points in one admitted
signature, seed, kernel and angle cell. Charge the common
divisor and wheel restrictions simultaneously. Test whether
two different subcollections can have equal moments through
degree 12 and opposite membership at a designated input.
Use the counting argument independently of an explicit
witness search. For the latter multiply 13 binomials
\(1-x^a\), accepting only coefficients of height at most
one and degree at most 1,023. Try greedy shifts first,
then at most 8,192 intermediate products. Check the
integer moments directly, including after an affine
four-coordinate embedding. This check concerns arbitrary
subcollections. Establish separately what can be concluded
for the actual unfiltered sum.

### Extension after the 190-step witness

Strengthen the collision by forcing all 190 other starts
through both filters while making their norms composite.
For an interior prime anchor, force two distinct simple
split prime factors at each such start. Check the
resultant, discriminant, small-prime supply, total CRT
modulus and interval discrepancy. Check the simple roots
and valuation choices on the full tiny split-prime supply
through 257, using one prime anchor and one repeated-root
control. This extension is conditional on the anchor for
the prime and parity conclusions. Compare to the actual
one-layer representation parity. Also test whether a
smaller Fourier support consisting only of individual
prime ideals avoids the central absolute-mass obstruction.

## What can a local transform select?

Use the [reverse coordinates](quadratic_reverse.md). Write
\(\lambda=a+b\zeta+c\zeta^2+d\zeta^3\) in \(\mathbb Z[\zeta_8]\)
with \(\zeta=\zeta_8\). Then
\[
 Q=a^2+b^2+c^2+d^2,\quad D=a(b-d)+c(b+d),\quad
 \mathrm N\lambda=Q^2-2D^2 .
\]
The shell prescribes \(Q=A=h^2\alpha-1,\ D=z=hL\beta s\),
where \(m=|s|<2^{25}\). Use \(X=2^{166096422},\
 h=2^{55365475},\ H_0=h/2,\ J=Lm,\ T=\sqrt X/h=2^{27682736}\).
The wheel product \(L\) uses primes \(1,7\bmod8\) through
\(B=2^{25}\). For the canonical seed \(r\) and projective
right kernel, \(t\) in \(\lambda=r+ht\) lies on a translate
of \(\Lambda\) with determinant \(\Delta=H_0J^2\).

For odd \(p\) take the normalized Fourier transform of
\(f_p(x)=[p\mid\mathrm N x]\) with pairing
\(x\cdot w=\operatorname{Tr}(x\bar w)/4\). Split the ring
modulo \(p\) into \(l=4/f\) fields of size \(P=p^f\), where
\(f\) is the order of \(p\bmod8\). Conjugation permutes the
components. The character sum on one nonzero field is
\(P-1\) at zero frequency and \(-1\) otherwise. Taking the
complement of the product gives, for \(k\) nonzero components
of \(w\),
\[
 \widehat f_p(w)=
 \begin{cases}
 a_p=1-(1-P^{-1})^l,& k=0,\\
 (-1)^{k+1}P^{-k}(1-P^{-1})^{l-k},&k>0.
 \end{cases}
\]
In particular every frequency occurs. A fixed nonempty
support contributes \((1-P^{-1})^l\) in absolute sum,
so the full sum is \(a_p+(2^l-1)(1-P^{-1})^l\le15\).
The CRT bound for squarefree \(\ell\) is
\(15^{\omega(\ell)}\), including all zero projections.

In a splitting field, a support disjoint from its inverse
has \(w\bar w=0\), hence \(Q(w)=D(w)=0\bmod p\).
For a lone root \(u\), the coefficient vector is a nonzero
multiple of \((1,u^{-1},u^{-2},u^{-3})\) by Fourier inversion
on the four roots. Thus \(a\ne0,\ a^2+c^2=0\). For one
inverse pair, multiplication by
\(\zeta+\zeta^{-1}\) acts as \(u+u^{-1}=\epsilon\sqrt2\)
on that pair. In coordinates it gives \(\nabla D(w)\).
Hence \(b-d=\epsilon\sqrt2 a,\ b+d=\epsilon\sqrt2 c\),
\(Q=2(a^2+c^2),\ D=\epsilon\sqrt2(a^2+c^2)\ne0\).
These stronger conditions help identify large coefficients.
The bound below works uniformly across all supports.

### Summing affine queries

Expand the union of zero components by inclusion-exclusion.
For each nonempty set \(I\) of components the transform
term is \((-1)^{|I|+1}P^{-|I|}\) on frequencies zero off
the corresponding conjugate components. Intersect with the
query's affine equations. A linear phase sums to zero on
an inconsistent system or when it varies on the solution
space. Otherwise the sum is the phase at one point times
the number of solutions. Row reduction therefore needs at
most 15 small systems per prime. CRT factors queries whose
restrictions are separate at each prime.

The unrestricted inverse is exactly
\([p\mid A^2-2z^2]\) everywhere on the shell. For example,
\((-15,-29,-22,39)\) and \((-15,35,10,39)\) both have
\((Q,D)=(3071,800)\). All full inverse tests give identical
answers there. A partial affine query can distinguish points
when given more data, but evaluating the full mask yields
no information about which point realizes the prescribed
norm.

The [local replay](quadratic_spectrum.py) checked all 86,628
coefficients at \(3,5,7,17\) by FFT, 28 exact integer
character histograms, 64 singleton frequencies, 608 inverse
pairs and 1,088 other pairs. It also checked 50,625 CRT
frequencies at 15 with 706 zero projections. The 100 affine
queries, including empty ones, used 462,200 explicit modes
or 600 small systems. CPU times for those queries were
0.002145 and 0.003746 seconds respectively, after 0.014386
seconds for the tables and checks. This comparison gives
the grouped method the field factors and the direct method
the frequency tables and selected columns.

## Counting by rows at each Fourier residue

Keep the [prime-incidence Selberg square](quadratic_arcs.md).
An old multiplier \(D_0\le 2^{100025+3225}\) covers the
input signature and a wheel term. For a pair \(d,e\le Y\)
in the square put \(\ell=[d,e]\), coprime to \(D_0Jh\).
Expanding only the new local mask shifts the old Poisson
frequencies to
\[
 \xi=\nu/D_0+h c/\ell,\qquad \nu\in\Lambda^* .
\]
Here \(c\) runs through four-component residues modulo
\(\ell\), with scalar CRT units absorbed in its definition.
The zero mode comes only from the zero label. For any
nonzero mode write
\(D_0\ell\xi=w/(MJ)\in\Lambda^*\), with \(M\mid H_0\)
the minimal dyadic denominator. Then
\(w\equiv MJ D_0 h c\bmod\ell\).
The old dual argument bounds the fraction of seed and
kernel pairs compatible with \(w\) by
\(64\gcd(J,w)/(M^2J)\), and requires \(MJ\mid D(w)\).
This is an average before the old signature and wheel.
Absolute values permit dropping incompatible old cosets,
with their total volume weight at most one.

Majorize the gcd by \(\sum_{b\mid J,\,b\mid w} b\).
After dividing the vector by \(b\), take
\[
 U=\frac{MJ\ell S}{bT},\qquad
 m'=\frac{MJ}{\gcd(J,b^2)},\qquad S=2^{203651+j}.
\]
This covers the \(j\)-th smoothing range with
\(203651=100401+100025+25\cdot129\). Skip \(U<1\).
On the divided vector write \(x=(a,c_0)\) and
\(z'=(b_0-d_0,b_0+d_0)\). Then \(x\cdot z'=0\bmod m'\),
their sup norms are at most \(U,2U\), and both residues
modulo \(\ell\) are fixed. The change of coordinates is
invertible modulo odd \(\ell\). For an upper bound drop
the parity condition on \(z'\).

**Planar estimate.** For each prescribed pair of residues
the number of possibilities is at most
\[
 2^{12}(1+\log m')^2\left(
 \frac{U^4}{m'\ell^4}+\frac{U^3}{\ell\sqrt{m'}}+U^2\right).
\]
Here and below \(\log\) is natural unless a base is shown.
For \(x\ne0\), the unrestricted second row lies in a
planar lattice of index \(A'=m'/\gcd(x,m')\) and shortest
sup length \(\lambda_1\le\min(U,\sqrt{A'})\) by the
perpendicular vector and Minkowski. Prescribing the second
residue gives a translate of \(\ell\) times this lattice.
The shortest vector is primitive in its lattice. Taking
determinants against that vector gives at most
\(1+8U\lambda_1/(\ell A')\) lines, with at most
\(1+4U/(\ell\lambda_1)\) points each. Their product is at
most \(1+12U/(\ell\lambda_1)+32U^2/(\ell^2 A')\).
The zero first row costs at most \(25U^2\).

For the area term sum over nonzero first rows of the
given residue. CRT and \((1+x)^2\le2+2x^2\) give
\[
 \sum_x\gcd(x,m')\le
 \sum_{\substack{e\mid m'\\ e\le U}}e(1+2U/(\ell e))^2
 \le 8U^2(1+\log m')/\ell^2+4U\sqrt{m'}.
\]
For the reciprocal shortest length drop the first residue
and count every possible vector \(t'v\) with \(v\) primitive
of height \(a\) and \(at'\le R_0=\min(U,\sqrt{m'})\),
weighted by \(1/(at')\). There are at most \(8a\) directions.
The values \(v\cdot x\) are multiples of \(m'/\gcd(t',m')\).
At most \(1+4Uat'/m'\) lines occur, each with at most
\(1+2U/a\le3U/a\) points. Summing gives
\[
 \sum_x\lambda_1^{-1}\le
 24U(1+\log R_0)^2+96U^2 R_0(1+\log R_0)/m'
 \le128(1+\log m')^2(U+U^2/\sqrt{m'}).
\]
Using at most \(9U^2\) first rows now proves the estimate.

After multiplication by \(64b/(M^2J)\), use \(m'\ge MJ/b^2\).
Apart from constants and logs the charge is \(1/b\) times
\[
 \frac{MJ^2S^4}{T^4}+
 \frac{\sqrt M J^{3/2}\ell^2 S^3}{T^3}+
 \frac{J\ell^2 S^2}{T^2}.
\]
The first term has lost the entire \(\ell^4\) enlargement.
Sum \(1/b\le1+\log J\) in total. Use at most \(2^{26}\)
dyadic choices, \(1+\log m'<2^{26},\ 1+\log J<2^{25}\).
The smoothing weights \(2^{-8j}\) against growth at most
\(2^{4j}\) cost less than two. For the local coefficients,
\[
 \sum_{d,e\le Y}15^{\omega([d,e])}
 \le Y^2(1+\log Y)^{28}.
\]
Indeed \(15^{\omega(d)}\le\tau_{15}(d)\) and fixing the
first 14 factors in the divisor sum gives
\(\sum_{d\le Y}\tau_{15}(d)\le Y(1+\log Y)^{14}\).

The planar checks covered 2,100,544 raw pairs, 4,480 shortest
lengths, 474,528 translated classes, 5,803 first-row classes
and 314,988 joint classes. A separate prime-researcher replay
at \(m'=1,\ldots,32,\ U=1,\ldots,4,\ \ell=1,3,5,7\) with
coprimality checked 1,086,080 raw pairs, 5,120 minima,
128 reciprocal sums, 9,008 area classes, 369,328 translated
classes and 341,168 joint classes.

## Finite projection at nine hidden bits

The [quotient sieve](quadratic_spectrum_bounds.py) keeps
counts and first moments for both signs of the character
of two on \(\lfloor B/i\rfloor\). In decreasing endpoint
order remove \(p\) times the surviving numbers from \(p\)
through \(\lfloor x/p\rfloor\) in the appropriate sign,
multiplying their first moment by \(p\). This removes each
composite at its least prime. There were 254 small
trial-division checks and 1,031,727 split primes at the
target. Charging the top bit of each band gives 24,659,582
bits. For \(x=p/2^j\in(1/2,1]\), use
\[
 2(x-1)\le\log_2x\le -0.415+(4x/3-1)/\log 2
\]
by the chord and the tangent at \(3/4\). The first moments
give \(24140073.55<\log_2 L<24227909.62\). Use the
weaker interval \((24100000,24250000)\) below.

Let \(y=\log_2Y\). With \(y=2800000\) the three terms
above at \(j=0\), charging \(\ell\le Y^2\), have binary
log upper bounds \(-6050816,-7179480.5,-19508145\).
The remaining log charge is
\[
 12+6+52+25+26+2+1+2y+28\cdot21+3233+400100 .
\]
It includes adding three terms, the smoothing tail, the
divisor sums, the old wheel expansion and conditioning.
The resulting exponent is \(-46771\). Even with the old
band weight, \(y=2400000\) gives \(-27607\). These errors
are in units of the unsieved conditional main count.
The prime numerator uses its nonnegative order-128 upper
wheel polynomial, omits the extra gcd, and uses the
original accepted-start denominator. The old padding
and the new error still fit in the relative \(2^{-80}\)
allowance including the normalization, which is at most
\((1+\log Y)^{36}\) by the harmonic prime bound below.

As in the [angular experiment](quadratic_arcs.md), give
the rule the slope's own two leading 100,000-bit interval
bins, both multipliers modulo \(2^{100000}m\), the actual
canonical seed and the admissible right kernel. Its guess
selects one value of a balanced \(b\)-bit function of the
two 100,000-bit angular indices. For \(a\) further bits of
arbitrary advice take the union of its \(2^a\) possible
answers before counting. Use \(k=b-a\) unrevealed bits.
With \(G\) the same Selberg normalization, the chance that
**any prime's representation lands in the selected cells**
of a uniform accepted block is at most
\[
 \min\left(1,\frac{1.00004(1+2^{-80})\,13332059}{2^k G}\right).
\]
Indeed the selected angular area multiplies both volume
and Fourier error at each seed and kernel. The uniform
bound at fixed signature is averaged and then summed
over slopes. This needs no prime model or independence.

| Cutoff bits | Lower bound on \(G\) | 10 hidden bits | 9 hidden bits | 8 hidden bits |
|---:|---:|---:|---:|---:|
| 1,200,000 | 26,855.71 | 48.482% | 96.964% | 100% |
| 2,400,000 | 53,745.72 | 24.226% | 48.451% | 96.902% |
| 2,800,000 | 62,709.06 | 20.763% | 41.526% | 83.051% |

Percentages round up. A predictor combining undisclosed
residues from other slopes, using the full start, or
recovering other cells incidentally requires a separate
analysis. The eight-bit case remains open. Substitution
of \(y=4500000\) into the normalization formula alone
would give 51.666% there, even before the error problem.

## Why the next increase needs cancellation

Take different primes \(Y/2<p\le Y,\ Y/4<p'\le Y/2\)
and \(q=pp'\). At exact order \(q\) on \(\Lambda\) only
the ordered pairs \((p,p'),(p',p)\) in the square can
contribute. No additional prime above \(B\) fits in either
divisor. The [weight formula](quadratic_prefix.md) gives
\(\lambda_p=-1/(G(1-a_p))\) and likewise for \(p'\).
All active local coefficients have magnitude at least
\(p^{-4}\) or \(p'^{-4}\). Consequently the combined
coefficient has magnitude at least \(2/(G^2q^4)\) times
the mean of the old independent nonnegative periodic
mask. On a fixed coset translation only changes the phase.
Use any old mask with positive mean and divide by that
mean in what follows.

For a nonnegative smoother of positive mass supported in
\([-2T,2T]^4\), Fourier magnitude is at least half its
mass when \(\|\xi\|_\infty\le1/(128T)\), by bounding the
real part. A translate of a cube of side \(q/(256T)\)
contains at least \(\Delta(q/(256T))^4\) points of
\(\Lambda^*\) by averaging. Subtract one point. To avoid
both \(p\Lambda^*\) and \(p'\Lambda^*\), add zero, one
or two copies of a primitive shortest vector to each
difference. Each prime forbids at most one choice.
The shortest length is at most \(\Delta^{-1/4}\), small
enough that all results divided by \(q\) stay central.
At most three inputs collide. This gives an absolute
contribution relative to the old mean and smoother mass
of at least \(\Delta/(3G^2(256T)^4)\) per pair.

At \(y=4500000\) each interval contains at least
\(2^{y-26}\) primes by
\(x/\log x<\pi(x)<1.256x/\log x\) at these endpoints.
The Euler product majorizes
\(G\le\prod_{B<p\le Y}(1-1/p)^{-4}\le(1+\log Y)^{36}\),
using \(\sum_{p\le Y}1/p\le e\log(1+\log Y)\) from
\(\zeta(1+1/\log Y)\). Thus the absolute sum exceeds
\(2^{1832860}\), already on the low frequencies. This
is a lower bound on the cost of a termwise triangle
inequality. The signed sum can be far smaller.

### Individual prime ideals

One can instead sieve by individual linear factors above
split primes \(p=1\bmod8\). For one factor over each of
\(p,p'\), the active labels lie on two prescribed lines,
with local magnitudes \(1/p,1/p'\). Including zero labels,
their shifts of \(\Lambda^*\) form a superlattice of index
\(q\). The central cube now contains at least
\(\Delta q/(256T)^4\) points by the same difference
argument. At \(y=4700000\) this exceeds \(2^{2200000}\).
To subtract modes missing a prime, use the planar estimate
for a single line of \(p\) labels at \(S=1\), each given
weight \(1/p\). Undo that weight. The mean nonzero count
is below \(2^{-2165292}\) using 128 bits for the constants,
and similarly for \(p'\). Even conditioning on admissible
directions costs at most another eight bits. Subtract
these two means and the origin for each pair separately.

The two active labels identify the two ideals. The same
uniqueness in the square gives magnitude at least
\(2/(G^2q)\) with the ideal sieve's own normalization.
There are at least \(2^{y-27}\) split primes in each
interval by the explicit theta estimate at modulus eight,
and the same upper bound for \(G\) applies. The resulting
mean absolute central mass exceeds \(2^{2232858}\).
Restricting the local support to one line retains the
volume obstruction. [Bennett, Martin, O'Bryant and
Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

### How many directions occur at the successful cutoff?

Return to \(y=2800000\). In the [old mean dual
bound](quadratic_reverse.md), substitute
\(S=T\Delta^{-1/4}2^{-100}\) before bounding \(J\).
The quadratic factor becomes \(H_0^{-1/2}2^{-200}\)
and the quartic part at most \(8\cdot2^{-400}\).
The logs, constant and number of terms together cost
less than \(2^{100}/9\). Thus fewer than \(2^{-300}\)
of uniform seed and kernel pairs have first minimum
below \(2^{-100}\Delta^{-1/4}\). For the rest Minkowski's
second theorem in the sup cube supplies independent
\(v_1,\ldots,v_4\in\Lambda^*\) of length at most
\(2^{300}\Delta^{-1/4}\), with product of lengths at
most \(1/\Delta\). The determinant expansion gives
sublattice index at most 24.

For even one such pair of primes, use all primitive
positive coefficient quadruples through \(2^{3800001}\).
The nonprimitive proportion is at most
\(\sum_{n\ge2}n^{-4}<0.1\). Since the index is a unit
at both primes, the resulting
\(\xi=\sum_i j_i v_i/q\) have exact order \(q\).
They are central by the bound on the lengths and are
on distinct rays. Their number exceeds \(2^{15200003}\).
This count refers to explicit directions and permits
implicit summation across them.

## What cancellation can be computed cheaply?

Write \(e(x)=\exp(2\pi i x)\). On one ray with central
endpoint \(K\xi\), \(1\le j\le K<\min(p,p')\), the
local supports of \(j\xi\) are constant and the affine
translation contributes \(e(j\theta)\). For a normalized
smoothing measure \(\mu\) the remaining average is
\[
 \int \frac1K\sum_{j=1}^K e(j(\theta-\xi\cdot t))\,d\mu(t).
\]
The inner geometric sum is exact, with the continuous
value one at an integral phase. This still needs the
integral. For \(u=K\xi\cdot t\), \(|u|\le1/16\),
expand the second exponential through degree 12.
The required data are \(\int u^r d\mu(t)\) and
\(D_r(K)=K^{-1}\sum_{j=1}^K(j/K)^r e(j\theta)\).
Splitting at the midpoint gives
\[
 D_r(2K)=2^{-r-1}
 \left(D_r(K)+e(K\theta)\sum_{a=0}^r{r\choose a}D_a(K)\right).
\]
The normalized error is at most
\(e^{\pi/8}(\pi/8)^{13}/13!<1.257\cdot10^{-15}\).

The [ray replay](quadratic_spectrum_rays.py) used six
weighted projections, \(K=1,2,\ldots,65536\) by doubling
and \(\theta=0,2^{-46},1/4,37/173\). In 68 comparisons
the largest differences against enumeration were
\(4.055\cdot10^{-15}\) for the geometric form and
\(4.033\cdot10^{-15}\) for moments, including double
precision error. CPU times were 0.287867 seconds explicit,
0.000211 geometric, 0.004124 by doubling and 0.000022
to obtain the 13 moments from the six supplied atoms.
For a continuous region even the geometric method needs
integration. A four-dimensional degree-12 expansion
can reuse 1,820 moments across linear projections, with
their computation and each contraction still to charge.

There is also a joint contraction on a smaller box.
Take \(1\le j_i\le2^{650000}\). For one good basis the
nonzero integer vector \(H_0J\sum j_i v_i\) has absolute
norm of binary log less than \(100(y-2)\), using
\(\mathrm N w\le256\|w\|_\infty^4\). Each vector excludes
fewer than 100 primes in the two intervals by divisibility.
The total excluded is below \(2^{2600007}\), against
at least \(2^{2799974}\) choices in each interval.
For other pairs every local support is full throughout
this box, so the product coefficient is \(q^{-4}\).
The double Selberg weight is constant and the phase
linear in the indices. The integrand factors into four
geometric sums. Even aggregating all these good pairs,
the absolute contribution in units of the old mean and
smoother mass is at most
\[
 2^{2600000}Y^2\,2(8/Y^2)^4=2^{-14199987}.
\]
The argument neither identifies good pairs inexpensively
nor bounds omitted modes by this last number. It shows
why a large compressible set can have negligible weight.

## Exact ambiguity of low moments on admitted points

The following construction uses *selected subcollections*
of incidences. It distinguishes membership and, given an
interior prime anchor, actual prime occurrence and parity.
It leaves open a procedure exploiting the known full
unfiltered fiber of a particular input.

### An explicit equal-moment pair

Take the coefficients of
\[
 P(x)=\prod_{a\in(1,2,3,5,4,7,8,11,13,9,6,48,73)}(1-x^a).
\]
Choosing the smallest shift that retained height one
found this product in 14 visited states including the
constant. It has degree 190, with 55 coefficients of
each sign and \(P(0)=1\). Since its zero at one has
order 13, the sums of \(j^r\) on the two supports agree
for \(0\le r\le12\) and differ at 13. An independent
existence check uses the \(2^{1024}\) subsets of the
first 1,024 positions. Their 13 integer moments take at
most \(\prod_{r=0}^{12}(1024^{r+1}+1)<2^{923}\)
joint values. Remove a common intersection and translate
the first difference to zero in any collision. The
explicit product needs only positions zero through 190.
The replay checked the integer moments and all 1,820
monomials of degree at most 12 on an affine line in
four coordinates.

### A line inside the actual screen

Start at an accepted canonical solution \(\lambda_0\)
in one signature at a fixed slope. Require distances
at least \(X2^{-150000}\) from both ends of the \(Q,D\)
bins and \(2^{-150000}\) turns from all angular edges.
Such points exist in each admissible signature. Indeed,
apply the [incidence smoothing argument](quadratic_arcs.md)
to the union of the boundary strips, enlarging their
edges by the same \(X2^{-301990}\) and \(2^{-301975}\)
turns as there. The shortest radial bin is at least
\(X2^{-100055}\), and there are \(2^{100000}\) angular
edges in each plane. Their relative volume is below
\(2^{-49000}\). The error argument uses only the full
annulus to bound the Fourier modulus and covers these
strips as well. In particular the chance of **any**
boundary incidence in a uniform block is below
\(2^{-48000}\), by the mean per slope and a union bound.
This guarantees interior represented points. A prime
among them is a further hypothesis.

Minkowski gives nonzero \(w\in 2^{100000}m\Lambda\)
of sup norm at most \(2^{100025}\Delta^{1/4}\). Put
\(v=h(4096!)w\), choosing sign with \(\lambda_0\cdot v\ge0\).
For \(1\le k\le2^{1400000}\) and \(0\le j\le1023\) take
\(\lambda_j=\lambda_0+jkv\). The displacement divided
by \(\sqrt X\) in sup norm is below \(2^{-167168}\)
by the determinant bound and \(4096!<2^{49152}\).
Both radii exceed \(2^{-14}\sqrt X\), so the angular
and radial margins suffice. The difference lattice
preserves the seed, right kernel, orientation, and both
multiplier residues. The values \(Q(\lambda_j)\) strictly
increase. Wheel and gcd survival remain to be imposed.

In the integer parameter \(t\) put
\(U(t)=Q(\lambda_0+tv),\ V(t)=D(\lambda_0+tv)\).
Since \((A,z)=1\), \(\lambda_0\) is primitive and the
shorter nonzero integer vector \(v\) cannot be parallel
to it. Thus \(U\) has negative discriminant. Proportionality
of \(V\) and \(U\) would imply \(A\mid Q(v)\), impossible
since \(0<Q(v)<A\). Therefore their resultant is nonzero,
of magnitude below \(X^6\) by the determinant formula.
The quartic \(F(t)=U(t)^2-2V(t)^2\) has leading coefficient
\(\mathrm N v>0\).

We may also demand distinct, monotone \(F(jk)\). Write
\(F(t)-F(0)=\sum_{i=1}^4 c_i t^i\). For each pair of
nonzero terms with \(i<l\) exclude a factor 16 on each
side of \((|c_i/c_l|)^{1/(l-i)}\). Choose integer
\(1399800\le u\le1399999\) with \([2^u,2^{u+11}]\)
avoiding every excluded interval. At most 20 choices
are lost per pair. On this range the largest monomial
exceeds each other by a factor greater than 16. It fixes
the common sign of \(F(t)-F(0)\) and \(tF'(t)\), since
the three derivative weights cost at most \(12/16\)
of its size. Restrict \(k\) to \([2^u,2^{u+1})\).

### Forcing the other norms to be composite

For each \(1\le j\le190\) choose two distinct new primes
\(p=1\bmod8\) between \(2^{320}\) and \(2^{321}\).
Avoid the resultant, \(F(0),\mathrm N v\), and, if
nonzero, \(\operatorname{Res}(F,F')\). The last has
magnitude below \(X^{15}\) by its seven-row determinant,
using coefficients of \(F\) below \(2^{10}X^2\).
The total number excluded, including the wheel and
previous choices, is below \(2^{28}\). The same explicit
theta estimate at modulus eight gives more than enough
primes. An elementary supply check allowing \(B<p<2^{321}\)
also follows from \(\prod_{a\le2^{80}}(a^4+1)\). With
\(C=2^{80}\) the log of this product is at least
\(4C(\log C-1)\). Odd factors are \(1\bmod8\) and each
prime contributes at most \(4C\log p/(p-1)+4\cdot321\log2\)
by the four simple residue roots at every power. Two
contributes at most \(C\log2\). On any excluded set
\(\sum\log p/(p-1)<50\). Through \(2^{32}\) use
\(\sum\log p/p\le2\log(2^{32})\) by the factorial and
\(\sum_{n\ge2}\log n/(n(n-1))<3\) by integration.
Above that bound charge \(2^{28}\) times the endpoint.
These contributions cannot account for the product.

In any split component impose
\(k\equiv-\lambda_{0,i}/(jv_i)\bmod p\).
The units exist by the exclusions. This forces \(p\mid F(jk)\),
and no such prime can divide both \(U,V\) at any position.
When \(F(0)\) is prime the four roots of \(F(t)\) over
the number field are distinct. Otherwise two conjugates
of \(\lambda_0/v\) would coincide, placing it in a proper
subfield of the biquadratic field. Its norm would be a
rational square. But \(F(0)/\mathrm N v\) has odd valuation
at \(F(0)\), since \(0<\mathrm N v<F(0)\) by the size
bounds. Thus in this case avoid the unique bad lift of
each imposed root modulo \(p^2\). Both prescribed factors
then have valuation one. In all cases prescribe one lift
per prime and combine by CRT. The step costs fewer than
\(190\cdot4\cdot321=243960\) bits.

### Surviving the wheel and all common divisors

The CRT progression in the chosen interval has more than
\(2^{1155839}\) terms. Primes through 4096 are frozen.
For each odd \(4096<p\le B\), forbid \(U(jk)=0\bmod p\)
for \(j=1,\ldots,1023\). The constant is a unit.
For \(p>B\) only the prime divisors of the resultant
can divide both \(U,V\). Use the polynomial with nonzero
constant modulo \(p\) to bound simultaneous bad roots.
There are at most 2,046 forbidden residues per prime,
also in the CRT progression parameter, since its step
is a unit at every remaining prime. This covers the
actual condition \((A,\beta)=1\), as \(hJ\) is a unit
at \(p>B\). The sum of bad densities is at most
\[
 2046\left(\log16+\frac{6\log_2 X}{25B}\right)
 <8103.417<8200
\]
by the odd wheel product. Each density is below \(1/2\).
Since \(1-x\ge2^{-2x}\) there, the independent survival
product is at least \(2^{-16400}\). Truncate inclusion-
exclusion at odd order 35,999. The next independent
elementary symmetric sum is at most
\((2.72\cdot8200/36000)^{36000}<2^{-24000}\).
The endpoint discrepancy in counts, using fewer than
\(2^{27}\) primes, is at most
\[
 \sum_{i\le35999}{2^{27}\choose i}2^{11i}
 \le36000(3\cdot2^{38}/35999)^{35999}
 <2^{899991}.
\]
The positive main count exceeds that error. This proves
existence of a common \(k\), without computing any
target-size prime, resultant or CRT product.

The two signs of \(P\) now select 55 distinct starts each
with the same signature, seed, kernel and angular cells.
All coordinate moments through total degree 12 agree
by affine substitution, hence all \(A,\beta\) moments
through degree six and norm moments through degree three.
Exactly one set contains the designated start. Given
an interior **prime** anchor it alone is prime in either
set, and all other slots have even representation count
because their norms have two different simple prime
factors. The [one-layer parity identity](quadratic_single.md)
gives opposite parity for the two sums of full slot counts.
The matched coordinate moments use one selected incidence
per slot. They need not agree when weighted by those full
counts, by sieve coefficients, or by exact angles.

The finite controls used \(F(t)=(t+2)^4+1\) with prime
anchor 17 and the repeated-root control
\(((t+2)^2+1)^2\). The 11 split primes through 257 gave
44 simple roots, 5,964 lift checks, 2,982 repeated-root
checks and 55 two-prime representation checks. The
construction bounds what unweighted moments alone can
recover on arbitrary subcollections. It gives no estimate
of the prevalence of the constructed examples.

## Reproduction and remaining cost

On one low-priority Apple M4 thread run each script below
as FILE in the command. The small controls need no large
prime table.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B FILE
~~~

| File | CPU seconds | Wall seconds | Peak bytes |
|---|---:|---:|---:|
| [Local and planar checks](quadratic_spectrum.py) | 0.73 | 0.75 | 78,413,824 |
| [Finite bounds](quadratic_spectrum_bounds.py) | 0.28 | 0.30 | 51,265,536 |
| [Rays and collisions](quadratic_spectrum_rays.py) | 0.53 | 0.55 | 47,562,752 |

The separate planar replay used 0.19 CPU seconds and
15,695,872 bytes. Development runs, including correction
of an interval count inequality, were extra. No GPU,
Colab, fresh predictive holdout or prize-sized test was
used. The [one-layer cost model](quadratic_single.md)
and [conditional stream schedule](quadratic_reverse.md)
still require a cheap selector before they can give an
affordable discovery projection.

## Follow-up protocol · compatible seed phases

At odd Fourier denominator \(q\) reduce the translated
phase by reciprocity. At the old lattice frequencies
with dyadic denominator \(8\le M\mid h/2\), test the
prediction that the absolute mean over compatible
canonical seed lifts is either zero or \(\sqrt2 M/h\).
The zero condition should reverse between \(h/M=2\)
and larger ratios. Test every compatible parent at
\(M=8,16,32\) and dyadic \(h\) through 128, using
odd unit twists, two odd kernel moduli, both determinant
parities, and direct integer histograms. Verify all
autocorrelations on the smallest grids. Include a case
where the selected cells change with the full seed.
Test actual extra lifts preserving prescribed dyadic
multiplier digits at a small scale. Distinguish the
original frequencies from aliases introduced by these
conditions. Charge full tags, phase tables and residual
directions. Reject on any exact discrepancy.

Apply the exact alias factor to the same prime prediction
model, retaining the two radial-bin widths and the actual
dyadic mass when normalizing. Test \(y=3070000\) and
\(\log_2 L<24228000\). Check the cubic term separately
and compute the projected caps at eight through ten bits.
Check the same constants with absolute values taken before
summing the dyadic aliases.

### Signed contraction test

Recover the complex phase itself. Split the two free
coordinates at half precision, solve the normalized
stationary equations by doubling precision, then sum
at most 32 exact roots of unity with multiplicity.
Compare integer coefficient vectors against all the
previous old-phase trials, plus direct nonlinear parent
grids through ratio 128. For powers through 256 bits
check squared magnitude by the proven formula and bound
the number of stationary solves and final phase terms.
Time one fixed parent without creating the other parents.
Measure the effect of the additional work per direction.
Reject on any phase mismatch, even when the magnitude
still agrees.

## Reciprocity and the exact dyadic phase

Write \(q\) for the odd part of a new Fourier denominator
coprime to \(J\). Take a base frequency
\(\nu=w/(MJ)\in\Lambda^*\), \(M\ge8\) minimal dyadic.
For an integral lift \(\lambda=r+ht_0\) of a compatible
seed take \(Q(\lambda)\equiv-1\bmod h^2,\ D(\lambda)\equiv0
\bmod h\) and the prescribed kernel modulo \(J\). Center
the real function in \(\lambda\)-space. For the convention
using \(+hc/q\) in the character choose
\(hMJc\equiv w\bmod q\). The phase at \(\nu/q\), in turns,
is
\[
 \frac{(hMJc-w)\cdot\lambda}{qhMJ}
 \equiv -\frac{\overline q\,w\cdot\lambda}{hMJ}
 \equiv -\frac{\overline{qJ}\,w\cdot\lambda}{hM}
 \pmod 1 .
\]
The first inverse is modulo \(hMJ\), the second modulo
\(hM\). The kernel equations imply \(J\mid w\cdot\lambda\).
Changing sign convention conjugates the result. The real
Fourier integral now has a common argument for all these
lifts whenever the real weight in \(\lambda\) is common.

Write \(w=f\lambda+My\) with \(f\) odd. Then
\(Q(w)\equiv-f^2\bmod2M\). The possible roots modulo \(M\)
are a pair of signs, and \(f\equiv w_a\bmod4\) fixes one.
Thus the parent modulo \(M\) is unique if compatible.
The fraction of canonical seeds belonging to it is
\(16/M^2\). The looser 64 in the earlier upper bound
remains valid.

### Complete lift sum

Put \(R=h/M=2^l\) in this section. For another lift
\(\lambda'=\lambda+M\delta\) the difference equations are
\[
 \lambda\cdot\delta+(M/2)Q(\delta)=0,\qquad
 \nabla D(\lambda)\cdot\delta+M D(\delta)=0\pmod R .
\]
The first follows even modulo \(h^2/(2M)\) at full
precision. Conversely the two displayed congruences
describe precisely the seed lifts modulo \(h\), since the
seed requires \(Q=-1\bmod 2h\). Each has a representative
with the full congruence on \(Q\). The stronger congruence
gives the relative phase
\[
 -\overline{qJ}\,P(t)/(2R),\qquad
 P(t)=-fQ(\delta)+2y\cdot\delta,\quad t=(\delta_b,\delta_c).
\]
It is well defined modulo \(2R\) on changing \(\delta\)
by multiples of \(R\). Odd conditions can be supplied
by CRT.

For fixed \(t\), the two other coordinates have unit
Jacobian by the parity rows \((1,1,0,1),(0,1,0,1)\).
Let \(C_0t\) solve the linear parts with those free
coordinates. The exact implicit solution over the
2-adics is \(C_0t+4F_0(t)\), with integral restricted
power series \(F_0\). Indeed solve the linear system
repeatedly with the nonlinear terms on the right. Each
iteration gains at least two binary digits in coefficient
precision. The columns of \(C_0\) modulo two are
\((0,1,0,1),(0,0,1,0)\). Thus \(G_0=C_0^t C_0\) has
first diagonal \(2\bmod4\), even off-diagonal and odd
second diagonal. Its Smith valuations are zero and one.
In particular
\[
 P(t)=-f\,t^tG_0t+2y\cdot C_0t+8E(t)
\]
with \(E\) an integral restricted power series.

For a shift \(d\) let \(k\) be the minimum binary
valuation of its coordinates. In the autocorrelation
the leading linear coefficient is \(-2fG_0d\).
When \(G_0d\ne0\bmod R\) its minimum valuation \(b\)
is at most both \(k+2\) and \(l\). Translate that
coordinate of \(t\) by \(2^{l-b}\). The leading term
changes by \(2^l\bmod2^{l+1}\). The mixed difference
of \(8E\) is divisible by \(2^{3+k+l-b}\), by expansion
of each monomial. Hence opposite phases pair exactly.
The only remaining shifts are zero and \((R/2,0)\).
The latter gives constant sign
\((-1)^{D(w)/M+[R=2]}\), since
\(D(w)/M\equiv y_b+y_d\bmod2\) and the first diagonal
of \(G_0\) is \(2\bmod4\). Therefore the squared modulus
of the **mean** is
\[
 \frac{1+(-1)^{D(w)/M+[R=2]}}{R^2}.
\]
The numerator is two or zero, including the reversal
of the parity at the last level. This cancellation
applies to the common real weight of a fixed shell
before identifying a specific seed. Selecting different
angular cells by seed can destroy it.

### Evaluating the signed sum without listing the lifts

The [stationary solver](quadratic_stationary.py) computes
the complex result as sparse integer multiples of roots
of unity. Set \(s=\lfloor(l-1)/2\rfloor,\ a=l-s\),
\(B_0=\nabla P/2\). Split \(t=z+2^a u\) with \(z\bmod 2^a\)
and \(u\bmod 2^s\). Since \(2a\ge l+1\), the nonlinear
Taylor terms in the increment vanish modulo \(2R\).
The inner sum is zero unless \(B_0(z)=0\bmod 2^s\),
in which case it supplies \(2^{2s}\) copies of one phase.

For \(s>0\) the first component of \(B_0\) must have
even constant term. Otherwise there are no roots.
Divide that row by two. The normalized map is affine
modulo two with invertible linear part, because the
nonlinear part of \(B_0\) has a factor four and the
Gram determinant has valuation one. It has a unique
root modulo \(2^s\) by lifting. Restoring the undivided
equation gives exactly two roots, differing by
\((2^{s-1},0)\). This follows also by lifting the two
possible right sides of the normalized equations.
At \(s=0\) use the sole empty residue. Extending to
\(z\bmod 2^a\) takes at most \(2\cdot4^{a-s}\le32\)
terms. The lift uses precision doubling. At precision
\(b>0\), differences at step \(2^b\) divided by that
step give the Jacobian modulo \(2^b\). At the first
bit use affine reduction. The implicit chart itself
uses two-variable Newton lifting, so each contraction
takes \(O((1+\log l)^2)\) small matrix solves on integers
of size governed by the actual inputs and precision.
This counts solves, with multiplication and inverses
still charged at the corresponding bit lengths.

The [direct comparison](quadratic_spectrum_phases.py)
used all indicated parent levels and \(J,q=(3,5),(7,15)\),
with both twists and determinant parities. It checked
31,872 reciprocal phases and 13,440 autocorrelations.
The stationary result agreed with all 1,536 exact
signed histograms after reduction by \(x^R+1\).
There were 768 zero sums and 768 nonzero ones. Selecting
only the half with first free bit zero broke all 336
vanishing last-level controls. The stationary replay
used 14,592 final terms and 384 gradient calls across
these grids. A prime-researcher replay lifted the two
quadratic differences bit by bit, independently of the
implicit chart and gradient code. All 36 signed sums
agreed across 32,760 grid evaluations at \(M=8,16\),
ratios two through 64, both parities and three twists.
It used 0.032 CPU seconds after imports.

The nonlinear fixed-parent extension checked five
further signed grids with \(M=8,\ 8\le R\le128\) by
doubling. At \(R=128\) the direct chart sum over 16,384
lifts took 0.128149 CPU seconds, the signed solve
0.000155 seconds and obtaining the anchor 0.000027
seconds. The larger tests at \(l=16,32,64,128,256\)
used the exact magnitude identity as the control.
At 256 bits the solve needed 25 normalized gradient
calls and 32 phase terms, 0.002788 seconds plus 0.000606
for the anchor. This is one direction with a supplied
parent. The residue construction in the scaling control
generates the first seed one bit at a time, which would
also need replacing at very high precision.

## Cancellation still available to a seed-dependent predictor

Let \(K=2^{100000}\). Fix the original seed \(r\), kernel,
signature, and hence the chosen angular event. Consider
the congruence classes in the original affine lattice
modulo \(K\Lambda\) that satisfy the finer dyadic digits.
There are \(K^2\) of the \(K^4\) classes, by the
[dyadic lift calculation](quadratic_reverse.md).
For two admissible lifts write \(\lambda'=\lambda+h\delta\).
Preserving the digits gives
\[
 \lambda\cdot\delta\equiv-(h/2)Q(\delta)\pmod{(h/2)K},
 \qquad \nabla D(\lambda)\cdot\delta\equiv0\pmod K .
\]
Because \(K\mid h/2\), the reduced \(\delta\bmod K\)
run once through the linear tangent plane \(C_0t\).
Indeed if two differences differ by \(K\xi\), preservation
of the first digit string implies
\(\lambda\cdot\xi=0\bmod h/2\), and the odd kernel
relations persist since \(K\) is a unit there. The two
classes are therefore equal. The plane has size \(K^2\).

At a numerator \(w\) in the planar estimate the additional
dyadic phase, up to an odd CRT unit and common translation,
is now
\[
 \frac{-f(h/(2M))\,t^tG_0t+y\cdot C_0t}{K}.
\]
All auxiliary odd masks commute with this averaging by
CRT. The radical of the associated bilinear form has size
\(\gcd(h/M,K)\gcd(2h/M,K)\) by the Smith valuations.
The autocorrelations on the radical are a character and
all others vanish. The squared mean is either zero or
the radical size divided by \(K^2\). Thus the saving
factor on each nonzero frequency is at most
\[
 C(M)=\min(1,\sqrt2\,h/(MK)).
\]
For \(M<8\) the trivial bound suffices. This argument
allows a different angular prediction for every original
seed because only classes **beneath** that seed are
combined. The direct checks generated 6,720 actual
signature leaves, with 5,920 zero and 992 nonzero
frequency tests across the chosen numerators.

### Revised finite bound

Keep the real bin volume fraction \(K^{-2}\) in the
Fourier modulus, and the compatible dyadic fraction
\(K^{-2}\) before applying \(C(M)\). The two cancel
the \(K^{-4}\) in the accepted-start denominator.
A factor \(2^{100}\) covers the remaining normalization.
In detail, the unconditioned volume per \(W\) is below
16 by the projective factor. The denominator exceeds
\(W\rho K^{-4}/(2m\varphi(m))\), with \(\rho>1/16\)
and \(m\varphi(m)<2^{50}\). Even allowing two for
volume padding costs at most 60 bits altogether.

In the planar estimate use
\(MC(M)\le 2^{3/2}H_0/K\) and
\(\sqrt M C(M)\le2^{3/4}\sqrt{H_0/K}\).
At \(y=3070000\), \(\log_2L<24228000\), charge **22**
bits for each logarithmic divisor factor. With the volume
and density improvements alone the error exponent is
\(+49257\). After cancellation the quartic, cubic and
quadratic exponents are \(-6194814,-6182479.5,-18450145\).
Adding \(6144073\) gives \(-38406.5\). The same Selberg
normalization gives \(G>68759.31\). The new probability
caps, rounded upward, are **18.936% at ten**, **37.872%
at nine** and **75.744% at eight** hidden bits. The
calculation still concerns locating prime-bearing cells
by the specified observations.

Run the two linked phase scripts and the updated
[finite bounds](quadratic_spectrum_bounds.py) with the
same command. The signed comparisons used 0.63 CPU
seconds, 0.65 wall seconds and 58,884,096 bytes peak.
Scaling used 0.51 CPU seconds, 0.53 wall seconds and
58,671,104 bytes. The revised projection used 0.27 CPU
seconds, 0.29 wall seconds and 51,281,920 bytes. The
earlier magnitude-only pilot was extra. The remaining
direction count and high-frequency cost still prevent
pricing an exact fixed-start selector.



