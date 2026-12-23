# Joint additive observations at two strict powers

## Protocol before checking constants or finite fields · 2026-12-21

Use the [common-witness comparison](gfn_prefix_common.md) with
the first 24 dyadic levels and all odd side projections. The
[previous digit bound](gfn_prefix_digits.md) varied one entry.
The common-witness version left an interval in the center, and
the [strip check](gfn_prefix_strip.md) resolved one ratio at a time.
Test the two **absolute states together** at the same prime,
including every central position, without taking their ratio as
the only observed variable. Use additive characters and elementary
growth in the product of two prime fields. Also allow any single
strict state paired with the common witness.

* Predict a normalized additive discrepancy below \(2^{-100000}\)
  for every nonconstant linear phase of the two states when the
  gap is at most 65,536 bits and contains an appended one. Include
  longer gaps from the initial exponent one and any gap up to
  65,536 where the common exponent divisor in the witness subgroup
  has at most 65,536 bits. Use all 3,600,000 physical rows,
  conditional on each putative prime separately. Require preservation
  of the proof endpoint and the same orders under the full-side
  condition. Target 95,000 simultaneous bits in two contiguous
  windows or 3,000 arbitrary bit positions, with a precise rule
  for clipped high cells. Reject the implication if an exponent,
  energy, growth or rounding inequality fails.
* Check all odd H from 3 through 1,023, all strict pairs and
  dyadic exponents 1, 4 and 9 with the full odd component in the
  group. Check reduced fields 17, 41, 73, 97, 193 and 257 by trial
  division and use the full unit group for powers (1,2), (1,3),
  (2,5), (3,7), (4,9) and (2,2). Include the diagonal failure.
  On these panels compare exact orbit sizes, product-ring pivot
  growth, unit and nonunit collision counts and singleton
  projections. Exercise the dense graph argument separately on
  all undirected graphs including loops on at most four vertices.
  Test both a proper and a full quotient set. Require all exact
  claims and controls to pass.
* Use the previously trial-proved primes 21,317 and 470,597
  with common multiplier three, varying it in the coset of
  index 146 and 14 respectively as in the strip experiment.
  Count joint low two-bit cells of the two actual powers at
  every strict pair, including the zero-append exceptions.
  Report every missing cell count, preserving the split between
  the two fields. These are controls outside the asymptotic
  guarantee, without selection by answers or frequency fitting.
  No new prime labels, target powers, device or cloud runs.

## Result

At **every** covered pair, including the central strip of the
mixed power, all joint prescriptions of 95,000 bits in up to
two windows per state occur, subject to the high-cell condition
below. The count differs from the uniform two-coordinate
prediction by a relative fraction below \(2^{-4830}\).
The same holds for 3,000 scattered positions. One state can
be the common witness itself regardless of distance. Both
states use the same witness throughout the proof chain.

This excludes a forbidden digit cell deduced solely from
the shared power trajectory, orders and projections for all
these witnesses at a fixed prime. The search uses literal
three. A rule relying on that exact value, many observations
outside the pair, or a label-dependent imbalance between
prime and composite candidates requires a separate test.

## Exponents at the same prime

Let \(p=1+(2^s d)^L\) be a prime on the
[physical strip](gfn_shift_four.md#inventory-and-the-shared-calculation).
Write \(M=p-1=2^T W H,\ T=sL,\ L=2^{23}\), with d and H odd,
\(4\le s\le10,\ 2^{332192806}<M<2^{333192839}\).
Use the [same retained and full side products](gfn_prefix_common.md#changing-the-same-witness-throughout)
\(W\mid W_*<2^{369}\). Put \(m=2^{24}W_*,\,U=M/m\).
Use the same X, uniform on \(3(\mathbb F_p^*)^m\), at the
leading one and **every** later multiplier. Since \(2W\mid m\)
the endpoint \(X^{M/(2W)}\) is unchanged. Under the full-side
condition every X has the order of three, so all powers have
their original orders too. The support theorem needs no order
condition on three beyond being a unit.

For two strict prefixes set
\[
 a=\lfloor H/2^j\rfloor,\qquad b=\lfloor H/2^{j-t}\rfloor
 =2^t a+c,\quad 1\le t<j,\quad a>0,\quad 0\le c<2^t .
\]
The pair \((X^a,X^b)\) is uniform on a translate under
coordinatewise multiplication of
\[
 \Gamma=\{(v^a,v^b):v\in(\mathbb F_p^*)^m\},\qquad
 N=|\Gamma|=U/\gcd(a,b,U).
\]
Each coordinate and their quotient have image size
\(U/\gcd(e,U)\) for \(e=a,b,b-a\) respectively.

For a strict prefix \(e=\lfloor H/2^k\rfloor\) write
\(\tau=v_2(e)\), \(g=\gcd(e,\operatorname{oddpart}(U))\).
Since \(\operatorname{oddpart}(U)\mid H\), the positive
remainder \(H-2^ke<2^k\) is divisible by g. Thus
\(2^\tau g^2\le eg<H\). For \(e=b-a\), g divides
\[
 (2^t-1)H-2^j e
 =2^t(H\bmod 2^{j-t})-(H\bmod 2^j).
\]
This is odd, of magnitude below \(2^j\). Thus
\(2^\tau g^2<2^t H\). As \(2\min(T,\tau)-\tau\le T\), we get
\[
 \gcd(a,U)^2,\ \gcd(b,U)^2<M,\qquad
 \gcd(b-a,U)^2<2^t M.
\]
When \(a=1\) use instead \(H-2^{j-t}(b-1)\in(0,2^{j-t+1})\),
giving \(\gcd(b-1,U)^2<2M\) regardless of t.

Allow any t for \(a=1\). Otherwise take \(t\le65536\)
and \(\gcd(a,b,U)\le2^{65536}\), automatic for \(c>0\).
Then \(p/N<2^{65930}\), and the least coordinate or quotient
image size exceeds \(2^{166096403-393-32768}\).
This argument also retains pairs whose intervening bits
are all zero whenever the common divisor is small enough.

## Additive sums on multiplicative orbits

Here is a growth argument for both joint and marginal
frequencies. Let R be \(\mathbb F_p\) or \(\mathbb F_p^2\)
with componentwise operations, \(Q=|R|\), and \(\Gamma\)
a subgroup of the units of size N. Write F for the least
of the two coordinate and quotient image sizes in dimension
two, or for N in dimension one. Suppose
\[
 Q/N^2\le 2^{132000},\qquad
 \min(F,Q/N)\ge 2^{150000000}.
 \tag{1}
\]
Then for any additive character \(\psi\) nontrivial on
each coordinate,
\[
 \left|S(1)\right|<\eta=2^{-100000},\qquad
 S(r)=N^{-1}\sum_{x\in\Gamma}\psi(rx).
 \tag{2}
\]
Here 1 in dimension two means \((1,1)\). Character
coefficients can absorb a fixed multiplicative translate.

### From a large sum to small differences

Suppose \(|S(1)|\ge\eta\), put \(\rho=\eta^2/2\) and
\(B=\{r:|S(r)|\ge\rho\}\). Orthogonality gives
\(\sum_{r\in R}|S(r)|^2=Q/N\), so \(|B|\le Q/(N\rho^2)\).
Connect x and y in \(\Gamma\) when \(x-y\in B\).
This symmetric graph allows loops. Its ordered density
is at least \(\rho\), since averaging \(S(x-y)\) over
the two vertices gives \(|S(1)|^2\) by group invariance.

Call an ordered vertex pair bad if it has fewer than
\(\alpha N\) common neighbors, \(\alpha=\rho^2/64\).
For a random vertex's neighborhood V, the expected
number of bad ordered pairs in V is at most \(\alpha N^2\).
The mean of \(|V|^2\) is at least \(\rho^2N^2\).
Choose V maximizing \(|V|^2-16\,\#\mathrm{bad}(V)\).
Then \(|V|\ge\rho N/2\), with at most \(|V|^2/16\)
bad pairs. Keep the vertices A of V having at most
\(|V|/4\) bad partners in V. Write \(a_0=|A|\ge\rho N/4\).
Any x,z in A have at least \(|V|/2\) possible midpoints
in V good for both. This gives at least
\(\rho^5N^3/2^{14}\) four-edge walks from x to z.

For each element of \(A-A\) fix one pair of endpoints.
Its walks give distinct quadruples in \(B^4\) summing
to that element, since the start and the differences
determine the walk. Consequently
\[
 |A-A|\le K a_0,\qquad
 K=2^{16}\max(1,Q/N^2)^4\rho^{-14}.
 \tag{3}
\]

### Popular dilations and a large sum of sets

Pick \(u\in A\) so that
\[
 G=\{g\in A/u:|A\cap gA|\ge a_0^2/(2N)\}
 \quad\text{has size at least }a_0/2.
\]
Indeed each g occurs as a quotient of members of A
exactly \(|A\cap gA|\) times. At most half the ordered
pairs have unpopular quotient, so such a denominator exists.

Use the Ruzsa triangle inequality
\(|C-D||E|\le |C-E||E-D|\) for nonempty E. This follows
by fixing one representation of each difference and
inserting all possible intermediate elements of E.
With \(E=A\cap gA\), for each \(g\in G\)
\[
 |A-gA|\le L_0 a_0,\qquad L_0=8K^2/\rho.
\]
Here multiplication by g is injective. We also need
\(|3A-2A|\le K^5a_0\), where integer coefficients
denote repeated sumsets. For completeness choose nonempty
\(Y\subset A\) minimizing \(\kappa=|Y-A|/|Y|\le K\).
For any finite C, add translates \(Y+c\) one at a time.
If the overlap with earlier translates is \(Y'+c\),
the overlap after subtracting A contains \(Y'-A+c\),
of size at least \(\kappa |Y'|\). Thus each increment
after subtracting A is at most \(\kappa\) times the
original increment. Iteration gives \(|Y-iA|\le K^i|Y|\).
The triangle inequality with intermediate Y proves the claim.

If \(|A-rA|\le J a_0\), a maximal disjoint packing of
the translates \(A-rx\), \(x\in A\), covers \(rA\) by
at most J translates of \(A-A\) after taking differences.
Consequently for any two such scalars r,s,
\(|A-(r\pm s)A|\le J^2 K^5 a_0\).
Set \(D=L_0^2 K^5\). Every difference \(g-h\) of G
has this bound with multiplier D. Form
\[
 \mathcal R=\{(g-h)/(i-j):g,h,i,j\in G,\ i-j\text{ a unit}\}.
\]
For \(r\in\mathcal R\), scale by the unit denominator and
insert A in the triangle inequality to get
\(|A-rA|\le D^2 a_0\). Therefore for every
\(r\in\mathcal R+\mathcal R\),
\[
 |A-rA|\le D^4K^5 a_0=2^{24}K^{41}\rho^{-8}a_0. \tag{4}
\]

### Why the product ring forces growth

There is a unit difference in G, as at most \(2N/F\)
points share any coordinate with a given point. In
dimension one this argument just excludes the point itself.
Thus \(\mathcal R\) contains 0 and 1. In dimension two it
also contains a nondiagonal point. Otherwise, fixing a
unit denominator, all G lie on one affine line. A line
through the origin has at most \(N/F\) group elements by
the quotient projection. A horizontal or vertical line
has the same bound by a coordinate projection. Every
other line meets \(\Gamma\) in at most \(1+\sqrt N\)
points. Indeed a nonidentity coordinatewise dilation
cannot preserve such a line, and thus each nonidentity
quotient of points on it occurs at most once. All these
sizes are smaller than \(|G|\ge\rho N/8\) by (1).

If \(\mathcal R\) is closed under addition it is all R,
since p is prime and the listed elements span R.
Otherwise choose \(r\in(\mathcal R+\mathcal R)
\setminus\mathcal R\). In this latter case collisions
\(x-ry=x'-ry'\) on \(G^2\) require \(y-y'\) a nonunit.
There are at most \(2|G|^2N/F\) such ordered collisions
for any r, by fixing x,y, choosing \(y'\) sharing a
coordinate with y and solving for \(x'\).
In the full-ring case choose r uniformly. The additional
expected collisions with unit difference are at most
\(|G|^4/Q\), since each tuple determines one r. Hence
in either case some r covered by (4) satisfies
\[
 |A-rA|\ \ge\ |G-rG|\
 \ge \frac{|G|^2}{3\max(N/F,N^2/Q)}
 \ge \frac{a_0\rho}{48}\min(F,Q/N).
 \tag{5}
\]
The first inequality uses \(uG\subset A\), the next
Cauchy–Schwarz on representation counts. Inequalities
(4) and (5) contradict (1), as verified below.

## Applying the bound to the states

The exponent estimates imply (1) for the two-coordinate orbit.
For a frequency supported on just one coordinate use its
one-dimensional image instead, of size \(N_1>\sqrt M/m\).
Then \(p/N_1^2<2^{788}\). If \(p/N_1\ge2^{150000000}\)
use (1). Otherwise orthogonality and the \(N_1\) equal
coefficients in its nonzero frequency orbit give the bound
\(\sqrt p/N_1<2^{-16096403}\). The exact p lower bound
gives the strict inequality. The same alternatives apply
to a single quotient using \(p/N_1^2<2^{66324}\).

Thus (2) holds at **every nonzero** joint frequency. Taking
an invertible affine transform of the pair preserves the
bound, since its transpose permutes these frequencies and
translation changes only the phase. This includes linear
combinations and the multipliers from field rotations.

### Additional consequence for two monomials

On the same pairs one may replace the two states by two
Laurent monomials in them. Take linearly
independent integer rows \((u,v)\) of absolute entries at most
\(2^{30}\). For each row and their difference require
\[
 u(H\bmod 2^j)+2^t v(H\bmod 2^{j-t})\ne0,\qquad ua+vb\ne0 .
\]
To see this, write \(e=ua+vb\). The first expression is
\((u+2^t v)H-2^j e\), of magnitude below \(2^{j+32}\)
and divisible by the odd divisor g of e used above.
As \(|e|<2^{t+32}H/2^j\), the same argument gives
\(\gcd(e,U)^2<2^{t+64}M\). The common divisor of the two
new exponents with U increases by a factor of at most the
absolute determinant, at most \(2^{61}\), by the adjugate
identity. Thus \(p/N<2^{65991}\), and even the smallest
image size exceeds \(2^{166096403-393-32768-32}\).
For \(t\le65536\) these still satisfy (1), with the one-dimensional
argument using \(p/N_1^2<2^{66388}\). For larger gaps from
\(a=1\) put \(k=j-t\) and require instead of the first
remainder condition that \(v(H\bmod 2^k)-2^ku\ne0\).
This equals \(vH-2^ke\), of magnitude below \(2^{k+32}\),
while \(|e|<2^{32}H/2^k\). Now \(\gcd(e,U)^2<2^{64}M\).
For instance one can jointly
read the earlier state and the ratio of the later to the
earlier state for every covered pair with \(c>0\).
For their difference of exponents the only new remainder
is \(2(H\bmod 2^j)-2^t(H\bmod 2^{j-t})\). For \(t>1\)
its terms have different 2-adic valuations, and for \(t=1\)
the appended one makes the remainder \(2^j\).

### Digit cells and other linear observations

Use canonical representatives in \([0,p)\). For each
coordinate i prescribe \(b_i\) distinct bits whose matching
set has size at least \(p\,2^{-b_i-1}\). This follows if
the top bit is free or zero. If it is one, check the count
in \([0,p)\) explicitly since the high cells can be clipped.
The [window Fourier estimate](gfn_prefix_digits.md#fourier-cost-of-an-interior-window)
gives absolute normalized Fourier sum below
\(2^{28(1+w_i)}\) for \(w_i\) contiguous windows on one
coordinate. This expands each window in its own binary
period, multiplies the phases, then completes to the prime
period only once per coordinate.

The uniform-plane mass is at least \(2^{-b_1-b_2-2}\).
The constant coefficient contributes exactly that plane's
actual mass. By (2) the sum of all other contributions in
absolute value is below \(2^{-100000+28(2+w_1+w_2)}\).
For 95,000 bits in at most four windows total, the error
relative to that mass is below \(2^{-4830}\). For 3,000
arbitrary bits use \(w_1+w_2\le3000\), giving \(2^{-12942}\).
Multiplying by U counts the matching witnesses. These are
counts at each fixed prime, without any randomness assumption
about its particular base-three trajectory.

One may also test several affine forms in the two coordinates.
If the resulting cell on the uniform plane has mass \(\delta\),
and the individual tests have absolute Fourier sums \(L_i\),
the absolute error is below \(2^{-100000}\prod_i L_i\).
Indeed all frequency combinations adding to zero in the plane
give its exact mass, even when the forms are dependent.
Adaptive tests use the forms and answers fixed on that path.
The path must fit the stated two-coordinate model throughout.

## Finite replay and costs

The growth calculation gives \(\log_2 K\le3328030\).
The upper bound (4) divided by \(a_0\) costs at most
138,049,262 bits, whereas (5) requires more than
149,799,993 bits. The [checker](gfn_discovery_prefix_digits.py)
verified 44,538 exponent/shift triples including 9,252 zero
appends and 10,758 starts at one. It checked 1,098 undirected
graphs with loops allowed, 108 coordinate or quotient images,
30 proper pivots and nine full-ring collision cases. Six
diagonal controls violate the required quotient-image size.
An initial control counted a diagonal subset only when its
ratios were also closed under addition. Classifying lines
before testing closure fixed the control. The full-ring case
uses all four units in the product of two fields of order three.

| Prime | Witnesses | Zero append pairs | Other pairs | Missing joint low two-bit cells |
| ---: | ---: | ---: | ---: | --- |
| 21,317 | 146 | 6 | 9 | (0,3) only at powers (2,18) |
| 470,597 | 33,614 | 19 | 72 | None |

Both fields lie outside the quantitative guarantee. An
independent reviewer reproduced the literal low-bit panels by
recurrence, the exponent counts and the arithmetic bounds,
and checked 180 further collisions via difference histograms.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_prefix_digits.py
~~~

The two low-priority M4 invocations used .42 CPU / .44 summed
elapsed seconds, peak RSS 21,069,824 bytes. The final replay
used .32 CPU / .33 elapsed. Independent checks used 1.10 CPU /
1.13 elapsed and peak RSS 41,779,200 bytes. No physical powers,
accelerator work, training or inference. The method rejects no
literal candidate, so grants 0% savings and 1× speedup against
the [funded 50% schedules](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years. They include
screening, primaries, recovery, proof and independent replay
under the nominal / .99 assumptions. The next direct test is
joint additive information with a multiplicative sign on the
same two states, or a condition distinguishing literal three
within its compatible witness class. A purely digit-based rule
would need a fresh matched comparison against composites before
it receives any ranking credit.

## Cyclic witness parameter · follow-up protocol before the checks

Keep both strict powers and the original exponent conditions.
Test whether a multiplicative character weight on their orbit
retains the same additive estimate. Preserve the common-witness
comparison and condition further on one coset of index I in
the cyclic witness subgroup. In that coset inspect the binary
digits of its cyclic parameter. Predict that if the index costs
\(\log_2 I\) bits, up to 60,000 bits including that cost can
coexist with up to 30,000 ordinary joint state bits. Use up
to two windows on each coordinate and the earlier high-cell
condition. Check whether a witness subset of comparable or
greater density alone would give the same result.

On the trial-prime panels 17, 41, 73, 97, 193 and 257 take the
first primitive multiplier by complete positive enumeration.
Use the full unit group, powers (1,2), (2,5), (4,9), (2,2),
additive frequencies (1,0), (0,1), (1,1) and cyclic frequencies
0, 1, 2. Compare the squared weighted sum against the average
of **unweighted** sums at differences, and check nontrivial
kernel cancellation and rotation. For every divisor I verify
the lifted Fourier formula on the last coset, keeping even
local indices. Check the density counterexample on all six
fields. Reject an identity on any normalized discrepancy
above \(10^{-10}\). No new candidate samples or tuning.

### Character weights keep the full additive estimate

For a multiplicative character \(\chi\) on \(\Gamma\), the
same threshold \(\eta\) in (2) applies to the absolute mean of
\(\chi(x)\psi(x)\). Indeed with \(S\) still **unweighted**,
\[
 \mathbb E_{x,y\in\Gamma}\chi(x/y)S(x-y)
 =\left|\mathbb E_{x\in\Gamma}\chi(x)\psi(x)\right|^2.
\]
Expand S and multiply both x and y by its summation variable.
The quotient is unchanged. The modulus of the left side is
at most the mean of \(|S(x-y)|\). A large weighted sum thus
gives precisely the same graph density, while the spectrum
bound continues to use S. In the large scalar-image case,
orthogonality is unchanged by weights of modulus one, and
the coefficients along a frequency orbit differ by phases.

Write \(X=3h^n\), where h generates the witness subgroup of
order U and \(n\in\mathbb Z/U\). The map to the underlying
orbit is a surjective homomorphism after removing the fixed
translate. A cyclic character on n sums to zero on every fiber
if it is nontrivial on the kernel. Otherwise it descends to
the image and the preceding argument applies. This works for
the pair or the one active coordinate of a marginal frequency.
When both state frequencies vanish every nonconstant cyclic
character sums to zero exactly.

### Conditioning on a subgroup and a parameter window

For **any** \(I\mid U\) restrict \(n=c+I k\), with k of period
\(V=U/I\). Every coset of the subgroup of index I occurs this
way. Lift a local test f of k by zero elsewhere. Its normalized
Fourier coefficient at j is
\[
 I^{-1}\exp(-2\pi i cj/U)\,\widehat f_V(j\bmod V).
\]
Thus the absolute Fourier sum is unchanged and its mean is
divided by I. This remains true under an invertible affine
relabeling of k. The window completion argument uses geometric
sums and also holds for composite periods.

Let \(\delta_i,L_i\) be the local densities and absolute
Fourier sums for k and the two states, indexed 0, 1, 2.
The number of matching witnesses is
\[
 \frac U I\prod_{i=0}^2\delta_i\,(1+\theta),\qquad
 |\theta|\le 2^{-100000} I\prod_{i=0}^2(L_i/\delta_i).
\]
Thus support follows whenever \(I\prod_i(L_i/\delta_i)
<2^{100000}\). With the stated high-cell conditions and
two windows on each coordinate, \(\log_2 I+b_0\le60000\)
and \(b_1+b_2\le30000\) give **relative error below**
\(2^{-9745}\), since \(100000-90000-3-28\cdot9=9745\).
Each individual coset satisfies the estimate.

Density alone fails. On the pairs starting at exponent one,
take all n for which X has an even canonical representative.
Since U is even, negation pairs X with \(p-X\) in the same
coset. This subset has size exactly \(U/2\) and eliminates
the other bit.
The singleton \(n=0\) fixes literal three and falls outside
the support inequality as well.

The extended replay passed 216 weighted identities, 50 kernel
cancellations and 7,408 lifted coefficients at 60 indices.
The largest normalized numerical error was below
\(1.071\cdot10^{-15}\). Even X had density one half in the
six full-group controls, with normalized amplitude above one
half at frequency \((p-1)/2\). An independent calculation
matched the twists, fibers and all 7,408 lifted coefficients,
checked 648 orbit scalings and 1,344 additional coefficients
at indices two and four with a different local digit, and
found maximum residual below
\(6.68\cdot10^{-16}\). The new complete run used .40 M4 CPU /
.42 elapsed seconds, peak RSS 19,447,808 bytes. Independent
checks used .22 CPU / .25 elapsed, peak 17,711,104 bytes.
No additional prime-test spending or savings.
