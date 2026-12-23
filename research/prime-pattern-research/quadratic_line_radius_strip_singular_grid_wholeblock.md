# A whole raw cell with a proof path at every position

## Protocol · 2026-12-19

Avoid assigning a separate prime to each unwanted address
in the [four-target construction](quadratic_line_radius_strip_singular_grid_isolate.md).
Use **both signs of the sparse coefficient** and raise
\(k\) by 20 to make the entire cell eligible by size.
At \(k=166096422,\ W=2112,\ d=k-W,\ b=9+18u\)
for a uniform 2040-bit \(u\), take every signed representative
\[
         x_j=1+b2^{d-1}+9j2^{k-25}.
\]
Predict exactly 21,090,281 positions in this complete raw
signed color at depth \(k-24\). Require one sparse proof
criterion for every address and every deeper child. Compare
with the seven-position case, an off-by-one endpoint and
the minimum height. Test all actual positive positions
on two toy families with small lags, including negative
signed representatives, child parities, ordinary square
impostors and exact primality. No target powers.

Compare two through five independently sampled entire cells
using the [two aggregate prime moments](quadratic_line_radius_strip_singular_grid_pairscan.md)
with 1% adverse tolerance. No pre-sieve will be assumed
inside an answer. Estimate the fixed-square prime-density
ratio and check its local factors on small prime powers.
Independently budget a mean of .03 false ordinary marks
per block and .002 total query error. Require a conditional
floor above 50% with at most 28 raw answers, including the
last block by default. Bound the price of each answer with
one failed or successful proof and one replay reserved.
Identify the operation that would make the plan possible.

## Keeping the entire cell

Set \(H=2k+3=332192847\), \(D=2^d\), and
\(w=1+bD/2\). Let \(x\) represent either sign of a positive
position, normalized to one modulo four. The signed color
of \(w\) is \(x=1\bmod36\), and equality of squares through
\(s=k-24\) requires \(x=w\bmod2^{s-1}\). Combining these
conditions gives **exactly** \(x=x_j=w+9j2^{k-25}\).
For all starts \(0<w/2^k<2^{-60}\). Put
\[
 J=\left\lfloor 2^{25}\sqrt8/9\right\rfloor=10545140.
\]
The [interval replay](quadratic_line_radius_strip_singular_grid_wholeblock.py) verifies
\(9J/2^{25}+2^{-60}<\sqrt8<9(J+1)/2^{25}-2^{-60}\).
Consequently \(-J\le j\le J\) and each raw cell has
\(T=21090281\) distinct labels. Distinct starts give
disjoint cells since the range of \(w\) is shorter than
one step. Independent sampling with replacement is allowed.

The minimum normalized label is at least
\(8-(9J/2^{25}+2^{-60})^2>9.48177\cdot10^{-7}\) in
units of \(2^{2k}\). At this height even that endpoint
clears \(10^{99999999}\) by more than 17.82 binary digits.
At the old minimum height even the upper endpoint
bound from \(8-(9J/2^{25}-2^{-60})^2\) falls short
by more than 22.17 binary digits. The independent
review prompted this separate upper-bound check.
The next offset is outside the positive range at either
height. Every label has square coordinate one through
\(d\), so the [proper-order exclusion](quadratic_line_radius_strip_singular_grid_order.md)
applies to the whole cell. Every extra bit of the square
coordinate partitions these signed integers by the next bit
of \(j\), since \(x_j+x_i=2\bmod4\). Thus one more raw
cell reading gives one child, with the other determined by
the parent. After 25 such splits each nonempty cell is a
singleton. This generalizes the [seven-position list](quadratic_line_radius_strip_singular_grid_deeppath.md),
which used both physical signs and fixed square one at \(k\).

### Short proof for every address, including the negative ones

Put \(b_j=b+9j2^{W-24}\), an odd nonzero **signed**
integer, and \(A_j=2^{2W+5}-b_j^2\). The endpoint bound
gives \(|b_j|<2^{W+3}\) and \(0<A_j<2^{2W+5}\).
Here \(x_j=1+b_jD/2\) and
\[
 N_j=2^H-x_j^2=c_jD-1,\qquad c_j=A_jD/4-b_j .
\]
All \(N_j=7\bmod24\). Since \(A_j=3\bmod4\),
\(\operatorname{dist}(c_j,D\mathbb Z)\ge D/4-|b_j|> D/8\).
Also \(c_j<2^{2W+3}D\) by expanding the square, so
\(\lfloor(c_j-1)/(D-1)\rfloor\le2^{2W+3}\le D/16\).
The [opposite-trace theorem](quadratic_line_radius_strip_singular_grid_sparseproof.md)
therefore applies with either sign of \(b_j\). The prime
condition is precisely
\[
           V_{A_j2^{2d-3}}+V_{|b_j|2^{d-1}}=0\bmod N_j.
\]
For the two short indices \(m=\operatorname{bits}(A_j)
+\operatorname{bits}(|b_j|)-2\le3W+6\). The primary and
polarized replay paths each use at most \(H+7W+13\) square
equivalents and \(H+19W+38\) linear operations. At 6.6899224
ms per square and 0–1 ms per linear operation this gives
25.7227–29.5681 days per path at the assumed T4 rate.
A mark still needs this final test.

## Modeling actual prime counts and square impostors

For fixed \(j\), \(u\mapsto x_j\) is invertible modulo
each prime above three. The one-position singular constant
is the same \(C\in(3.6999,3.7003)\) as before. At a fixed
prime the two forbidden roots translate in \(j\) by an
invertible multiple of the displacement in \(u\). The
[wheel mixture](quadratic_line_radius_strip_singular_grid_shortscan.md) therefore bounds
the sum of local pair factors through \(B=2^{45}\)
without any physical sieve. Above \(B\) a collision at
distance \(h\) requires \(p\mid(9h)^2-2^{55}\) by
squaring \(9h2^{k-25}\) and equating to \(4\cdot2^H\).
For \(0<h<T\) that integer is nonzero of magnitude below
\(2^{55}\), permitting at most one such prime. The older
\(1+3\cdot10^{-12}\) bound is conservative.

Apply the [moment hypotheses](quadratic_line_radius_strip_singular_grid_pairscan.md) with
\(A_-=3.6999/(H\log2)\),
\(A_+=3.7003/(99999999\log10)\) and 1% tolerance.
For actual prime count \(Z\) this assumes
\[
 \mathbb E Z\ge.99T A_->.3354994,\qquad
 \mathbb E[Z(Z-1)]\le1.01A_+^2(T^2+T/.0665848^2)
                   (1+3\cdot10^{-12})<.1160202 .
\]
In particular the probability of odd prime count is at
least \(p=.21947934\) using the unrounded bounds.
These are unproved assumptions on whole cells. The wheel
is used solely to calculate the local factors.

### Fixed square cofactors

Write \(F\) for the count of composite ordinary marks.
They are \(Pz^2\) for a prime \(P\), \(z>1\), with
\(v_P(z)\) even. For fixed odd \(z\) coprime to three,
all its prime factors must split, \(q=\pm1\bmod8\).
There are \(2^{\omega(z)}\) root classes modulo \(z^2\).
On any one of them set \(u=u_0+z^2v\). At \(q\mid z\),
\[
 N_j(u)/z^2=N_j(u_0)/z^2+N'_j(u_0)v\bmod q .
\]
The derivative is a unit. Hence the quotient has **one**
forbidden class, giving the factor \((q-1)/(q-2)\)
relative to the original two-root law. Dropping this
factor would lose \(6/5\) at seven. The fixed-\(z\) limiting
weight is \(2^{\omega(z)}z^{-2}\prod_{q\mid z}(q-1)/(q-2)\).
Summing formally, the false-to-prime ratio is
\[
 R=\prod_{q=\pm1\bmod8}\left(1+\frac2{(q-2)(q+1)}\right)-1 .
\]
An independent prime-researcher derived the accelerated
version, with split and inert referring to \((2/q)\),
\[
 1+R=\frac{\pi^4}{64\sqrt2}
 \prod_{\text{split }q}\left(1+\frac{2q-1}{q^3(q-2)}\right)
 \prod_{\text{inert odd }q}(1-q^{-4}).
\]
Indeed extract \((1-1/4)\zeta(2)L(2,\chi_8)\) from the
Euler product. Pairing the residues modulo eight in the
partial fractions of \(\pi^2\csc^2(\pi x)\) gives
\(L(2,\chi_8)=\pi^2/(8\sqrt2)\). Above \(M=2^{17}\)
the remaining multiplier is between \(1-1/(3M^3)\) and
\((1-1/(M(M-2)))^{-1}\), by comparison with the full
integer tails. Independent outward rounding and the
128-bit interval calculation give
\[
       .06999124398180<R<.06999124404409 .
\]
The direct product through 65,536 also encloses this value.
The implied leading-order false mean is about .0237.
The limiting calculation omits the finite logarithm change,
large varying \(z\), and possible nonuniformity of a prime
model on these progressions. It gives no unconditional
bound on \(\mathbb E F\). Use the separate **assumption**
\(\mathbb E F\le f=.03\) per cell in the schedule.

## Schedule on raw parities alone

Take independent starts. Query ordinary parity until an odd
answer or the last block, which is taken by default. Bisect
that block with the 25 raw child readings. An odd block
with \(F=0\) gives a prime when all readings are correct.
Charge .002 total probability of any error along the
adaptive path. With \(m\) blocks a first floor is
\(1-(1-p)^m-mf-.002\). For a tighter bound, charge a
block with \(F>0\) as an immediate failure even if it
would have been skipped. The clean odd chance \(g\) is
at least \(p-f\), and the failure chance \(h\) at most
\(f\). Given future success \(v\), the current lower
bound \(g+(1-g-h)v\) is increasing in \(g\) and decreasing
in \(h\). Start from zero and iterate to obtain
\((1-(1-p)^m)(p-f)/p-.002\). The last default block
can waste a proof on all-even runs. This is charged.

| Blocks | Maximum raw answers | Union-bound floor | Sequential floor |
| ---: | ---: | ---: | ---: |
| 2 | 26 | .3287875 | .3353718 |
| 3 | 27 | .4324970 | .4508050 |
| 4 | 28 | .5068601 | .5409030 |
| 5 | 29 | .5583176 | .6112263 |

The four-block plan requires **28 whole signed-color
answers**. Each is on a complete raw residue class, including
all composites, square cofactors and all positions in its
geometric range. No trial-screen mask, digit truncation or
membership test on a learned shortlist is needed in a query.
Reserve 75 days for setup, generation, validation, retries
and overhead, then 51.45–59.14 days for a proof and independent
replay. This leaves **8.24–8.52 days per answer on average**,
including representation and decoding. The schedule is a
conditional target. There is no priced method to compute
even the initial answer at \(s=166096398\), and the moment
and false-count assumptions remain unverified. An explicit
dyadic table would have \(2^{166096395}\) indices per channel.
The [scalar obstruction](quadratic_line_radius_strip_singular_grid_depthroute.md)
applies to that precision.

### Controls and reproduction

At \((W,k-s)=(9,4),(11,5)\) use four small origins
per case. Independent positive-square enumeration matched
all 81 and 164 signed positions respectively, including
40 and 80 negative coefficients. Both trace paths agreed
with proved primality on all 245 labels. There were 5
and 12 primes, and zero and one ordinary impostor. The
621 child bins passed all partition and parity checks.
Direct lifting at the split primes through 97 confirmed
22 simple-root transitions from two roots to one on the
divided polynomials. Neither the counts nor the false
ratio were fitted to the toy labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_wholeblock.py
~~~

Three nice-19 M4 runs used .39, .36 and .35 CPU seconds,
1.22 summed wall seconds and peak RSS 41,402,368 bytes.
The independent constant enclosure used 10 ms V8 wall
time. No target powers, production sieve, training,
GPU or cloud.
