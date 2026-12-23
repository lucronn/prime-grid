# One contiguous block of centered representatives per draw

## Protocol · 2026-12-19

The unit calculation motivates **one centered
copy per prime**. Replace the previous six
signed intervals and variable population by
a single interval of exactly \(n\) equally
spaced addresses, all in the same nonzero
class at three. Choose the stride and the
starting strip using only small integers
computed in advance. Test the gain from the
smaller second moment on the identical
[global wheel and level](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md).
The previous masked plan gave 131 calls
including at most 18 after the first odd read.
Seek fewer than 115 calls and a simpler
formal sum. Limit any runtime improvement to
what can actually be measured.

Write \(s=\lceil\log_2(3n)\rceil,\ T'=3nM2^{K-\ell-s}\),
\(X=T'^2\). Cut \(0\le y<T'\) into \(2^a\)
equal slices. In normalized coordinates use
positive magnitudes in \([L/2^b,H/2^b)\) and
their reflection, where \(L\) rounds
\(2^b\sqrt{(2z_{\rm lo}^2-1)_+}\) down and
\(H\) rounds \(2^b z_{\rm hi}\) up. Include
all \(0<|x|<y,\ 0<N=2y^2-x^2<X\).
Each rectangle has width \(v=H-L\) in small
units, giving step \(R=v T'/(n2^b)\) and
one freely sampled address inside the first
of the \(n\) strips. Rank all starts jointly
and retain the exact physical weights, including
any extra positive norms. Allow no period
aliases in the new block. Check the published
proof budget, very small heights, extra large
norms, orientation, Euler factors, right and
left edges, odd progression factors and the
global pair remainder. Give the expected
integer mass and an explicit short word width.

### Price choices before measuring

Use \(b=16,\ a=10,12,14,16\). Compare
\(n=j2^{12}\) for \(j=30,\ldots,64\), and
also \(180224\) at \(a=b=12\) and \(a=b=14\).
Use 82,820,000 and check 82,800,000 at the
winner, 75 reserve days and the existing
86.06894–109.21294 modeled proof and replay
days. Keep .002 total reader risk. Minimize
the sum of starts and worst case binary
descent depth, then the number of table
entries, then maximize the success floor.
Check the preceding number of draws and
the best possible continuous limit for this
one-copy moment bound. Also report the
power-of-two length near the winner for a
single formal product. Verify the price with
independent arithmetic using a second table
construction, separate density and powers.
Include the finite cost of the table and
rank selection. Any full coefficients or
production timings remain to be demonstrated.

### Small proofs of correctness

Use a shorter geometric normalization
\(T'=3nM2^{d+b}\) with \(d=3,\ a=b=2\)
for \(M=1,\ n=2,3,5\). Add small wheel controls
with \(a=b=1,\ M=5,7,\ n=2\) or an equivalent
direct rectangle enumeration if full ideal
counts would be expensive. Check uniform
joint ranks, one covered centered copy of
each appropriate prime, real membership
including the extra slots, and every signed
block and extraction. Compare reflected
coefficients, independent ideal parity,
geometric sums and direct signed reads.
Compare with uniform slice selection as a
negative control, as well as full-period
wrap, lost sign and omitted orientation.
Use deterministic small controls only.

## Result

A fixed length of **180,224** gives 90 independent
starts and at most 18 child queries. The lower
at the registered .002 reader debit is .5000453933
under Dirichlet GRH and the existing proof cost
assumptions. Each query is a contiguous geometric
sum in one signed progression, even on an extraction
path. The block shape and the population, rather
than a new prime heuristic, give the improvement.
The [tilted variant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
has a diagonal height, a bilinear address and the
same request count. Neither has a priced production
evaluator.

### Uniformly ranking the rectangles

Use the [joint wheel and graph](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
with \(K=166490646,\ d=111490646,\ D=2^d,\)
\(M\) of bit length \(\ell=47693\), total survival
\(\delta=.1826444681190756\ldots\) and split
survival \(\delta_s\). Write
\[
 T=2^K,\quad s=\lceil\log_2(3n)\rceil,\quad
 T'=3nM2^{K-\ell-s},\quad X=T'^2 .
\]
At \(a=12,b=16\), the entry for \(0\le i<2^a\)
has \(z_i=i/2^a\) and
\[
 L_i=\left\lfloor2^b\sqrt{(2z_i^2-1)_+}\right\rfloor,\quad
 H_i=\lceil2^b z_{i+1}\rceil,\quad v_i=H_i-L_i .
\]
For \(y/T'\in[z_i,z_{i+1})\), use the two
half-open \(x/T'\) intervals with endpoints
\((L_i,H_i)/2^b\) and \((-H_i,-L_i)/2^b\).
The endpoints in integers are multiples of
\(3DM\), so the reflected boundary convention
never changes membership for the odd addresses.
There is no overlap among the rectangles. They
cover the centered region \(|x|<y,\ 0<N=2y^2-x^2<X\).
Keep every positive physical norm in the cover
even when uncentered or above \(X\). Nonpositive
norms have zero coefficients by the positive
definite [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).

The first strip of each rectangle has width
\[
        R_i=\frac{v_iT'}{n2^b}=3M v_i 2^{K-\ell-s-b}.
\]
Use \(x=x_0+jR_i,\ 0\le j<n\).
Every admissible physical position belongs
to exactly one start by Euclidean division.
Require \(y\) even, \(3\nmid xy\),
\(x_0=1\bmod4,\ x_0^2-2y^2=1-D\bmod2D\)
and \((2y^2-x_0^2,M)=1\). The class at three
is now constant over the entire progression.

Choose a sign and a uniform rank \(0\le u<\sum_i v_i\).
The cumulative table identifies a slice \(i\)
and a unit within its first strip. Choose the
accepted wheel pair, the class of \(y\) modulo
six from 2 and 4, and the class of \(x_0\) modulo
three from 1 and 2. Lift \(y\) by \(6M\), then
combine its oriented root with the address
classes by CRT. The \(v_i\) equal parts of the
strip have length \(3M2^{K-\ell-s-b}\) each.
Lift by \(3DM\) inside the chosen part. The
numbers of height and address lifts in one part
are \(T'/(2^a6M)\) and \(2^{K-\ell-s-b-d}\).
They are exact and independent of the local
residues. This is a mixed-radix encoding of one
uniform rank. A rejection allowance of 128
extra bits suffices as before. The signed cover
area \(C\), measured in units of \(X\), and
population are
\[
        C=\frac{2\sum_i v_i}{2^{a+b}},\qquad
        H_*=\frac{2\delta XC}{9Dn}.
\]
Weighting every slice equally gives a different
distribution. No long square root for a **real**
mask endpoint is necessary. Only the long
dyadic root, CRT, short table, lifts and
arithmetic on the signed progression are needed
to construct a request.

### Read and recovery

For the reflected product at height exponent
\(y/2-1\), multiply its address polynomial by
\[
       V^{-(x_0-1)/4}\sum_{j=u}^{v-1}V^{-jR_i/4}
\]
and take the constant coefficient modulo two.
Use \([u,v)=[0,n)\) first. On odd parity test
the first half of the surviving range and keep
the odd half by subtraction. At most
\(\lceil\log_2 n\rceil=18\) more queries find a
single marked index. All masks have the same
form and sign. An unrestricted cyclic period
\(R_i/4\) could pick up positions outside the
rectangle. For the direct Laurent constant
term a power-of-two period \(T\) suffices since
\(|x|<\sqrt2 T'\) and targets obey \(|x|<T'\).
For the earlier signed linear construction keep
its \(Q=4T\) and use the new start and stride.

The winning length is \(11\cdot 2^{14}\).
A direct geometric product for the initial
length uses 14 binomial factors followed by a
length-11 sum at the resulting step. Alternatively
precompute the dyadic lengths through \(2^{17}\)
using 17 binomial multiplications. The root uses
three shifted blocks at \(2^{17},2^{15},2^{14}\).
Each descendant uses at most 18 shifted blocks.
The step is unchanged on that path. These counts
refer to formal polynomials. Generating the
underlying coefficients is the unresolved cost.

### Why the price falls

The [earlier six-interval law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md)
uses a variable population and charges a second
moment proportional to the average of
\(C_i(C_i-1)\). The new law distributes the real
area among rows of equal length. A centered
copy of each prime in
\([t_0X,X),\ t_0=2^{-128}\) in the class
\(D-1\bmod 2D,\ 1\bmod3\) is guaranteed to be
present. Use the [progression theorem under
Dirichlet GRH](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
With \(T'>T/4\), both endpoint errors divided
by the main term are together below \(2^{-256}\).
For the count \(Z\) of all physical prime
positions above the low threshold this gives
\[
 E Z\ge A=
  \frac{(1-2^{-256})(1-t_0)9n}{4\delta C(2K+1)\log 2}.
\]
Any extra primes cost their full pair debit.
No assumption of independent prime labels is
needed.

For the [global pair bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
condition on sign, slice and the classes modulo
\(3M\), retaining the full width of the first
strip. In units of \(3M\), the two lengths are
\(n2^{K-\ell-s-a},v_i2^{K-\ell-s-b}\). Both
are at least \(2^{K-\ell-36}\), with aspect
at most \(2^{36}\) and log area at least
332,885,834. The boundary exponent becomes
\(-507\) and the second interior exponent
\(-6773\). The first interior exponent is
still below \(-27000000\). These estimates
apply conditionally, so no sum over the number
of slices enters the error. The stride has
no split prime factor outside the wheel since
\(v_i\le65536\). Each distinct index gap is
below \(2^{18}\) in magnitude or at most
\(2^{18}-1\) at the largest width. At most
one split prime over 65,536 can divide a gap.
With \(I=1.197660572,\ \gamma=.6232\cdot.6931/2\)
and \(J_0=82820000\), the unconditional upper is
\[
  E[Z(Z-1)]\le B=
  2\left(\frac{I(65537/65536)}
    {\delta_s\gamma(J_0-40)}\right)^2 n(n-1)+2^{-256}.
\]

### Small heights and composite marks

The old maximum four translates relied on
a positive lower height. This law includes
heights close to zero. For a conjugate pair
of ideals of nonsquare norm \(N=tX\) the
angle bound is
\[
 |2j+\theta|<B(t)=
 \operatorname{arcosh}\sqrt{2/t}/\lambda,\qquad
 \lambda=\log(1+\sqrt2).
\]
The number is at most \(\lceil B(t)\rceil=
\sum_{k\ge0}[t<2/\cosh^2(k\lambda)]\).
The integrated upper is below
\(2+1+2/9+8(.172)^3/(1-.172)<3.272\),
using \((1+\sqrt2)^{-2}<.172\). This bound
also covers all spill positions.

A marked composite has \(N=P u^2,\ u>1\).
For \(u\le2^{160},\ t\ge t_0\), apply the
[cofactor estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
to the at most 66 nonempty norm intervals
from the translate bound. The prime logarithm
is above \((2K-452)\log2\). Allow the existing
Euler upper .00000354 and fewer than
\(2^{320}\) endpoint weights per interval.
For the other cases use shells
\(2^{-j}\le t<2^{1-j},\ 0\le j\le 2K\).
At most \(j+3\) translates and
\(X2^{-j}/(6Du^2)+1\) integer choices suffice
per ideal of norm \(u\). For tiny marks include
\(u=1\) and \(j\ge129\), with
\(\sum_{j\ge129}(j+3)2^{-j}=133\cdot2^{-128}\).
For \(u>2^{160}\) use all shells and the
divisor tail below \(2^{-152}\). The main cost
is below
\[
 \frac{3n}{4\delta C}
   \left(4\cdot133\cdot2^{-128}+8\cdot2^{-152}\right)
      <2^{-96}.
\]
The integer endpoint cost per sum is at most
\((2K+3)^2\,2T'(1+\log(2T'))/H_*\).
Since \(H_*>2^{221490618}\) this and the
GRH endpoint errors are negligible. Charging
66 translates instead of four in the trace
distance exception still gives less than
\(2^{-220}\). Thus one joint per-draw upper
for every false mark, tiny mark, distance
failure and rank rejection is
\[
       f=\frac{9n\cdot3.272\cdot .00000354}
           {4\delta C(2K-452)\log 2}+2^{-80}.
\]
The conditional lower for \(m\) independent
starts is \(1-(1-A+B)^m-.002-mf\). It follows
by \([Z\ {\rm odd}]\ge Z-Z(Z-1)\) and a union
bound for any discrepancy before proof.

### Integer mass and reader allowance

The [physical graph estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
and [area calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md)
give a further check. Physical volume in
\((y,x)\) is constant with density
\(\sqrt2\pi^2/3\) in the four original
coordinates. With the same chart, graph,
three and wheel factors the mean is bounded
by \(\pi^2 L_+ n/(6\sqrt2)\) before boundary
effects, where \(L_+\) is the original local
representation product. The signed staircase
lies in two graphs of monotone endpoint
functions. For mesh movement bounded by
\(e=2^{-20}\) in both normalized coordinates,
the added area per sign is at most \(4e+4e^2\)
by extending the endpoints by \(e\) and
shifting each integral horizontally by \(e\).
This holds even at the jumps. The old cube
diameter bound remains below \(2^{-22}\)
using \(T'>T/4\), and the graph discrepancy
after division is still below \(2^{-11000000}\).
For \(C>.6\) the old product bound gives
\[
 E[\text{integer mass}]/n<
 \frac{72323\cdot3}{2\sqrt2\cdot76736}
         (1+9e/.6)+2^{-11000000}<.999678 .
\]
Here \(76736=65536(1+175/1024)\).
For 90 roots this gives a joint unsigned
overflow bound below .001889 with 33 bits
modulo \(2^{33}-1\), or below .000945 with
34. All children are subsets of their root.
The direct parity form has no such overflow
if evaluated exactly over the binary field.
Any other reader failures and timeouts must
still fit the .002 allowance.

### Directed prices and independent checks

The [scan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.py)
covered 142 choices, eight tied at 108 calls.
The registered table-size tie break gave
\(a=12,b=16,n=180224\). The table has 4,096
64-bit cumulative entries and final sum
83,714,028. It took .000874 M4 CPU seconds to
construct in this run. Use one binary search
with at most 13 comparisons per start. The
area is \(20928507/33554432=.6237181127\ldots\).
The scale \(T'/T=.42602045528\ldots\) gives
\(X>2^{2K-3}\). The [supply bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
in \([X/8,X)\) alone exceeds \(2^{221490614}\)
distinct primes under Dirichlet GRH. The
retained lower endpoint clears 100 million
decimal digits.

| Height bits | Width bits | Length | Level | Starts | Calls | Lower at one fewer | Lower at stated count |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 16 | 180224 | 82820000 | 90 | 108 | .4961727901 | .5000453933 |
| 12 | 16 | 180224 | 82800000 | 91 | 109 | .4998772402 | .5037193983 |
| 14 | 16 | 180224 | 82820000 | 90 | 108 | .4965804511 | .5004544512 |
| 16 | 16 | 180224 | 82820000 | 90 | 108 | .4966824578 | .5005568070 |
| 10 | 16 | 131072 | 82820000 | 98 | 115 | .4977004248 | .5012595884 |

At the registered winner the inputs are
\(A=.0154225066719261,\ B=.0077049010094071,\)
\(f=1.786372874\cdot10^{-7}\) approximately.
The [second implementation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularcheck.py)
counts horizontal columns rather than vertical
slices, and separately recomputes the density,
area, moments and rational powers. Both crossings
agree. In the ideal limit of this particular
bound the signed area cannot fall below
\(\log(1+\sqrt2)/\sqrt2=\sum_{j\ge0}2^{-j-1}/(2j+1)\).
Use 100 terms for a lower bound and relax the
first-moment corrections and every debit except
.002. The resulting gain has the form
\(an-bn(n-1)\), maximized near \(180514.73\).
Even its 89-start lower formula is below .496739.
For \(n\le131072\) the analogous formula at
90 starts is below .473760, and for \(n\le65536\)
even 107 starts give below .387007. Thus 108
calls is minimal within this one-copy moment
formula with worst-case binary extraction.
This comparison does not bound the true success
probability from above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularcheck.py
~~~

The direct control initially allowed \(3\mid x\)
by testing only coprimality of \(N\) at three.
After correcting the selector, all 14,400
starts from the two constructions agreed.
The five shapes included 5,704 centered primes
summed per shape, 18,344 spill slots and 4,239
nonpositive norms. All 6,659 odd starts decoded
in 7,959 child reads. Unbounded periodization
changed 6,819 bits and dropping the negative
sign changed 3,286. All five shapes required
nonuniform slice probabilities. Cost including
the failed check was **.85 M4 CPU seconds**,
.89 summed wall and 32,243,712 bytes peak RSS.

The total input allowance is 301,680 local
wheel digits and at most 19,934,168,130 random
rank bits. Deduct 75 reserve days, two setup
and decoding hours and 86.06894–109.21294
modeled T4-days for deterministic proof and
independent replay. Of 15,612,801–17,612,443
remaining T4 seconds, equal pricing permits
**144,563–163,078 seconds per read** including
rank sampling, the dyadic root, wheel CRT,
all summation, extraction, checks and retries.
These are maximum costs to meet, with no
benchmark of the underlying scalar at this size.
