# One short displacement for a full geometric row

## Protocol · 2026-12-19

Compare the [23 independent shifts](prime_moment.md)
with one arithmetic progression of \(n=2^{24}\)
positions, the entire progression inside the same
certifiable interval. Use ordinary parity with one
fixed wheel throughout. Try one 72-bit reply on a
single binary product, three odd power sums in a
degree-24 field, and at most one proposed proof with
independent replay. Charge a collision of the first
and last address in full, including the chance of
an ordinary extra mark. Keep no prior exclusions.
Use the pointwise lower \(Z(4-Z)/4\) for one to
three primes and a pair estimate derived before
the transfer. Compare to the two-mark guarantee
using first and second moments alone.

Keep \(K,m,A,Y,X\) of the signed proof grid. Set
\(L=\lfloor Y/2^{40}\rfloor,\ C=2^{51},\
Q=2^{24}-1\). Draw a prime \(r\in(2^{190},2^{191})\)
uniformly, then a uniform \(1\le b\le\lfloor r/C\rfloor\)
with \(b=1\bmod Q\). Put \(s=m\lfloor CLb/r\rfloor\)
and \(u=Xb-rs/8\). Use \(N_i=A+is\).
Require a real-frequency bound for the actual rounded
slope, full prices for the one displacement and
power, and the exact number of probes to invert
the mask by shifts of the binary product on the
entire circle. Test an alternative inverse on the
actual short physical window. A small response, a
short inverse, or a small number of distinct masks
alone does not suffice for the acquisition test.

On small instances compare direct positive norm
counts to the literal polynomial at the target.
Check all short supports, the endpoint collision,
the wrong period and a mistaken cancellation of one
mask factor. For the physical parameters verify the
finite-field polynomial and the rational probability
bounds with directed comparisons. Charge actual
coefficient work separately from setup. Stop scaling
if the analytic term count alone exceeds the budget.

### Additional checks following the first pass

The short row passes the probability check. The
formal inverse uses a long geometric sum on an
arbitrary field tape. Re-test it when the hidden
data are **binary**, as they are for actual norm
parity. Use two consecutive legal anchors and
take advantage of the last coefficient being
different from one in the degree-24 field. Determine
exactly which outgoing and incoming bits can be
found this way, the probability that both anchors
are valid, and whether a short set of individual
positions also determines the original response.
Check all binary words and all linear dependencies
in miniature. Separate legal-anchor operations
from probes of a zero-extended tape.

Also try increasing the stride range by \(2^{20}\)
while keeping the wheel, origin and \(n\) fixed.
Retain the restriction on \(a+i\Delta\) in the
uniform integral, and pay the Fourier one-norm of
the start interval in the grid transfer. Compare
against the original enlargement charge. Try a
half-interval positive minimum, using a common
even scale and exactly half the possible length
in the grid calculation. Test the transfer and
the actual translated endpoints at toy scale.

### Optimizing the number of slots before the second run

For length \(l<n\) the same short displacement
gives the factor \((1+z^{lu})/(1+z^u)\) if the
denominator is a unit. The coefficient lower
bound is quadratic in \(l\). Maximize it over
integer lengths below \(n\). Within 128 of its
vertex search in decreasing order of the bound
for a length where the two intervals of 36 monomials
starting at 0 and \(l\) have full binary rank
modulo the public polynomial. Compare with the
full power of two, where the first and last tags
coincide. Full rank would give 72 individual
boundary parities from two 72-bit aggregate reads,
including even cancellations. Verify the binary
rank by both elimination and polynomial identities.
Quantify the cost and failure of each direction
on arbitrary binary tapes. No extra probability
credit from decoded boundary bits.

## One binary remainder for a complete row

Use \(H=332192808=2k,\ X=2^H,\ d=164585019,\)
\(S=2^{d+1},\ m=SW,\ K=2^{k+450}\), with the
odd primorial through \(2^{20}\), and \(Y=\lfloor
X/(256m)\rfloor\). Take the [signed-proof origin](prime_cache_compat.md)
with fixed unit targets, \(A=A_0+ma\), \(0\le a<K\)
uniform. Two random slope laws use the same
\(n=2^{24},\ Q=n-1\) and a uniform prime
\(2^{190}<r<2^{191}\). Choose \(b\) uniformly
in the indicated open interval subject to
\(b=1\bmod Q\), independently of the anchor.

| Law | \(C\) | \(J=\lfloor8X/(Cm)\rfloor\) | Range of \(b\) | Uniform comparison for \(\Delta\) |
|---|---:|---:|---:|---:|
| Narrow | \(2^{51}\) | \(\lfloor Y/2^{40}\rfloor\) | \((0,r/C)\) | \([0,J)\) |
| Wide | \(2^{32}\) | \(\lfloor Y/2^{21}\rfloor\) | \((r/C,2r/C)\) | \([J,2J)\) |

Use
\[
 \Delta=\lfloor CJb/r\rfloor,\quad s=m\Delta,\quad
 N_i=A+is,\quad 0\le i<l\le n,\quad
 u=Xb-rs/8.
\]
The rounded slope is positive, also for the
smallest narrow numerator, because \(CJ>r\).
Thus all labels are distinct. In the wide law,
\(ns<X/16\) and \(ns>X/32-nm\). The narrow
upper bound is \(X/2^{24}\). All labels still
lie in \((3X/4,7X/8)\), with exactly 100 million
digits and the same wheel and proof conditions.
Each fixed slot admits \(K\) distinct anchors.

Let \(\beta\) be the element represented by 2
in the existing polynomial-basis degree-24 field
with modulus \(T^{24}+T^4+T^3+T+1\). It has
order \(Q\) by the [field check](prime_moment_row.py).
Take the product \(g(T)\) of the three minimal
polynomials of \(\beta,\beta^3,\beta^5\). The
three orbits are disjoint since the exponents
have distinct gcds with \(Q\), and each has
size 24 since \(Q/5>2^{12}-1\). Its bit vector
with the low coefficient first in significance is
**0x113b16dd4c65c9743f5**, of degree 72 and
weight 39. In the *binary* quotient \(g(z^X)=0\)
form
\[
 R(z)=
 \left(\sum_x z^{r(4x^2-4)/8}\right)
 \left(\sum_y z^{r(3y^2-3)/8}\right)
 \frac{1+z^{lu}}{1+z^u}.
                                                        \tag{1}
\]
The positive odd terms are individually clipped
below \(7X/8\) in physical norm units. The last
factor is the finite polynomial \(\sum_{i<l}z^{iu}\).
At \(l=n\) it equals \((1+z^u)^{n-1}\).
It also permits exact division in this quotient.
Indeed every prime divisor of
\(Q=3^2\cdot5\cdot7\cdot13\cdot17\cdot241\)
divides \(W\), so \(u\equiv Xb\) is nonzero
at every such prime. The element
\((1+z^u)^X=1+(z^X)^u\) is a unit by the
three root orders. This establishes existence
of a rational representation without making
the division free.

### Exact response

Write \(r(A-7)/8=tX+v,\ 0\le v<X\).
Collect the 72 binary coefficients at
\(v+jX,\ 0\le j<72\), as one polynomial
\(B(T)\) with \(T=z^X\). Terms at other
residues modulo \(X\) cannot mix into them
under \(g(z^X)\). A contributing term must
satisfy \(4x^2+3y^2=A+is\bmod8X\), since
\(r\) is odd. Clipping forces equality and
the exact winding is \(t+ib\). Thus the read
satisfies
\[
      T^{-t}B(T)=\sum_{i<l} f(N_i)T^i\bmod g(T),
                                                        \tag{2}
\]
where \(f\) is ordinary representation parity.
This uses \(T^Q=1\) and \(b=1\bmod Q\).
No separate count, random dither, position list
or per-representation phase is needed.

Evaluate (2) at the three specified points to
get moments one, three and five of the distinct
nonzero codewords \(\beta^i\) at the marked
positions. Repeated squaring gives the missing
even moments through six. For support size
\(h\le3\), the Hankel matrix on indices
\(i+j+1,\ 0\le i,j<3\) is
\(V\operatorname{diag}(\beta^{i_a})V^\top\).
The leading \(h\) minor is nonzero by the
Vandermonde formula. The existing [syndrome
decoder](theta_decode.py) recovers the
monic degree-\(h\) locator and separates its
field roots. Check each root against the finite
list of public labels, reconstruct the syndrome
and require all positions in range. A direct
stream of up to \(l\) public symbols suffices
for validation and position matching. Count this
within acquisition. Choose one marked label.
At \(l=n\), positions 0 and \(n-1\) coincide
in the code. Debit any prime at either endpoint
whether or not another mark occurs. There is no
collision at the shorter selected length.

## Physical law and error control

### Sample and discrepancy

The [prime count estimates](quadratic_line_radius_strip_square_budget.md)
give a pool above
\[
 \frac{2^{190}}{.694}
       \left(\frac2{191}-\frac{1.25506}{190}\right)>2^{182}.
\]
Sample at most \(2^{17}\) independent odd
proposals with exact primality tests, then
at most 512 uniform indices of bit length
\(\lceil\log_2 M_r\rceil\) for the \(M_r\)
allowed numerators. Abort on exhaustion. The
combined chance is below \(e^{-1024}+2^{-512}\).
The accepted index needs at most 117 narrow
or 136 wide bits. The 191-bit prime is a
parameter of the sampler. Its test cost and
all rejected proposals are part of setup.

Write \(b=b_0+Qj,\ 0\le j<M_r\). For both
intervals \(|M_r-r/(CQ)|<1,\ M_r\ge2^{115}\).
At centered nonzero \(f\bmod J\) expand the
rounding factor exactly as in the
[one-class calculation](prime_moment.md).
The sum of the coefficient envelope is below
\(3+191\log 2<136\). At Fourier index \(i\)
the remaining progression has numerator
\(w=CQ(f+iJ)\) with centered residue \(h\bmod r\).
The particular starting value \(b_0\) contributes
only a unit phase. For \(w=h\), the integer
\(i=0\) and the geometric bound is at most
\(\pi/(2M_r)<2^{-114}\). Otherwise \(0<|w-h|<
2^{270}K\), permitting fewer than \(2^{20}\)
primes at a specified \(h\). The sum of the
geometric envelope on all \(h\) is below
\(1+2\cdot2^{75}(1+190\log 2)<2^{84}\).
The last \(\lfloor J/2^{100}\rfloor\) places
on either interval have mass at most
\((1+1/M_r)2^{-100}+1/M_r\). Thus the
[smoothing argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md)
gives real-frequency error bounded by
\[
  75(136\cdot2^{20+84-182}+2^{-114})+
                    8\cdot2^{-100}<2^{-64}.
\]
The estimates permit dependence between the
error and the denominator. The slope law itself
is what is compared to the uniform interval.

### Counting pairs

Assume Dirichlet GRH throughout these rate
estimates. Set \(p=m/(\varphi(m)\log X)\) and
take \(\ell_0=(1-2^{-25})p_-,\ h_0=(1+2^{-25})p_+\)
from the [directed wheel bounds](prime_cube_compact.md).
For each index at every slope, the uniform
anchor rate lies in \([\ell_0,h_0]\). Each slot
has more than \(2^{k+424}\) proof-ready prime
anchors after the distance charge. For \(i<j\)
write \(x=a+i\Delta,\ d_0=j-i\). At fixed
prime \(A_0+mx\) the second label is in a
reduced class modulo \(md_0\), since a new
prime dividing the gap is too small to equal
the first label. The local multiplier is at
most \(c=1+2^{-20}\) since \(d_0<2^{24}\)
has at most one distinct prime above \(2^{20}\).
On any subinterval of slopes, upper bound the
second count by its length times \(ch_0\) plus
\(E=2^{29}\sqrt X\) by the [GRH endpoint
bound](quadratic_line_radius_strip_grh.md).
Here \(E/J<2^{-300}\) in either law.

In the narrow law, \(nJ/K\le2^{-16}\).
Extend \(x\) to \([0,K+nJ)\) independently of
\(\Delta\). The uniform count factors by the
two progression estimates, absorbing the endpoint
error in the slack in \(h_0\). The two prime
indicators have supports of lengths at most
\(K+nJ,K+2nJ\). Parseval bounds the replacement
cost by the discrepancy times their geometric
mean density times \(1+2^{-15}\). Thus a pair
probability is at most
\[
        p_2=(1+2^{-16})ch_0^2+(1+2^{-15})h_0\,2^{-64}.
\]
This is the [one-row version](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
of the earlier two-arm bound.

For the wide law, dropping the start interval
would cost up to a factor 17. Instead put
\(B_0=K/2^{24}\), work on the cyclic interval
of length \(32K\), and majorize the anchor test by
\[
 w(a)=B_0^{-1}\sum_{v=0}^{B_0-1}
                     [0\le a+v<K+B_0].
\]
Use the product of \(w(x-i\Delta)\) with prime
indicators at \(x\) and \(x+d_0\Delta\), each
clipped to \([0,K+2nJ)\). This agrees on original
inputs and only adds nonnegative terms. There are
no extra cyclic lifts on the blur support.
Indeed \(-16K<x-i\Delta+v<17K+B_0\), and if
the weight is nonzero then \(x+d_0\Delta<
K+B_0+j\Delta<17K+B_0\). The clipped arguments
and enlarged physical endpoints remain in
\((X/2,X)\).

For uniform slopes at fixed \(v,x\) the allowed
\(\Delta\) form an interval. Use the upper
progression bound on it. For the main term sum
the interval lengths over prime \(x\) by returning
to fixed \(\Delta,v\). The first prime has an
interval of length at most \(K+B_0\), which
can be padded to that length for \(h_0\).
Its total over all slopes is at most
\(J(K+B_0)h_0\). The endpoint errors contribute
at most \(17h_0E/J\) after normalization.
For transfer, convolution of the two intervals
and Cauchy–Schwarz give
\(\|\widehat w\|_1\le\sqrt{(K+B_0)/B_0}<4097\).
Each mode changes the first indicator by a unit
phase and shifts the real frequency of the
slope. Parseval on the two clipped prime
functions costs at most \(17h_0\) per mode,
relative to normalization by \(K\). Thus use
\[
   p_2=(1+2^{-24})ch_0^2+
             17h_0(2^{-300}+4097\cdot2^{-64}).
                                                        \tag{3}
\]
Two prime-researcher reviews checked this estimate,
including possible cyclic wraps. Its upper ratio
to \(h_0^2\) is below 1.000001049.

### Net floor and length choice

For \(Z\) primes the polynomial \(Z(4-Z)/4\)
is a pointwise minorant of \([1\le Z\le3]\).
For two marks the corresponding
\(Z-\binom Z2\) cannot cover the losses even
at its continuous optimum, since its uncharged
maximum with rates \(p,p^2\) is \((1+p/2)^2/2\).
It also has a much lower value on the full row.
For three marks set
\[
  e=h_* H/((H-258)B_*)+2^{-127},
  \qquad
  F(l)=\frac{3l\ell_0-l(l-1)p_2}{4}-le
          -.002002-2^{-60}-2h_0[l=n].
\]
Here \(B_*=1048573\) is the last wheel prime
and \(h_*=p_+\), as in the [ordinary mark
charge](prime_cube_wheel.md). The slight slack
in \(B_*\) covers the last-prime convention
in the code. Each false mark has a square
cofactor above the wheel, whether inside the
row or on a colliding endpoint. The \(2^{-60}\)
covers sampler exhaustion and proof distance.
A nonempty prior list of size \(w_0\) would
cost at most another \(lw_0/K\). Use zero
prior exclusions here.

| Slope law | Length | Conditional floor, rounded down |
|---|---:|---:|
| Narrow | 16,777,216 | .53811127 |
| Wide | 16,777,216 | .53812354 |
| Wide | 13,987,640 | **.56049595** |

For \(l<n\) the continuous vertex is
\((3\ell_0+p_2-4e)/(2p_2)\). The nearest
integer 13,987,640 maximizes this lower bound,
as checked with exact rational comparisons at
both neighbors. It uses 2,789,576 fewer positions
than the complete dyadic row. This is an optimum
of the declared certificate, irrespective of the
actual distribution of prime counts. No independent
prime flags enter the calculation.

## What one can read from translated answers

### Two answers give 72 boundary parities

In \(R=\mathbb F_2[T]/g(T)\) write
\(B_j=\sum_{i=0}^{l-1}f_{i+j}T^i\), with \(f_i\)
the binary coefficient at \(A+is\). Each response
is normalized using its own anchor. Then
\[
 B_0+T^h B_h =
    \sum_{i=0}^{h-1}(f_i+T^l f_{i+l})T^i,\qquad h\le l .
                                                        \tag{4}
\]
At \(h=1\) the powers 1 and \(T^l\) are independent
unless \(Q\mid l\). For \(h=36\), the two intervals
of columns \(0,\ldots,35\) and \(l,\ldots,l+35\)
modulo \(g\) have binary rank **72** at the chosen
length. The replay verifies it once by direct
binary polynomial remainders and again by evaluating
the three fields separately. Hence two translated
answers determine every entering and leaving bit,
without a sparsity assumption. At \(l=n\) the rank
is only 37 because \(T^n=T\). For the forward shift
the fraction of starts that would leave the allowed
anchor range is at most \(36\cdot16/n<.000034333\).
Choosing the backward pair there keeps both
probes legal, changing which boundaries are read.
No endpoint credit was used for the probability.

For \(k_0\le l+1\) consecutive answers at the
chosen length, replace all but the first by
successive differences (4) with \(h=1\).
They reveal \(2(k_0-1)\) distinct boundary bits.
In the first answer subtract their known terms.
The remaining \(l-k_0+1\) consecutive powers of
\(T\) have rank \(\min(72,l-k_0+1)\), since \(T\)
is a unit and \(g\) has degree 72. This proves
the exact binary rank
\[
                 2(k_0-1)+\min(72,l-k_0+1).
\]
In particular \(l-71\) consecutive responses
are necessary and sufficient for full arbitrary
binary recovery in this layout, when those
translations are available. A wide physical
anchor need not allow that many consecutive
reads. Conversely one response on an arbitrary
binary tape depends on all \(l\) coordinates.
Flipping an unread bit changes it by the nonzero
unit \(T^i\). Adaptive inspection of individual
bits cannot compute it exactly with fewer than
\(l\) reads on that model. This argument permits
a shortcut specific to the true norm sequence.

### Inverse controls on other tapes

At the full dyadic length \(n\), in the narrow
law, let \(a_2=v_2(u)\) and \(L'=X/2^{a_2}\).
Since \(u=Xb-rs/8\), \(a_2=d-2+v_2(\Delta)\).
By averaging the \(2^{40}\) additive characters
detecting \(2^{40}\mid\Delta\), the probability
of that divisibility is at most \(2^{-40}+1/J+
2^{-64}\). Outside it \(L'>2^{167607751}\).
Write \(y=z^u\). Then \(y^{L'}=T^{u/2^{a_2}}\),
and \(1+y^{L'}\) is a unit. On the full field
tape the inverse of the mask is
\[
   \frac{1+y}{1+y^{L'}}\sum_{j=0}^{L'/n-1} y^{nj}.
\]
All \(2L'/n\) shifts are distinct modulo \(X\).
This huge inverse concerns a field tape. It
cannot lower-bound the binary read in (4).

On a zero-extended positive tape in physical
coordinates take \(B(a)=\sum_{i<l}T^i f(a+is)\).
The difference \(T^{-l+1}(B(a-(l-1)s)+T^{-1}
B(a-ls))\) equals \(f(a)+T^{-l}f(a-ls)\).
Iterate for \(\lceil a/(ls)\rceil\) levels to
reach a nonpositive argument. This uses at most
twice that many row reads, potentially outside
the accepted anchor window. On the wide full
row at \(a=A\) it uses at most 25 levels.
In the narrow case reject \(b<r/(64C)\) for
a debit at most \(1/64+2^{-114}\), leaving a
full-row floor above .52248627 and at most
\(2^{30}\) levels. These are upper bounds for
the reverse operation of recovering one input
given access to full responses.

## Acquisition and independent controls

Put \(R'=2^{H+2-d}\bmod CW,\ \rho=CJb\bmod r\).
The compact displacement obeys
\[
             \frac{8u}{S}=bR'+W\rho <3rW.
\]
A single power of two modulo \(CWr\), followed
by division by \(CW\), obtains \(J\bmod r\)
and \(R'\) together. One displacement needs at
most 1,511,120 bits in the wide law. The sampled
prime and numerator index plus the uniform anchor
require 20,762,148 packed bytes or fewer.
For the decoded \(i\) use \(rN_i=rA+8Xib-8iu\).
Here \(ib<r,\ i\rho<2^{215}\). The
[original input cost](prime_project_postcost.md)
more than covers expansion of one label and an
independent repeat with this shorter divisor.
Each [proof path](prime_cube_compact.md) has
499,800,593 squares and 667,408,381 linear
operations at .0066899224 T4 seconds per square
and zero to .001 per linear operation. With a
365-day year, 75 days reserve, two setup hours
and 12–60 seconds for proof inputs, **17,026,668
to 18,361,533 seconds** remain for one read,
all generation, decoding, memory, validation and
retries. At the slow price this is 1.217 seconds
per selected slot. Three separate field reads
would share that budget.

Reading the actual integer equation by explicit
unary generation still exceeds \(2^{166014375}\)
positions by the [conic projection bound](prime_cache_compat.md).
Applying the deterministic test separately at
every position and once more to verify a success
would cost 1,483,050–1,779,076 T4-years for the
arithmetic alone in this model. That evaluates
prime flags, with ordinary extra marks separately
charged in the norm experiment. The [direct
near-square half-odds model](prime_near_pipeline.md)
is cheaper. The one-year acquisition test is open.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_moment_row.py
~~~

The [replay](prime_moment_row.py) checked 576 small
and 93 physical-width short supports. It compared
96 short rows and 896 labels with direct positive
norm parity. All 68 recoverable rows decoded.
Deleting one factor changed 72 results and the
wrong period changed 96. There were 54 formal
inverse checks, 512 binary boundary tapes covering
all 16 endpoint patterns, 36 contiguous rank
checks and 84 blurred pairs. Forgetting the start
translation underestimated 32 toy counts.




