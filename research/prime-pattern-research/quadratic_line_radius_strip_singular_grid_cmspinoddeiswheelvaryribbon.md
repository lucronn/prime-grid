# One affine progression with four geometric weights

## Protocol · 2026-12-19

Replace the two shifted triangular masks by one complete
affine progression. Compare with the [earlier affine
rows](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarystraight.md) and the [two-center
word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md). The planned size is
\(n=2^{27}\). Keep only the progression modulo \(6D\).
Pay for ordinary false marks, including all square
cofactors starting at five. Test an exact decoder for
zero to four marks using the four odd moments of the
same progression over the field of size \(2^{28}\).
Use the existing [binary decoder](theta_decode.py).
Always give zero discovery credit to larger supports.
A uniform choice among the recovered indices needs only
one deterministic proof attempt.

Use \(D=2^{111490646}, X=2^{332981292}, Z=X/D\),
\(W_0=Z/(32n)\), \(C=\prod_{5\le p\le97}p\) over primes,
\(Y=Z/2^{300}\), and
\[
 A=6D(n-1/2)W_0+5D-1+6Dk,\qquad
 W=W_0+C(1+2t),\qquad N_i=A-6DW i.
\]
Take \(k\) uniform below \(Z/2^{50}\), independent of
the short draw for \(t<Y\). Check the [gap average](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
under Dirichlet GRH, including the real-frequency
transfer, and [mixed-count price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymixed.md).
Use factors 1.011 and 1.006 against the unconditioned
squared prime rate with the lower log endpoint. Keep
the separate .002002 execution allowance. Reject if
the conservative bound fails to reach .5 or if the
input clipping, local identities or exact decoder fails.

For controls compare full triangular gap averages by
direct residues and the divisor expansion on widths
2 through 64. Test the scaled slope with a prime-square
denominator and additive dither, including wraparound
and both borrows, on small dyadic inputs. Compare the
four geometric sums with direct half-divisor parities
and a separate signed eta expansion. Include first and
last production indices in the decoder, empty through
four-element supports, missing last moment and a missing
stride correction. Check a small actual coefficient
recurrence against direct convolution. Report binary
description and tape size, work per coordinate and the
first required value in a possible evaluator. A short
mask without prices for its input series does not meet
the one-year criterion.

## One exact geometric extraction

The [affine gap proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md) establishes both
endpoints and the prime moment bounds. In particular
\(X/2^{31}<N_i<X/4\) and \(N_n<0\).
For the latter use \(k<K=Z/2^{50}<W_0/2-1\) and
\(W>W_0\). The same holds after replacing \(n\) in
the intercept and the width by \(3\cdot2^{25}\), always
keeping \(W_0=Z/2^{32}\). All labels are above
\(10^{99999999}\), seven modulo 24 and \(D-1\bmod2D\).
At fixed stride each slot visits \(K\) distinct numbers.
The marginal prime lower and proof-distance charge
leave more than \(2^{221490569}\) distinct proof-ready
prime values per slot as \(k\) varies. Within one draw
the positive stride precludes repetition.

Use the [short grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md) with prime
\(p=5\bmod6,\ 2^{102}<p<2^{103},\ q=p^2,\)
\(0\le a<q,\ 0\le u<2^{136}\), drawn uniformly and
independently conditional on \(q\) for the latter two.
The stride uses \(t=\lfloor aY/q\rfloor+u\).
There is no wrap. For sampling, draw odd integers in
the interval, reject other residues, and cap at
\(2^{17}\) attempts. More than \(2^{94}\) eligible
primes among \(2^{101}\) odd numbers gives cap loss
below \(\exp(-1024)\). Exact primality of these small
draws suffices. Alternatively couple 128 fresh independent
uniform strong probable-prime rounds per surviving integer
to the exact sampler. The one-quarter bound costs at most
\(2^{17-256}\). Rejection for uniform bases and the
integer below \(q\) can use 512 attempts each at acceptance
at least one half. Together with the uniform index draw
of the [mixed proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymixed.md), the sampling risk
fits the existing auxiliary budget. These charges concern
the sampler. A winning original label requires a deterministic
proof and independent reproduction.

Write \(O(N)=[x^N]\mathcal X(x)^7\), with
\(\mathcal X(x)=x\prod_{v\ge1}(1+x^{24v})\).
The [inert-prime argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
and the independent [divisor argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryshape.md)
give \(O(qN)=O(N)\). The degree-28 binary field in the
decoder has primitive element \(z=2\) in its polynomial
representation. With capacity \(c=4\) or 3 the required
joint word has components
\[
 R_s=[x^{qA}]\frac{\mathcal X(x)^7}{1+z^s x^{6DqW}}
     =\sum_{0\le i<n} z^{si} O(N_i), \qquad
                   s=1,3,\ldots,2c-1 .                       \tag{1}
\]
All components can share the same ordinary bits. With
\(b=z^s x^{6DqW}\) the finite mask for the longer row is
\((1+b)^{2^{27}-1}\). For the shorter it is
\((1+b^{2^{25}}+b^{2^{26}})(1+b)^{2^{25}-1}\).
Both follow by Frobenius and exact clipping. The infinite
reciprocal in (1) handles either width.

Squaring gives all power sums from one to \(2c\).
Two different supports of size at most \(c\) would give
a nonempty symmetric difference of \(h\le2c\) distinct
nonzero tags whose first \(h\) powers sum to zero.
The Vandermonde determinant times the product of the tags
is nonzero. Thus the locator, root splitting and short
index lookup in the [decoder](theta_decode.py) identify
the whole support through capacity. Check recovered indices
are in range and reproduce the word. For larger support,
including aliases, charge the entire outcome. Select
uniformly from the recovered indices and prove the
original \(N_i\). The sampled prime-square multiple
is only a representation used in (1).

## Sparse changes in the actual coefficient addresses

Let \(r=qA\bmod6D,\ H=(qA-r)/(6D)\) and
\(U_r(s)=\sum_{j\ge0}O(r+6Dj)s^j\).
The requests in this one section are at \(H-qWi\).
The [stride proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md) gives
\[
 qW=Yh+l,\qquad
 h=2^{268}q+2Ca<2^{475},\quad
 l=C(q(1+2u)-2(aY\bmod q)),\quad |l|<2^{473}.
\]
Choose \(B_0=2^{640}, B_1=Y/B_0\). Write
\(H=x_0 Y+m B_0+v\) in mixed radix, lower digits
nonnegative. For each \(i\) take
\[
 (\delta_i,v_i)=\operatorname{divmod}(v-il,B_0),\qquad
 (\epsilon_i,m_i)=\operatorname{divmod}(m+\delta_i,B_1).
\]
The three digits of the address are exactly
\((x_0-ih+\epsilon_i,m_i,v_i)\) from high to low.
Since \(n|l|<2^{500}\), the monotone lower carry changes
at most once. Conditional on the entire short draw the
low digit \(v\) is uniform, since \(H\) increases by the
odd \(q\) when \(k\) increases by one. Thus the probability
of any low carry is below \(2^{-140}\), and the formulas
handle it exactly. There are 221,489,706 common middle
bits per piece. The top digit fits 502 bits by \(A<X/4\).
The changing ends require additions on at most 640 bits
per step after setup.

For a second section put \(R=qA\bmod(6DqW)\).
The complete tape of coefficients
\(O(R+6DqW j)\), in reverse order, has exactly \(n\)
bits because \(A/(6DW)\) lies strictly between \(n-1\)
and \(n\). Its size is 16 MiB or 12 MiB. In contrast,
even the [second triangular section](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydissect.md)
would use at least one TiB per row. Tape size omits the
cost of computing the coefficients.

## Prices including the wheel-free variant

Under Dirichlet GRH, use the [mixed-count bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymixed.md)
with \(J\) prime and \(F\) false visits. This exploits
a bound on \(\mathbb E JF\) by freezing the square
cofactor position before counting the other prime.
With four weights the pointwise credit is at least
\(J(5-J-F)/6\). With three it is at least
\(J(4-J-F)/4\). These bounds include the probability
of picking a composite after recovering a mixed support.

A variant sets \(C=1\) throughout, avoiding even the
stride restriction at the primes from five through 97.
All endpoint and short-grid estimates persist. For the
uniform joint estimate the local factor is now at most
\(\prod_{p\mid g,\ p>3}p/(p-1)\) for a gap \(g\),
for both the prime pair and the mixed pair after
extracting the square cofactor price. In the latter
case simply drop \([(u,g)=1]\) in the upper. The same
positive divisor expansion and triangular gap averaging
give the factor
\[
   \prod_{p\ge5}(1+1/(p(p-1)))
       <1.00355\prod_{5\le p\le97}(1+1/(p(p-1)))
       <1.112533 .
\]
With \(\nu=3/\log(X/2^{33})\), the short-grid transfer
costs less than .000326 in units of \(\nu^2\) for
prime pairs or .000104 in those units for mixed pairs.
The latter costs less than .001077 after dividing by
\(S=\pi^2/9-1\). Inflation from the cofactor log
endpoint is below .000003 and the remaining tails are
negligible. Thus 1.116 safely covers both multipliers.

The [directed replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.py) evaluates
the following conservative bounds, including .002002
for acquisition and auxiliary losses. The middle row
uses the same \(C\) as the first.

| Slots | Weights | Pair multiplier | Net lower |
| ---: | ---: | ---: | ---: |
| 134,217,728 | 4 | 1.011 | .5986590 |
| 100,663,296 | 3 | 1.011 | .5048057 |
| 134,217,728 with \(C=1\) | 4 | 1.116 | .5402517 |

The [independent calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymixed.md)
rounds earlier and gives .5986589 and .5048056.
Its shorter-row multiplier 1.006 gives .5071524
with the directed endpoints. No prior exclusions are
assumed. Each previously discovered value costs at
most \(n/K\) additionally. The rate comparison is a
conditional guarantee on the sampling law. It contains
no measured predictive gain.

## Replays and unresolved work

The [first replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.py) checked the
direct and expanded factors on 63 gaps and 63 widths.
The stride product uses 119 bits. All 768 address checks
agreed, including 14 high carries and 308 high borrows.
Eight additional artificial wraps checked the arithmetic
outside the production dither range. There were 64
matching geometric recurrences using the signed eta
coefficients, 11 decodable rows out of 16 and eight
matching scaled words. Omitting the signed low piece
changed six of those eight supports. All 57 supports
through four on six miniature positions passed. Dropping
the fourth moment failed on all 15 size-four supports.
A production-field check recovered positions
\(0,1,67108864,134217727\). With the rational upper
\(355/113\) for pi and no mixed moment the separate
first program gives .5362465 after costs. The second
program uses a tighter bound on pi for the mixed prices.

On one low-priority Apple M4 core, Python 3.14.6 with
-B, the first replay used .21 CPU seconds, .25 wall,
39,059,456 bytes peak RSS. The second replay is charged
in the [fold experiment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md).

The accepted input uses 221,490,596 intercept bits and
at most 445 stride bits before sampling costs. Output
is 112 or 84 bits. The proof pair costs 86.06894–109.21294
modeled T4-days. With 75 reserve days and two hours of
setup and decoding, the 15,612,801–17,612,443 seconds
remaining include acquisition, validation, retries and
any setup overrun. Separate equal pricing gives about
3.90–4.40 million seconds per component for four, or
5.20–5.87 million for three. Reading each input once
with full sharing leaves .116–.131 seconds per position
or .155–.175 for the shorter row. The simple recurrence
\(R_s(H)=O(r+6DH)+z^sR_s(H-qW)\) starts at the last
positive label, whose ordinary bit has yet to be obtained.
The [joint lattice algorithm](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md)
does compute the required words but exceeds the budget.
No reliable production reader currently has an affordable
measured price.
