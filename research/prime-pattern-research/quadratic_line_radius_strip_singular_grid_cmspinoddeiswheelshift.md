# Trading a translation for a dilation in the wheel coefficient

## Protocol · 2026-12-19

In the [single binary coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.md)
allow each request to lift the small wheel inverse
to any odd multiplier in its residue class. Can
this remove the long Hasse translation, or make
both powers sparse? Test three exact methods. Use
the short inverse directly, solve high multiplier
bits to remove the upper translation, or assign
each successive unavoidable bit to the less loaded
power. Include the valuation of the phase and
addresses on both sides of zero. Bound the
probability under the actual joint start law that
**any** choice, even after seeing all digits,
leaves fewer than 18 million set bits in both
powers. Target an exception below \(2^{-200}\)
over all 386 starts. Seek a constructive upper of
43 million set bits each. These are tests of literal
binary expansions, with all powers reduced modulo
the series precision.

For the replay use the same three miniature wheels
and every node. Compare all three lifted formulas
to the direct ideal parity and require a failure
when lifting without preserving the inverse.
Verify the distribution of the phase for two
larger small wheels, including every starting
class modulo the wheel. Independently check whether
balancing can be improved on short words by
exhausting every allowed high lift. Bound the
price before any large-scale step. Use only one
low-priority process, no target powers or training.

## Refinement before running the shift tests

The two powers can be fused into the factors by
splitting a translation \(u+v\). Check whether this
alone removes the expansion cost. First use the
constant and first height terms. Then try individual
coefficients of the form \(4n+1=p^2,\ p=3\bmod4\)
prime, for which the underlying Gaussian shell has
a single positive odd representation. Their addresses
are an integral quadratic permutation in \((p+1)/4\)
on dyadic residues. Test the stronger prediction that
**for any** odd dilation and arbitrary translations
both factors contain one coefficient with more than
\(2^{82000000}\) nonzero terms separately, even after
all cancellation inside that coefficient. In addition
to the low bits, use complete quadratic sums for
blocks of the upper half and charge all incomplete
intervals before restricting to primes. Use an
explicit prime count in the progression. Check
singleton shells, parity, and the distribution and
square of the complete sums on small inputs.
These claims concern dense expansion, including
coefficients at heights which a more selective
algorithm might skip.

## Adjustment after the first miniature phase census

The first phase comparison failed at \(M=5,k=12,d=8\).
The short height interval is not a union of periods
modulo \(3DM\). Keep both short cases and count
nonuniform bins. Repeat with \(k=d+10\) so the
length is \(849DM\), using \(s=8\) for both aligned
examples. Count each residue of \(y\bmod3DM\) with
its exact multiplicity in the interval. Require
uniformity in every aligned bin, checking that
the full support is one congruence class in each.
For the fused low coefficients verify the four-state
carry bound at weight \(1/5\) and test a threshold
of one set bit in twelve.

## What can be simplified by lifting the inverse?

Use the [binary reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.md)
with \(K=166490646,\ \nu=166442935,\ P=2^\nu,\ L=2^K\),
\(H=L/P=2^a,\ a=47711,\ \tau=M^{-1}\bmod H\).
At any node write \(c=w_j-i_0P\). Replace the
dilation \(\tau\) by
\[
        A=\tau+Ht,\qquad S=c-Ab\bmod L.
\]
Then \([z^{w_j}](1+z)^S P_y((1+z)^A)\) gives the
same answer. The proof uses just oddness of \(A\)
and \(AM=1\bmod H\). In particular \(c=-1\bmod P\)
at **every** lift.

Write \(n=v_2(b)\), treating zero as infinite.
If \(a+n<K\), the bits of \(S\) at positions
\(a+n,\ldots,K-1\) can all be made zero. Solve
\(t(b/2^n)=\lfloor(c-\tau b)/2^{a+n}\rfloor
\bmod 2^{K-a-n}\). The division uses an odd unit.
If \(a+n\ge K\) no upper bits need erasing.
Thus a short translation can be bought by allowing
a long dilation.

For a balanced alternative, work upward in positions
\(k=a+n,\ldots,K-1\). The fresh bit \(k-n\) of \(A\)
toggles exactly the current bit of \(S\) without
affecting lower bits. If the provisional bit is
zero, leave both zero. Otherwise place the single
one alternately in \(A\) and \(S\). This construction
does not minimize the larger weight on every word.

### Distribution and size

On the [joint start law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
condition on the two wheel residues, \(y\bmod3\)
and \(h=v_2(y)\le256\). Put \(D=2^d,\ d=111490646\).
The low square-root equation is
\[
        b+2b^2=2^{2h-2}(y/2^h)^2-D/8\bmod 2^{d-2}.
\]
The map on the left permutes residues by its odd
difference factor. Odd squares are uniform on one
modulo eight. The allowed interval has length
\(849M2^{K-\ell-10}\), a multiple of \(3MD\).
Consequently \(n=2h-2\) and \(b\bmod 2^{d-2}\)
is uniform in one class modulo \(2^{n+3}\).
The free address lifts by \(DM\) with odd \(M\)
give the remaining bits up to \(\nu\) uniformly
and independently. This last assertion is valid
even holding the full height fixed. The conditional
law here does not expose the class of \(x_0\)
modulo three. The discarded height tail per draw
is \(2^{-256}\).

Below position \(\nu\), a provisional shift bit
at \(k\ge a+n\) is a fresh fair bit. The previous
choices used only lower bits of \(b\), and \(A\)
is odd. Thus the number of unavoidable ones for
the balanced rule below \(\nu\) has the binomial
law with \(\nu-a-n\) trials and parameter \(1/2\).
By Hoeffding it exceeds 83,600,000 with probability
below \(e^{-1000}\). Counting both the initial
bits and the last \(K-\nu\) positions pessimistically,
each weight is at most
\(41800000+2a+512<42000000\) on the good event,
simultaneously at all nodes. Erasing instead leaves
at most \(a+510\) positions in the translation on
the same height range.

Conversely, the low \(\nu\) bits of \(A,S\) determine
\(b\bmod P\) since \(Ab=-1-S\bmod P\). For binary
entropy \(H_2\) the number of pairs each of weight
at most \(.11\nu\) is bounded by
\(2^{2\nu H_2(.11)}\). One has \(H_2(.11)<.49995\)
by the integer comparison in the replay. Thus even
an arbitrary choice after seeing all data has
probability at most \(2^{513-\nu/10000}\) of
such joint sparsity given these valuation classes.
Since \(.11\nu>18000000\), the asserted 18-million
lower and 42-million constructive upper both hold
except with probability below \(2^{-245}\) over
386 potential starts, including the discarded tail.
There is no multiplicative charge for descendants
because the low congruence and provisional choices
there are identical.

## Fusing the shift into both factors

Allow separate shifts \(u,v\) with \(u+v=S\bmod L\).
Use the two series
\[
 (1+z)^u G(U,(1+z)^A),\qquad
 (1+z)^v G(U^3,(1+z)^{-3A})\pmod {z^L}.
\]
Even their two lowest nonempty heights impose a
cost on literal expansion. With \(w=u+A,\ t=v-3A\),
the respective constant and first nonconstant
coefficients are the two powers at \(u,v\) and
the two sums of powers at \(u,w\) and \(v,t\).
These are the terms at heights \(0,1\) and \(0,3\).
Distinct powers modulo \(L\) with binary weights
\(i,j\) have submask sets whose symmetric difference
has size at least \(2^{\max(i,j)-1}\). This follows
by intersecting the two submask sets, or by the
difference of their sizes when one contains the
other. Here each pair differs by an odd integer.

A prime-researcher derived the following bound.
Except with probability at most
\[
                    16(1715/1728)^{\nu/3}
\]
per start, some one of those four coefficients
has at least \(2^{\lceil\nu/12\rceil-1}\) terms
for **every** choice of the two shifts and odd
dilation. Count low words satisfying
\(3u+v-3w-t=0\bmod P\). A quadruple determines
\(A=w-u\bmod P\) and then \(b\bmod P\) if \(A\)
is odd. Let \(n=\min(2h-2,d-3)\), the guaranteed
number of trailing zeros of \(b\) by the low-root
law. The bottom \(n\) bits of \(u,v\) are complementary
since \(u+v=-1\bmod 2^n\). If \(n\ge\nu/6\), two
weights strictly below \(\nu/12\) there are already
impossible. Otherwise the distribution argument
above gives \(\nu-n-3\) independent fair bits
also for these larger \(h\), since \(n+3<d-2\).

Weight each bit by \(x=1/5\) when set. The signed
carry transitions from \(r\) to
\((r+3u_i+v_i-3w_i-t_i)/2\) when integral. Starting
at zero all absolute carries are at most three.
The weighted transition matrix \(T\) satisfies
\(Tf\le(7/6)f\) for the potential
\(f(|r|)=(1,1/2,9/16,1/2)\); this is checked on
all 16 choices per carry. Each complementary
position has raw weight at most \(260/625\).
The remaining positions thus contribute at most
\(2(7/6)^{\nu-n}\) from any entering state.
If all four weights are below \(\nu/12\), their
total is below \(\nu/3\). Multiply the generating
sum by \(5^{\nu/3}\) and divide by \(2^{\nu-n-3}\).
Since \(2(260/625)<7/6\), dropping the improvement
from the complementary bits gives the stated bound.
This proof uses no discarded height tail.

## Large support within each actual factor

A stronger result for the full factors holds
**deterministically for every start**. For each
of the two translated series, at least
\(2^{83245289}\) different coefficients in its
required height range have at least
\(2^{83026893}\) nonzero binary terms apiece.
The heights are counted separately in each factor.
This gives at least \(2^{166272182}\) nonzero
coefficient pairs of height and translated degree
per series, after all cancellations inside each
individual height. It does not say that the two
sets of heights pair at the requested total.

### A singly represented shell

Let \(m=K/2-5=83245318,\ N=2^m\). For
\(p=4r-1\) prime, \(1\le r\le N\), the only
representation \(p^2=a_1^2+b_1^2\) with \(a_1>0\)
odd and \(b_1\) even is \((p,0)\). Indeed \(-1\)
is a nonsquare at \(p\), forcing both coordinates
divisible by \(p\). At height \(n_p=(p^2-1)/4\)
the coefficient of \(G\) is therefore one monomial
with address
\[
                  e_p=(1-p^2)/8=r-2r^2 .
\]
Even \(3n_p<3\cdot 2^{K-8}<y/2-1\) for the
smallest allowed height. In either series the
shifted coefficient has the form
\((1+z)^{F(r)}\) with \(F(r)=C+B(r-2r^2)\),
\(B\) odd, including \(B=-3A\) for the second.
It contains \(2^{\operatorname{wt}(F(r)\bmod L)}\)
distinct terms.

The [explicit theta estimate for \(7\bmod8\)](quadratic_line_triple_sum.md)
at \(4N\) alone gives more than \(N/2^{28}\)
such primes. Indeed
\(\theta(4N;8,7)\ge N-4N/(160\log(4N))>N/2\)
and \(2\log(4N)<2^{28}\).
See [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5).

### Most addresses have many set bits, uniformly in the shift

First count **all** \(1\le r\le N\) with equal
weight. The low \(m\) bits are exactly uniform
since the difference factor \(B(1-2r-2r')\)
is odd. For higher blocks ending just before
bit \(j\) we need the following discrepancy for
any interval \(I\bmod 2^j\):
\[
 \left|\Pr(F(r)\bmod 2^j\in I)-|I|/2^j\right|
                      \le 2^{j/2+60-m}.                        \tag{2}
\]
To see this, a nonzero Fourier frequency reduces
to an odd numerator with denominator \(Q=2^k\)
for \(1\le k\le j\). The complete quadratic sum
vanishes by the permutation. With any added linear
phase its magnitude is at most \(2\sqrt Q\).
Indeed, in the squared sum group by the difference
\(d_0\) of the two variables. The inner linear
sum vanishes unless \(Q\mid4d_0\), leaving at
most four differences. Remove complete periods
from the interval of \(r\) and complete its
remainder by ordinary finite Fourier inversion.
The sum of absolute normalized interval coefficients
is at most \(2+\log Q\) by the geometric-series
bound. This bounds the incomplete sum by
\(2\sqrt Q(2+\log Q)\). Applying the interval
estimate once more to \(I\), dividing by \(N\),
and using \(2+\log L<2^{28}\) proves (2).

Start with the low block of \(m\) bits. While
more than 10,000 upper positions remain, append
a block of length \(b_0\) equal to the floor of
one quarter of the remaining length. Every appended
block ending at \(j\) has \(j+2b_0\le2m-240\).
A specified block pattern is one interval in (2).
Even summing all \(2^{b_0}\) discrepancies costs
at most \(2^{-60}\). The fraction of inputs with
fewer than
\[
           \lfloor b_0/2\rfloor-5(\lfloor\sqrt{b_0}\rfloor+1)
\]
set bits in a block is at most \(e^{-50}+2^{-60}\)
by the fair-bit Hoeffding bound. Apply the same
bound to the initial uniform block. The 33 blocks
leave 8,364 top bits unused and give a summed
lower of 83,026,893. Their union of bad inputs
has weight below \(2^{-54}\), without an assumption
of independence between blocks. This is smaller
than the guaranteed prime fraction even after
discarding **every** bad input as a possible prime.
At least \(N/2^{29}\) good prime heights remain
for each shift and dilation. This proves the
claimed support. No distribution theorem for
prime values of the quadratic is needed.

## Measurements

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelshift.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelshift.py) checked the
16 singleton shells through 127, 192 translated
expansions and 10,922 complete quadratic sums
through denominator 128. The squared bound was
attained 2,730 times. Exhaustion at lengths 256
and 1,024 found the alternating rule suboptimal
in 208 of 512 and 1,022 of 2,048 cases. The
short height intervals gave nonuniform populations
in 82 of 96 and 144 of 216 classes. With full
periods, all 312 classes were uniform among the
5,216,256 and 18,256,896 starts at the tested
valuations, counted by residue multiplicity.

All three translation rules matched the direct
ideal count at all 118,960 nodes. Erasure changed
the dilation in 66,270 cases. Perturbing the
lift by two broke 26,423 answers. The initial
interrupted census and corrected replay used .58
and 3.74 M4 CPU seconds, 4.79 summed wall and
27,901,952 bytes peak RSS. This is an algebraic
test with no model fitting or production expansion.

Even enumerating just the proved support at
\(10^{15}\) terms per second would cost over
\(2^{166272132}\) seconds per factor. Retire
explicit Hasse expansion, including independent
binary shifts fused into both inputs. This leaves
the [conditional 404-call price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
open for a method computing the contraction at
the requested height and degree without producing
the input lists. In particular, the large-support
argument gives no lower bound for skipping
unpaired heights before translating.
