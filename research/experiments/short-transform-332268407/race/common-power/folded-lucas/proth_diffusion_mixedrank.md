# Why the grouped response still needs exponentially many linear states

Fix the 230 raw terms of the [grouped formula](proth_diffusion_mixed.md).
One specific row of its formal table contains a complete copy of
the original upper-path problem at a smaller size. At a split
valid for the target exponent, any one-pass binary linear machine
returning this row on all formal inputs needs width at least
\(2^{10381021}\), even with a freely chosen fixed interleaving
of the two inputs that respects their bit orders.

This is a lower bound on representing a particular intermediate
table. The final parity sums over legal lower paths. An algorithm
could combine them before forming the table, use a different
formula, or perform nonlinear arithmetic.
[Replay](proth_diffusion_mixedrank.py)

## One surviving row

Write \(H=2^r,\ F=R/(8H),\ G=F^2/2=M/(256H^2)\), so the
split is \(j=r+3\). Consider \(i=\lfloor b/G\rfloor>0\).
A prefix \(2v+i\) contributes the common shift \(64(2v+i)\)
before \(8+2r\) backward steps. At the formal state
\((q,k,\epsilon,D)=(0,0,0,0)\) the root product is one. The
[height doubling identity](proth_diffusion_shiftfree.md)
therefore asks for
\[
 [z^{256H^2 h}]\,\Delta(z)^{64(2v+i)}
       =[z^{4H^2 h}]\,\Delta(z)^{2v+i}.
\]
All exponents of \(\Delta^n\) for \(n>0\) have the two-adic
valuation of \(n\). Hence \(4H^2\mid 2v+i\) is necessary.
Put \(i=2\ell\) and define
\[
 g_t=\bigoplus_{a,h}\alpha_{a,h}[z^h]\Delta^t,\qquad
 P_r(u,\ell)=\bigoplus_{t=1}^{64}g_t
            [z^{2tH^2-\ell}]D_u(z).
\]
The second expression is the grouped response at the stated
row. For the fixed mask the support of \(g\) is

~~~text
22 23 27 28 30 31 32 43 44 47 48 50 52 55 56 58 59 60 62
~~~

For \(\ell>0\), the base table \(P_0\) has 1,013 ones.
Its unique minimum of \(u+2\ell\) is 27 at \((25,1)\), and
the next value is 30. This finite calculation is exhaustive
since \(u\le 2t-\ell\le128-\ell\). The replay computes the
powers twice and checks both directions of the path recurrence.

## A complete embedded coefficient array

For any power of two \(W\) with \(W^2\le H\), take
\(0\le x<W,\ 0\le V<W^2\). Here \(x\) denotes a local weight.
Then
\[
 \boxed{P_r(28H-3W+x,\ W^2-V)=[z^V]D_x(z).}
\]
Every entry lies in \(u+i<30H\). To prove the identity, remove
one lower digit \(d_j\) at a time. A contributing path requires
\[
 u_{j+1}=(u_j-d_j)/2,\qquad
 \ell_{j+1}=(\ell_j+d_j)/4,\qquad d_j\subseteq 2u_j+1 .
\]
These are nonnegative integers with every \(\ell_j\ge1\).
After \(r\) steps, the terminal contribution is \(P_0(u_r,\ell_r)\)
and
\[
 u+2\ell=H(u_r+2\ell_r)+\sum_{j<r}2^j\ell_j .
\]
Any nonzero terminal except \((25,1)\) requires at least
\(31H-1\), exceeding the available weight. The removed digits
therefore have binary weight \(3H-3W+x\) and radix-four cost
\(H^2-W^2+V\).

At a remaining scale \(2t>W\), the weight is \(6t-3W+x\)
and cost \(4t^2-W^2+V\). The digit at \(t\) must be three.
A digit at least four exceeds the cost, and two violates the
submask rule. A digit at most one gives total cost below
\(t^2+(t/2)(5t-2W)=3.5t^2-Wt\le4t^2-W^2\).
Digit three always passes the submask test. Removing it repeats
the argument at half the scale. At scale \(W\), the remaining
weight and cost are \(x,V\). Every digit at place \(s<W\) is
less than \(W/s\), so the upper weight changes no relevant
submask bit. All and only strings counted by \(D_x\) remain.

Let \(B(x)=\sum_j 4^j\operatorname{bit}_j(x)\).
Carrying two units up one place preserves binary weight and
strictly increases cost. Hence \(B(x)\) is the unique maximum
cost at weight \(x\), attained by its binary digits. Since it
increases strictly, the columns \(V=B(x)\) give a triangular
matrix with unit diagonal. Thus the rank separating \(u\) and
\(i\) is at least \(W\).

## A bound for every fixed monotone bit order

A width-\(d\) linear scan multiplies a binary vector by a matrix
chosen by each input bit at its position, then uses a final
linear functional. Across any cut the matrix of outputs indexed
by prefixes and suffixes factors through dimension \(d\).
The following submatrices lie entirely within the required
range, so unspecified entries outside it cannot affect the bound.

Let \(W=2^{4a},\ r\ge8a,\ a\ge3\). Cut a low-to-high scan when
it has read \(3a\) bits of \(u\), and let \(p\) count bits
of \(i\) already read.

* If \(p\le4a\), use \(x=2^{2a}z,\ V=4^{2a}B(z)\) with
  \(0\le z<2^a\) independently for rows and columns. All high
  parts of \(u\) agree, and all low parts of \(i\) agree.
  The triangular minor above gives rank \(2^a\).
* If \(p>4a\), use \(x=2^{3a}(2t+1)\) for
  \(0\le t\le2^{a-3}\) and \(V=4^{3a}+2^{3a+1}w\) for
  \(1\le w<2^{a-2}\). All low parts of \(u\) agree. The base
  \(2W^2-2^{6a+1}\) of \(i\) is divisible by \(2^{4a}\), and
  its decrement \(2^{3a+2}w\) lies strictly between zero and
  \(2^{4a}\). Thus all high parts of \(i\) agree. The
  [merged Catalan identity](proth_diffusion_bands.md) gives
  entries \([X^w]H_t(X)\). With column zero included, a unit
  triangular row change gives leading orders
  \(2t-\operatorname{popcount}(t)\), increasing through
  \(2^{a-2}-1\). The rank is \(2^{a-3}+1\). Deleting column
  zero lowers it by at most one.

In either case the choices of prefix and suffix vary independently.
Reversing the matrix product and transposing its factors covers a
high-to-low scan as well.

At \(a=10381024,\ r=83048192\), the split \(j=83048195\)
has \(G=1024R\). Throughout the corresponding low-weight range
\(x_{\rm total}<30HF\), the required \(4x_{\rm total}<G\)
holds. The two rank bounds are \(2^{41524096}\) for separated
inputs and \(2^{10381021}\) for every such linear scan. Whether
individual formal entries arise on legal lower paths is a
separate question.

## Checks and cost

At \(W=1,2,4\) the full upper polynomials verified 73 embedded
entries. A separate recurrence using the coarse bound
\(u+2\ell\ge28H-1\) verified all 4,681 entries through \(W=16\),
including 87 ones. For \(a=3,\ldots,10\) the replay checks
the index ranges and merged matrices using both the digit
recurrence and product basis. The last truncated matrix has
rank 128 after deleting column zero.

The low-priority single-thread M4 replay used 1.1909 internal
CPU seconds, 1.53 elapsed seconds and 84,000,768 bytes peak
resident memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_mixedrank.py
~~~

