# An exact starting point for the sum at the prize exponent

For the [33-term mask](proth_diffusion_bandinverse.md) after
[two unrestricted digit sums](proth_diffusion_compose.md), let
\[
 n=m-4=332192803,\quad M=2^n,\quad
 P=166096397,\quad Q=83048198,\quad R=41524099.
\]
Thus \(n=2P+9,\ P=2Q+1,\ Q=2R\). Define
\[
 X=2^P+2^Q+3\cdot2^{R-1},\qquad
 A_* =4^P+4^Q+3\cdot4^{R-1},\qquad U=2^{20762045}.
\]
In the sum of \([z^A]D_x(z)\, f_2(x,A)\) for
\(0\le x<X+U\), the **only** nonzero entries are
\((X,A_*)\) and \((X+1,A_*+1)\). Their XOR is zero. The known
constant one in this mask and the remaining tail still enter the
raw screening bit for \(1+29\cdot2^m\).

For the [29-term mask](proth_diffusion_highdigits.md) one extra
entry \((1,1)\) contributes one and cancels that mask's known
constant. Thus its remaining sum starting at **\(x=X+U\)** gives
the full raw bit directly. Evaluating this sum remains open.
[Finite certificate](proth_diffusion_boundary.py) ·
[Independent coordinate check](proth_diffusion_boundarycheck.py)

## A threshold for the response

The bit \(f_2\) is the result of summing over the first two
digits preceding the remaining weights \(x,A\). Use the
409-dimensional representation with a matrix for each bit pair
of \(x,A\), reading low bits first. The high words are zero
since \(A\le29M/48\) and \(x\le A\). Apart from the short mask’s extra entry, every contributing tail obeys
\[
                         2A-x>M/256=2\cdot4^P .                 \tag{1}
\]
To check this, suppose \(2A-x\le M/256\). Then both inputs are
at most \(M/256\). Equality in either input requires
\(x=A=M/256\). Equality of the two weights forces only the
bottom digit to occur, and this power of two fails its subset test.

For the remaining inputs, multiply by eight high zero matrices.
For the \(n-8\) lower positions carry the comparison \(x>A\)
on the bits seen so far, the signed carry of \(2A-x\) and whether
any bit of \(A\) at position two or above has appeared.
At each auxiliary state store the binary span of reachable rows.
Advance it by applying the allowed symbols to each basis vector,
grouping by destination and reducing again. This is exact by
linearity. For strict inequality take final carry zero and
\(x\le A\). For equality require every low output bit zero and
final carry one. For \(A\ge4\) the resulting spaces have
dimensions 73 and 23 in the 33-term mask, 74 and 23 in the
29-term mask. All pair to zero with the terminal column.
Equality of the statewise spaces at lengths 13 and 15, or
11 and 13 respectively, proves two-step repetition through
length \(n-8\). For \(A<4\), direct evaluation gives no hits
in the first mask and \((1,1),(2,2)\) in the second. The
latter pair requires an illegal digit two.

## Forced leading digits

Let \(d_i\) denote the remaining digits, so
\(x=\sum 2^i d_i,\ A=\sum4^i d_i\). Every digit must be a
submask of twice the remaining binary weight at that position
plus one. In particular a digit cannot equal two. A set of
positions at or below \(i\) contributes at most \(2^i\)
times its binary weight to the radix-four weight. Also a total
binary weight \(y\) has maximum radix-four weight
\(B(y)=\sum 4^i\operatorname{bit}_i(y)\), by carrying binary
pairs. In particular \(B(y)<2^{R-10}\) for \(y<U\).

Assume \(x<X+U\). Since \(x<2^{P+1}\), condition (1) forces
\(d_P=1\). Without this digit \(A\le2^{P-1}x<4^P\).
Now \(A-4^P>x/2\ge4^Q\) and \(x-2^P<2^{Q+1}\), forcing
\(d_Q=1\) in the same way. Put
\[
 S=2^R,\qquad z=x-2^P-2^Q<3S/2+U,\qquad
 b=A-4^P-4^Q>S^2/2+z/2 .
\]
The remaining digits have positions at most \(R\).
In particular \(b<2S^2\), by the maximum weight formula.

The replay reads the forced bits above \(Q\) backwards from
the terminal column. They are the ones of \(A\) at \(2P,2Q\)
and the one of \(x\) at \(P\). Bit \(Q\) of \(x\) is one and
the bits immediately below it are zero. The following table
gives exact zero-column checks for the indicated bits of \(A\),
starting at position \(Q\) and moving downwards.

| High bits of \(b\) starting at \(Q\) | Column after these bits |
|---|---|
| 101 | Zero |
| 10000 or 10001 | Zero |

If \(d_R=1\), then \(d_{R-1}\le1\). For \(d_{R-1}=1\) the
remaining weight is below \(U\), giving the first row. Otherwise
\(d_{R-2}\le1\), since it is at most two and two is illegal.
The excess over \(S^2\) is at most
\(S^2/16+(S/8)(S/4+U)<S^2/8\), giving the second row.
Consequently \(d_R=0\).

With \(d_R=0\), \(d_{R-1}=0\) gives \(b\le Sz/4<S^2/2\).
If \(d_{R-1}=1\), then \(d_{R-2}\le4\). A value through three
gives \(b\le S^2/4+3S^2/16+(S/8)(S/4+U)<S^2/2\).
A four leaves weight \(y=z-3S/2<U\) and
\(b=S^2/2+a\) with \(a\le B(y)<2^{R-10}\), contradicting
\(b>S^2/2+z/2\). The replay also checks that the corresponding
suffix column vanishes. This forces \(d_{R-1}=3\).

## The remaining interval

We now have \(x=X+y,\ A=A_*+a\) with \(0\le y<U\)
and \(y\le a<2^{R-10}\). The fixed high digits \(1,1,3\)
all pass their subset tests. The low digits cannot see the high
ones, since their total binary weight is below \(U\), far below
\(2^{R-1}\). Equivalently the upper block adds a multiple of
\(2^{R-i}\) to the mask at position \(i<R-1\), while any
low digit there is smaller than that multiple.

For the fixed high words the terminal column is evaluated by
skipping runs only upon an exact vector repetition. Repeat the
statewise span calculation on the remaining \(R-10\) positions,
carrying \(y>a\) and whether \(a\) has a set bit at or above
position two. At lengths 13 and 15 the spaces agree. The
139-dimensional space for \(y\le a,\ a\ge4\) is annihilated.
Checking \(a=0,1,2,3\) separately gives exactly
\((y,a)=(0,0),(1,1),(2,2)\). The last is an illegal digit.
The first two each have exactly one remaining path.

The [normalized recurrence](proth_diffusion_normalize.md) gives
a second check of the 33-term formula with 91 states. It carries \(16a-8y\) and the
comparison, then pairs the resulting rows with the fixed upper
bits of \(8(2A-x)\) and \(x\). It tests the response against the
three indicated offsets on the entire stated triangle. It also
independently checks (1). At lengths 9 and 11 the two span dimensions
are 988 for the interval check and 506 for the strict lower bound,
with equality of the respective spaces. For each branch the test
included 741 explicit offsets and 533 final basis checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_boundary.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_boundarycheck.py
~~~

The first low-priority M4 replay used 0.9965 internal CPU
seconds, 1.16 elapsed seconds and 45,432,832 bytes peak resident
memory. The second used 0.1394 internal CPU seconds, 0.39 elapsed
seconds and 35,897,344 bytes peak resident memory. GPU and Colab
use was zero. The interval covers the beginning of an exponentially
larger sum.
