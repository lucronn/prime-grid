# An entire interval of large jumps from one center

## Protocol before the sampler experiment

Try to land on [mixed states](proth_diffusion_fareycold.md)
from an unrestricted center \(C\). At half-width \(X\) seek either
a pair \(w\pm j\) inside the interval with product zero modulo \(n\)
and neither endpoint zero modulo \(n\), or any single endpoint
with a proper gcd at least \(\sqrt n\). Measure the latter,
stronger search for a factor. Check the integer condition on
every reported factor. Use a three-row lattice to cover the
whole interval and compare with direct scanning on smaller rows.

Use \(n=1+58(2^u(3073+6i))^2\), the first 64 labels surviving
trial division through 512 at each \(u=20,28,36,48\).
With \(b=\lfloor\log_2 n\rfloor\), take
\(X=2^{\lfloor(b-9)/6\rfloor}\).
For every input try eight centers \(2^{\lfloor 3b/5\rfloor+i}\)
for \(i=0,\ldots,7\), reduced modulo \(n\). Compare eight independent
uniform centers, Python Random seed 2026121799, and extending
trial division through 4,096. Count distinct inputs removed
by each method and additions over the deeper sieve.
Scan the first eight inputs at each of the first two sizes
exhaustively for all sixteen centers. Use separate positive
controls placing mixed roots in the windows, including cases
far from the midpoint. Compare exact lattice coverage, direct
search, generation, sieve and Proth time including all labels.
Reject any route with a missed large endpoint or a false
factor. Require a reason for substantial coverage at full size
before crediting any acceleration. [Replay](proth_diffusion_fareyjump.py)

## Measurements

**The lattice took 2.753 ms to check the same 1,310,976 offsets
that took 301.438 ms by direct scanning.** It agreed at every
endpoint and recovered every one of 210 planted cases. When
asked to find factors from scratch, the two choices of centers
both returned zero in the 256-input experiment. Trial division
through 4,096 removed 70 inputs. The lattice speeds up the search
inside a window. The fraction of useful windows is the obstacle.

| \(u\) | Input bits | Raw labels | \(X\) | Power hits | Uniform hits | Sieve hits | Proth primes | Planted recoveries |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 70 | 116 | 1,024 | 0 | 0 | 19 | 10 | 57 / 57 |
| 28 | 86 | 111 | 4,096 | 0 | 0 | 16 | 9 | 48 / 48 |
| 36 | 102 | 120 | 32,768 | 0 | 0 | 15 | 11 | 45 / 45 |
| 48 | 126 | 122 | 524,288 | 0 | 0 | 20 | 5 | 60 / 60 |

| \(u\) | First sieve | Deeper sieve | Proth | Center generation | 1,024 windows | Positive controls | Direct scan | Matched lattice |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0.072 | 0.111 | 0.288 | 0.152 | 11.597 | 0.656 | 53.024 | 1.317 |
| 28 | 0.066 | 0.115 | 0.339 | 0.164 | 13.915 | 2.433 | 248.414 | 1.436 |
| 36 | 0.091 | 0.146 | 0.632 | 0.230 | 11.747 | 0.972 | | |
| 48 | 0.095 | 0.157 | 0.843 | 0.177 | 13.328 | 1.805 | | |

Times are CPU milliseconds from one replay. Prime-list setup cost
1.974 ms. The two center choices cost 0.723 ms to generate and
50.587 ms to evaluate, versus 2.102 ms for all initial Proth
tests after the common sieve. The planted controls use the first
sieving factor found after 512, separating its whole prime power
from the complementary factor. The Chinese remainder construction
places a mixed root at each edge of the permitted interval for
\(j=1\) and at one random location. This gives three related
trials per input. Neither the plant nor the deeper factor list
enters the choice of centers.

## A short polynomial for any single landing

Let \(w\pm j\) be distinct integers in \(C+[-X,X]\) with
\(n\mid (w-j)(w+j)\), neither a multiple of \(n\). This includes
all the mixed states with \(|w-C|+j\le X\). At least one endpoint
has gcd at least \(\sqrt n\) with \(n\), since the product of
the two gcds is divisible by \(n\). We can find **all** offsets
\(e\) with \(\sqrt n\le\gcd(C+e,n)<n\) when
\[
                          216 X^6<n.
\]
This is a small instance of the approximate-divisor lattice method.

Reduce the three rows
\[
 \begin{pmatrix}
    n&0&0\\ C&X&0\\ 0&CX&X^2
 \end{pmatrix}.
\]
A row \((c,bX,aX^2)\) corresponds to
\[
 P(z)=az^2+bz+c=u n+(v+a z)(C+z)
\]
for integers \(u,v\). A first LLL vector with Lovász parameter
\(3/4\) and customary half-size reduction has length at most
\(\sqrt2\,n^{1/3}X\) by the determinant bound. The replay uses
FLINT with exact Gram arithmetic and checks that three times
the actual squared length is below \(n\), and checks lattice
membership directly. Cauchy–Schwarz gives
\[
              |P(e)|\le\sqrt3\|(c,bX,aX^2)\|<\sqrt n
                 \quad (|e|\le X).
\]
As the large gcd divides \(P(e)\), it forces \(P(e)=0\).
Extract at most two integer roots and check their gcds.
There is no primality assumption on the large divisor.
A valid row and the root checks are a short verifiable certificate
that every such large gcd in this interval has been accounted for.

For the [current survivors](proth_diffusion_fareydouble.md),
\(X=2^{55\,365\,470}\) satisfies the bound. This covers over
\(2^{55\,365\,471}\) offsets in one lattice. If \(C\) is uniform
modulo \(n\), each fixed divisor \(g\ge\sqrt n\) captures at most
\((2X+1)/g\) of centers. The prime factors exceed \(2^{24}\),
so the total number with multiplicity is at most 13,841,369
and \(\tau(n)\le2^{13\,841\,369}\). Since
\(\sqrt n>2^{166\,096\,417}\), the chance of finding **any**
large endpoint this way is below \(2^{-96\,889\,576}\) per
uniform window. This is a union bound even if many divisors
share the same window. Conditioning on a center chosen from
additional arithmetic information requires a separate analysis.

## Wider windows with at least two landings

For \((2X)^4<n\), two distinct unordered pairs of endpoints
with product divisible by \(n\) must intersect. For pairs
\(\{a,b\},\{c,d\}\), their four cross differences have product
zero modulo \(n\). Indeed
\((a-c)(a-d)\equiv a(a-c-d)\bmod n\), and similarly for \(b\).
Their absolute product is below \(n\), so some difference is zero.

All the pairs must share a single endpoint \(E\). Otherwise
three form a triangle. At \(p^v\parallel n\), order the three
endpoint valuations \(\alpha\le\beta\le\gamma\). Every pair
product is divisible by \(p^v\), so \(\alpha+\beta\ge v\).
The three differences have total valuation at least
\(2\alpha+\beta\). Their nonzero product is therefore divisible
by \(n\) yet smaller than \(n\), a contradiction.

For mixed pairs, \(q=n/\gcd(E,n)>1\) divides both opposite
endpoints and thus their nonzero difference, giving \(q\le2X\).
The fraction \(E/n\) is within \(X/n\) of \(C/n\).
Any two distinct reduced fractions with denominators at most
\(2X\) differ by at least \(1/(4X^2)>2X/n\). Hence the nearest
fraction with that denominator bound is exactly \(E/n\).
One continued-fraction approximation exposes the divisor \(q\).
This works without a lower bound on the gcd of one preselected
endpoint. An isolated pair can evade the calculation.

The replay reached 1,338 nonempty windows and recovered the shared
endpoint in all 124 with multiple pairs. An independent enumeration
of 3,230,333 centers over 709 admissible parameter pairs found
7,724 nonempty centers, 152 with multiple pairs. Every one of the
152 gave the correct last convergent at each of three translations
by \(0,\pm n\). An independent three-row LLL implementation
recovered every required large endpoint at 1,302 qualifying centers.
For example \(n=157467,\ C=52488,\ X=3\) has pairs
\(\{52489,52491\},\{52485,52489\}\). The common endpoint is
\(n/3\), and the lattice also returns it.

## Eliminating all binary centers at once

Let \(L\mid n-1,\ B=(n-1)/L,\ C=\alpha L\) with positive
integer \(\alpha\). Seek distinct offsets \(|e|,|f|\le X\)
with both endpoints nonzero modulo \(n\) and
\[
                     (C+e)(C+f)=k n.
\]
There is no pair if \(C+X<\sqrt n\), or if
\(\alpha+BX<\sqrt n\). For the second test multiply each
endpoint by \(B\), giving \(Be-\alpha,Bf-\alpha\bmod n\).

Otherwise suppose
\[
                (C+X)^2/n+X^2<L .
\]
Reducing the equation modulo \(L\) now forces \(k=ef\),
including the sign. Thus
\[
                     kB=\alpha(C+e+f).
\]
If \(\gcd(L,B)>2\alpha X\) this forces \(e+f=0\), incompatible
with \(k=ef\le0\) and \(kB=\alpha C>0\). If instead
\(4\alpha X<B\), the only possible \(k\) is the nearest integer
to \(\alpha C/B\). One quadratic with sum
\(kB/\alpha-C\) and product \(k\) recovers all offsets.
The congruence \(k=ef\) alone does not exclude a pair. An early
check caught \(n=65,L=16,\alpha=1,X=3\), which has
\(e=-3,f=-1,k=3\). The corrected rules passed 91,571 direct
small windows including 24 positive windows, plus four planted
positive cases.

For \(n=1+A2^M,\ A=29s^2<2^{63},\ M=332\,192\,807\), take
\(L=2^t,\ 0\le t\le M\). The following intervals **never**
contain a mixed pair for any label in the pool.

| Allowed \(\alpha\) | Half-width \(X\) |
|---:|---:|
| 1 | \(2^{83\,048\,170}\) |
| 1 through \(2^{64}\) | \(2^{83\,048\,140}\) |

To see this, write \(Y=\sqrt n\). If the two small-product
tests fail, then \(Y/(2\alpha)\le L\le2XY\) and \(C\ge X\).
Hence
\[
 \frac{(C+X)^2}{nL}\le\frac{8\alpha^2 X}{Y},\qquad
 \frac{X^2}{L}\le\frac{2\alpha X^2}{Y}.
\]
Both bounds sum to less than one at the stated sizes. Also
\[
 \gcd(L,B)=\min(L,2^{M-t}),\qquad
             2^{M-t}=\frac{n-1}{A L}\ge\frac{Y}{4AX}.
\]
Both entries of the minimum exceed \(2\alpha X\), as
\(8A\alpha X^2<Y\). This rules out the pairs. The conclusion
covers shifts of the center by multiples of \(n\) and, after
changing signs, negative centers. It concerns mixed pairs.
A single endpoint with a large gcd can occur without its partner.

## A stronger bound on each individual binary endpoint

For \(C=\alpha 2^t\) put \(g=\gcd(n,C+e)\), even if the
other endpoint is unknown. Suppose \(g<n\). We get three simultaneous relations
\[
 g\mid C+e,\qquad g\mid A2^{M-t}e-\alpha,\qquad
 g\mid \alpha^2 2^{\max(0,2t-M)}
               +A e^2 2^{\max(0,M-2t)}.
\]
The last follows by squaring \(e=-C\bmod g\) and using
\(A2^M=-1\bmod g\). The final integer is strictly positive.
If \(g>2\max(\alpha^2,A e^2)\), the first two give
\[
       g/(2\alpha)<2^t<2(n-1)|e|/g .
\]
Both linear expressions are nonzero. If the second vanishes
then \(C+e=ne\), contrary to \(g<n\).
For \(2t\le M\) substitute the lower bound for \(2^t\)
into the final relation. For \(2t\ge M\) substitute the upper
one. In either case a proper gcd satisfies
\[
 g\le2\max(\alpha^2,A e^2)\quad\text{or}\quad
                  g^3\le 8A(n-1)\alpha^2 e^2 .
\]
Thus every **proper** gcd lies below \(\sqrt n\) at
\(X=2^{83\,048\,170}\) for \(\alpha=1\), or at
\(X=2^{83\,048\,110}\) for \(1\le\alpha\le2^{64}\).
At the lattice radius \(2^{55\,365\,470}\), the entire
64-bit range has \(g<2^{147\,641\,335}\). Therefore the
single-endpoint lattice test can skip all these centers.
The additional replay checked all three divisibilities on 51,030
offsets and the size bound whenever applicable, including 309
proper gcds. The same 1,310,976-offset comparison took 2.335 ms
by lattice and 249.493 ms by scanning on this repeat.

The built-in root \(P=58S,\ S=2^{166\,096\,403}s\), with
\(P^2=-58\bmod n\), gives a complementary exclusion for the
**single** large-gcd test. Suppose \(cC=a+bP\bmod n\) with
\(c\) a unit. A divisor \(g\) of \(n,C+e\) divides
\((a+ce)^2+58b^2\). When
\((|a|+|c|X)^2+58b^2<\sqrt n\), a gcd of at least \(\sqrt n\)
requires that norm to vanish. Then \(C+e=0\bmod n\), a
trivial endpoint. The [inverse jump test](proth_diffusion_fareyinversejump.md)
handles other uses of this root.

## Cost

A low-priority M4 thread took 0.724029 internal CPU seconds,
1.14 elapsed and 42,418,176 peak resident bytes on the initial complete
replay. With the single-endpoint checks it took 0.590672 CPU
seconds, 0.78 elapsed and 42,483,712 peak resident bytes. The independent center and lattice check used 0.95
elapsed and about 26.8 MB peak. Development runs took additional
CPU. GPU and Colab use was zero. Prize-size lattice timing and
a sampler placing enough useful centers remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjump.py
~~~
