# A prime position from one fractional window per cutoff

The [351-prime pattern](grid_radial_crowd.md) replaces a position
\(p-1\) by its complementary divisor \(d=T/(p-1)\). In the
[62-batch construction](grid_radial_common_density.md) this makes
every eligible d at most 105 bits long, including primes that come
from other divisors of the random multiplier. The sum of these d
values fits in 210 bits. One 213-bit window in a finite sum gives
this total for any prefix. The exact finite sums were far slower
than separate tests on small examples. [Replay](grid_radial_crowd_window.py)

The [shared multinomial experiment](grid_radial_multinomial.md) replaces
those finite sums with three integers and a weighted fractional sum.
It found a prime on all 28 nonempty controls in this study and
detected all eight empty cases.

## Position rule

Use \(N=332192810,\ X=2^N,\ Q=2^{110731752}\), the certified step
\(Q\le q<2Q\), and the random k and 96-bit W of the construction.
Set \(E=2kW,\ T=qE\). We have
\[
   2^{95}X<T<2^{105}X<q^3,\qquad E<X,\qquad q\nmid E.
\]
This uses \(X\le2qk<512X\). Consider every prime \(X<p\le T+1\)
with \(p-1\mid T\). Since \(p-1>E\), q divides \(p-1\).
Each intended prime \(1+2qka\) is present with \(d=W/a\).
Any extra prime still has 100,000,001 through 100,000,032 digits
and \(p<q^3\), so the same [order and discriminant proof](grid_radial_common.md)
applies. We have \(d<2^{105}\). This argument avoids factoring k.

For \(X\le R\le T\) use the rational tail
\[
 C_R=\sum_{j=R}^{T}\frac{1}{j+1}
             \sum_{i=0}^j(-1)^i\binom ji i^T.
\]
The second power \(i^E\) in a [difference of Hasse sums](proth_divisor_zeta.md)
vanishes under every one of these finite differences because \(E<R\).
The inner sum is divisible by \(j!\), by the formula for counting
surjections. For composite \(j+1>4\), \(j+1\mid j!\). For prime
\(p=j+1\), the signed binomial coefficients are all one modulo p
and the sum is \(-1\bmod p\) exactly when \(j\mid T\), zero otherwise.
Hence for an integer J we have
\[
 C_R=J-S,\qquad
 S=\sum_{\substack{p\ {\rm prime}\\p-1\mid T,\ p-1\ge R}}\frac1p.
\]
Equivalently, outer indices \(j\nmid T\) can all be dropped if only
the fractional part is needed.

Write \(U=\sum d\) over these primes. Then
\[
 0\le U<2^{210},\quad TS=U-\sum d/p,\quad
 0\le\sum d/p<2^{210}/X.
\]
Take \(A=2^{N+107}\) and read
\(y=-\lfloor A C_R\rfloor\bmod 2^{213}\). The integer term drops
out, and \(AS<2^{212}\) gives \(y=\lceil AS\rceil\) exactly. Therefore
\[
             U=\operatorname{round}(Ty/A).
\]
The positive rounding error is less than \(T/A<1/4\) and the
negative error is below \(2^{210}/X\). Only the top bits of T are
needed for this last multiplication if the rounding margin is respected.

For a prefix \(d\le b\) set \(R=\max(X,\lceil T/b\rceil)\).
Test the whole family once. When nonempty, binary search for the
least b giving a positive result. At most 105 further reads give
a prime \(p=1+T/b\). The procedure needs the ordinary fractional
bits at the indicated depth. Modular arithmetic at 213 bits alone
cannot supply them.

## Preserving the probability and proof

The [existence bound](grid_radial_common_density.md) exceeds
0.50285711401 for the original labels. Allowing additional labels
only enlarges the event. We can try fixed bases 2 and 3 on the one
returned prime. Extend the [two-base counting proof](grid_radial_common.md)
with \(L=2^{110730582}\), so \(L^2\ge2^{N+105}/Q\).
At most \(256L^3/N\) primes above X can miss both bases in this
larger interval. For each prime there are at most two eligible
steps q. For fixed p, q and d the equation \(2qkW=d(p-1)\) fixes k.
Using the bound \(2^{452}/Q\) per step and \(Q/X\) per k gives
\[
    \Pr(\text{some double miss})\le
        \frac{256 L^3}{N}\frac{2\cdot2^{452}}{X}
                \cdot62\cdot2^{105}<2^{-520}.
\]
The last inequality reduces to \(62\cdot2^{22}<N\). Thus exact
evaluation followed by the two-base tests has success probability
above 50.2857114% under the specified sampling rule. This still
requires producing q and the fractional windows.

## Why short linear recurrences fail on the natural arrays

After flattening the expression, the weight of \(i^T\) is
\[
 u_i=(-1)^i\sum_{\substack{j\in I\\j\ge i}}\binom ji/(j+1).
\]
Allow any replacement by rational \(v_i\) satisfying
\((v_i-u_i)i^T\in\mathbb Z\) term by term. For an odd prime p
such that \(p-1\in I\) and no other retained \(j+1\) is divisible by p,
the even indices \(0<i<2p\) obey
\[
                        p v_i\equiv [i<p]\pmod p.
\]
The change is integral at p, and the one exceptional denominator
contributes exactly the step by the signed binomial congruence.

For the whole tail at \(R=X\), choose a prime \(0.6T<p<0.8T\).
Such a prime exists by Nagura's interval theorem applied at
\(\lceil0.6T\rceil\). Only \(j=p-1\) contributes at p. With
\(s=\lfloor T/10\rfloor\), form the s by s matrix with entries
\(p v_{p-1+2(a+b-s+1)}\), indexed from zero. Its reduction is one
on and above the reverse diagonal and zero below. Its determinant
is a unit at p, so its rational rank is s. A sequence given by a
constant-coefficient rational recurrence of order r from the start
has such matrices of rank at most r, including equally spaced row
and column indices. This follows by factoring through the r-dimensional
state of the recurrence. Thus \(r\ge s\).

**Dropping all outer indices that do not divide T.** Now take any
subset of the divisors in the tail containing \(p-1\) at an intended
prime \(p\le2^{44}X\). If another retained \(j=mp-1\) existed with
\(m\ge2\), then \(m\le d=T/(p-1)\) and
\(j\mid mT=d(j+1-m)\). This implies \(j\mid d(m-1)\), impossible
since \(0<d(m-1)<2^{210}<p-1\). The same step holds. Take
\(s=(p-1)/2\), using even indices 2 through \(2p-4\), within the
full length T since \(T>2^{95}X\). This gives order at least \(X/2\)
for the flattened sequence over that range, including any terminal
zero weights. Methods that shorten the array, change several terms
jointly or evaluate only an approximation require separate analysis.

**Replacing the powers.** For any integer sequence f that is periodic
modulo p with period p and has a nonzero complete sum modulo p,
the matrix \(f(i+j)\) for \(0\le i,j<p\) has rank p modulo p.
Reversing the column indexing cyclically gives convolution by
\(\sum_{i=0}^{p-1}f(i)z^i\) modulo \(z^p-1=(z-1)^p\). Its value
at one is nonzero, making it invertible. This applies to \(i^T\)
at a hit and to replacements preserving those two properties.
These results concern linear recurrence representations. A direct
power is itself a compact nonlinear expression.

## Controls

* For \(X=128\), 36 small spans \(T=qE\) gave 12,462 exact rational
  tails. Each prefix result agreed with independent prime flags.
  Eight families were empty, fifteen had one prime, twelve had two
  and one had three. The 78 search queries located the largest prime
  in every nonempty family, and an independent order witness verified
  each returned value. The replay adapts the scale and window width
  to each small case.
* Preparing all tails by finite differences and looking up the
  requested values took 0.995 CPU seconds. Enumerating divisors
  and checking all candidates with FLINT took 0.000217 seconds in
  that run. These timings compare those implementations at tiny sizes.
* With the viewer's \(T=367567200\) and \(X=2^{20}\), the 33 qualifying
  primes gave \(U=3864\). All 350 prefix reads matched, returning
  367,567,201. This check used reciprocal inputs derived from the grid.
* Five full and five pruned weight matrices had the predicted ranks,
  including rational corrections by \((3i-5)/i^T\). Five further
  matrices checked the periodic power argument.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_crowd_window.py
~~~
