# Choosing roots with short rational representations

A continued fraction can recover every root of the form \(u/v\bmod n\)
with \(2u^2v^2<n\) from its square alone. This works across all
denominator sizes at once. On the [screened block](sieve.json) such
inputs cover less than \(2^{-166096390}\) of uniform draws.

Biasing the draws toward these roots introduces a second problem. A
[six-qubit screen](phase_screen.md) relying on square invariance to
reduce an intended 86.6% hit rate to at most 34.6% on a composite would
already reveal a factor on **more than 31.8609%** of random vertices.
The analogous threshold for the [pair screen](shift_budget.md) is
**28%**. Yet if each unit root has sampling probability at most
\(2^{-120000000}\), the chance of finding the required second root
is below \(2^{-3230908}\).

These thresholds apply when the chosen root signs would produce the
high rate even on the composite, and the low rate is required for
**every** function of the square. A separate arithmetic reason for
a particular sign or sampler to behave differently on composites
would need its own analysis.

## Recovering the entire list

Let \(n\ge3\) be odd. Use reduced integers \(u,v\) with \(v>0\) and
\(\gcd(v,n)=1\). First consider a fixed box \(|u|\le U,\ v\le V\)
with \(UV<\sqrt n\). Two representations with the same square force
\[
 n\mid (uv')^2-(u'v)^2.
\]
The absolute difference is at most \((UV)^2<n\), so the roots agree
up to sign. Every even assignment on these roots therefore extends
to a function of the square for any modulus.

Now use the larger family
\[
 H=\lfloor\sqrt{(n-1)/2}\rfloor,\qquad
 A_n=\{u/v\bmod n:\ |u|v\le H\}
\]
under the same reduction and denominator rules. Each nonzero root has
\(|u|,v\le H\), and zero uses \(0/1\). Two representations of the
same root coincide because \(|uv'-u'v|\le2H^2<n\).
Counting all possibilities even before the coprimality restrictions gives
\[
 |A_n|\le1+2\sum_{v=1}^{H}\lfloor H/v\rfloor
 \le1+2H(1+\ln H).
\]
The block has \(2^{b-1}\le n<2^b\) with \(b=332192839\).
Thus \(H<2^{166096419}\), giving the uniform bound above.

Given \(0\le z<n\) and \(z=(u/v)^2\bmod n\), there is an integer
\(j\) with \(zv^2-jn=u^2\). Since \(\gcd(u,v)=1\), the fraction
\(j/v^2\) is reduced and
\[
 \left|\frac zn-\frac{j}{v^2}\right|
   =\frac{u^2}{nv^2}<\frac{1}{2v^4}.
\]
Legendre's continued-fraction theorem puts \(j/v^2\) among the
convergents of \(z/n\). This includes \(0/1\) and exact equality.
For each convergent \(j/q\), keep square denominators \(q=v^2\)
with invertible \(v\), test whether \(zq-jn\) is an integer square
\(u^2\), and check reduction and the size bound. Return both signs.
Every returned pair satisfies the original congruence. The Euclidean
algorithm has at most \(2b+2\) convergents since denominators at
least double every two steps. The count alone gives no timing
guarantee for processing residues of this width.

Call \(r\in A_n\) an alias of \(t\in A_n\) when \(r^2=t^2\bmod n\)
and \(r\ne\pm t\bmod n\). Any such pair gives
\(1<\gcd(t-r,n)<n\) because \(n\mid(t-r)(t+r)\). For example,
\(z=4\bmod15\) gives the convergents \(0/1\) and \(1/4\) with square
denominators and residuals 4 and 1. The roots 2 and \(1/2=8\bmod15\)
reveal the divisor 3.

## How often must a sampler reveal a factor?

Fix an even intended sign on \(A_n\) and any distribution over
lists of roots indexed by bit strings. Select a random list and
a uniform vertex in it. Let \(\delta\) be the marginal probability
that the root has an alias anywhere in \(A_n\). For each square
choose the majority intended sign under this marginal law, breaking
ties arbitrarily. The resulting fixed function of the square has
error at most \(\delta/2\). Indeed a square without aliases incurs
zero error, and all other squares lose at most half their mass.

Write \(A\) for the average of the intended signs times the bit
parities \((-1)^{|u|}\) on a list, and \(B\) for the same average
after the majority substitution. Every sign change contributes
at most twice its vertex weight. Hence \(\mathbb E|A-B|\le\delta\).
If \(\alpha=\mathbb E A^2\) and the proposed composite ceiling is
\(\beta\) for any function of a square, then
\[
 \alpha=\mathbb E[AB+A(A-B)]\le\sqrt{\alpha\beta}+\delta.
\]
The function \(\alpha-\sqrt{\alpha\beta}\) increases for
\(\alpha\ge\beta\). Inserting \(0.866,0.346\) gives the claimed
lower bound on \(\delta\). For a pair of endpoints use their equal
mixture as the vertex marginal. A changed pair outcome needs at
least one sign error, so the pass rate can drop by at most
\(\delta\), giving \(0.95-0.670=0.28\).

A sampler reaching either threshold by this mechanism can instead
draw one vertex, recover all the roots in \(A_n\) and take gcds.
This reduction needs neither the majority table nor the factorization.
A nonzero nonunit vertex already supplies a divisor directly.

## Counting aliases across all scales

For a screened composite restrict to unit roots \(t,r\) in an alias
pair. Choose positive numerators \(u,u'\) by changing root signs.
Put
\[
 X=uv',\quad Y=u'v,\quad d=\gcd(X,Y),\quad
 X_0=X/d,\quad Y_0=Y/d.
\]
All four input coordinates are units and \(XY\le H^2<n/2\).
The ratio \(h=X/Y\bmod n\) satisfies \(h^2=1\) and \(h\ne\pm1\).
Choose its representative in \([1,n-1]\). Then
\(X_0=hY_0-jn\) with \(\gcd(j,Y_0)=1\). This gives a second
continued-fraction restriction
\[
 \left|\frac hn-\frac j{Y_0}\right|=\frac{X_0}{nY_0}
    <\frac1{2Y_0^2}.
\]
Thus each \(h\) permits at most \(2b+2\) primitive pairs, since the
convergent determines both \(Y_0\) and \(X_0\). Furthermore
\(X_0^2-Y_0^2\) is a nonzero multiple of \(n\), so
\(X_0Y_0\ge\sqrt n\) and \(d<n^{1/4}\).

Each \(X,Y\) gives at most \(2\tau(X)\tau(Y)\) signed choices of
the first root by choosing \(u\mid X\) and \(v\mid Y\). Here
\(\tau\) counts positive divisors. For \(p\ge2^{16}\) and exponent
\(e\ge1\), \(e+1\le p^{e/16}\). For smaller primes,
\[
 (e+1)p^{-e/16}\le\sum_{j=0}^{e}p^{-j/16}
 \le(1-2^{-1/16})^{-1}<32.
\]
This proves \(\tau(m)\le2^{327680}m^{1/16}\) for all \(m\ge1\).
Each odd prime power dividing \(n\) permits only two square roots
of unity. Every prime factor exceeds \(2^{27}\) by the sieve, so
the Chinese remainder theorem gives at most \(n^{1/27}\) choices
of \(h\). The total number of unit roots with aliases is at most
\[
 2(2b+2)\,2^{655360}\,n^{1/4+1/16+1/27}<2^{116769092}.
\]
Multiplying by the maximum probability of a single sampled unit root
gives the stopping rule for arbitrary distributions supported on units
in \(A_n\). Independence among vertices is unnecessary.

## Replay

The [program](rational_roots.py) separately enumerated every allowed
signed fraction, squared the modular roots, then checked the continued
fraction list for **all 88,092 square labels**, including empty lists.
It covered every odd modulus from 3 through 255 and five larger
examples. It checked 292 gcd extractions and the second convergent
argument on 288 unit alias pairs. On \(27263=137\cdot199\),
24 of 858 admissible unit roots had aliases. The first run took
0.139 seconds on one low-priority CPU thread. [Counts and integer bounds](rational_roots.json)

    rtk proxy nice -n 19 uv run --offline --no-project --python 3.12 python -B rational_roots.py
