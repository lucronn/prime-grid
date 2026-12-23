# A partial gcd sieve on a smaller sphere

For any selected set of primes, the [three-square calculation](proth_diffusion_sphere.md)
with a partial pair gcd check has an exact parity formula with squared
radius \(2S\) in place of \(S^2\). At **six eligible prize-size labels**
each sieve restricted to primes through **5,000,000** retains a specific
off-center slice of odd parity. The full gcd test makes that slice even.
Other slices can cancel the extra bit, so these witnesses establish a
limit on individual slice removal. The six primality decisions remain
open. [Replay](proth_diffusion_partial.py)

## The two counts

Take \(S=9\bmod12,\ S>0\). In the candidate progression
\(S=(n+1)/2,\ n=1+h2^m\). All coordinates below are positive.
Let \(P\) be a squarefree product of chosen odd primes after removing
those dividing \(S\). This removal is free on the first sphere since
a prime dividing \(S,x,y\) also divides \(z\).

Count
\[
 x^2+y^2+z^2=S^2,\quad x\ {\rm odd},\quad y,z\ {\rm even},\qquad
 \gcd(x,y,z)=1,\quad \gcd(x,y,P)=1.                               \tag{1}
\]
After swapping \(y,z\), only the diagonal and the retained triples
with \(\gcd(x,z,P)>1\) contribute to the parity. The diagonal
contributes \([S\text{ is a power of }3]\) by the earlier calculation.

An alternative with the same parity is
\[
 r^2+u^2+v^2=2S,\quad r,u\ {\rm odd},\quad v\ {\rm even},\qquad
 \gcd(r,u,v)=1,\quad \gcd(r,P)=\gcd(u,v,P)=1.                     \tag{2}
\]
The center \(z=S-1\) corresponds to \(r=1\). For an eligible label
the largest \(r\) in (2) is below \(\sqrt{n+1}\), still exponential
in the bit length of the candidate.

### Proof by individual slices

Three cannot divide any coordinate of either primitive triple.
Both squared radii vanish modulo three, so one vanishing coordinate
would force all three to vanish. For (1) put
\[
 A=S-z,\qquad B=S+z,\qquad N_z=AB=2\bmod3.
\]
In particular \(N_z\) is nonsquare. At a prime divisor of \(N_z\)
call the prime restricted when it divides \(zP\). Any prime
\(3\bmod4\) must have even exponent for a representation to exist.
A restricted prime of this type precludes a representation, since
it would divide both \(x\) and \(y\). Each split prime of exponent
\(e\) contributes \(e+1\) Gaussian factor allocations, or two
allocations if restricted, since only the two whole orientations
avoid a common divisor. Divide the product by two for conjugation.
The nonsquare norm rules out fixed orientations.

For odd parity the product before division has exactly one factor
of two. Thus exactly one prime has odd exponent, and any restricted
prime dividing \(N_z\) has to be that prime. Every prime shared by
\(A,B\) divides \(z\), hence is restricted. All prime exponents
other than the unique odd one are therefore even and confined to
one of the two factors. Exactly one of \(A,B\) is a square.

Write this square \(r^2\), so \(z=|S-r^2|\) and the other factor
is \(T=2S-r^2\). Conversely every odd \(0<r<\sqrt{2S}\) prime
to three gives such a slice. Indeed \(T=2\bmod3\) is nonsquare,
and \(z\) is even, positive and less than \(S\).
If \(q\mid\gcd(r,P)\) then \(q\nmid T\) since \(q\nmid2S\).
Its positive even exponent in \(N_z=r^2 T\) is restricted, giving
zero parity.

For \(\gcd(r,P)=1\), a prime dividing \(T\) divides \(z\) exactly
when it divides \(r\), by \(z=|T-r^2|/2\) and oddness of \(T\).
Thus primes of \(T\) are restricted identically in (1) and (2).
The extra even exponents from \(r^2\) at shared primes preserve the
whole-orientation rule. At a prime of \(r\) outside \(T\) there is
no restriction, and the extra square contributes an odd allocation
count. Hence the two slice parities agree.

## Six explicit surviving slices

Let \(m=332192807,\ k=(m-1)/2\). Choose odd \(c,a\) with
\(p=2c^2-a^2\) prime, \(p=17\bmod24\), and choose \(b>0\).
Write
\[
 X=b2^k,\qquad h=pb^2,\qquad S=1+pX^2,\qquad
 r=(a+pX)/c,\qquad w=(1-aX)/c .
\]
Then \(r=a w+2cX\) and expansion gives \(r^2+p w^2=2S\).

| Label \((h-2)/3\) | \(h\) | \(p\) | \(c\) | \(a\) | \(b\) |
|---:|---:|---:|---:|---:|---:|
| 376,598 | 1,129,796 | 41 | 5 | −3 | 166 |
| 60,835,178 | 182,505,536 | 89 | 7 | −3 | 1,432 |
| 6,715,813 | 20,147,441 | 41 | 9 | −11 | 701 |
| 49,951,445 | 149,854,337 | 17 | 11 | 15 | 2,969 |
| 54,666,666 | 164,000,000 | 41 | 21 | −29 | 2,000 |
| 15,023,530 | 45,070,592 | 3,593 | 53 | −45 | 112 |

For each row the replay checks the [archived selection](proth_diffusion_walk.md),
primality of \(p\), and \(\gcd(c^2,1-aX)=c\). Thus \(r,w\)
are odd integers coprime to \(c\), using \(\gcd(a,c)=1\).
Since \(\gcd(w,2X)=1\), the formula for \(r\) gives \(\gcd(r,w)=1\).
The replay checks \(q\nmid rw\) for all 348,513 primes
\(q\le5000000\), including \(p\). It computes \(2^k\bmod q\)
once per prime and shares it across the six rows. The test at
primes dividing \(c\) follows from the separate computation
modulo \(c^2\).

Since \(r>1,\ |w|>1\), the slice \(z=|S-r^2|\) lies strictly
between zero and \(S-1\). It has
\[
       N_z=p(rw)^2,\qquad \gcd(S,z)=\gcd(r^2,pw^2)=1 .
\]
The two-square parity is odd because \(p\) occurs once and all
other prime exponents are even. The only prime through 5,000,000
in \(N_z\) is \(p\), whose exponent one already prevents a common
divisor. Hence every subset of those primes gives odd parity in
(1). Full pair coprimality instead gives even parity since \(N_z\)
has at least two distinct prime divisors. The bound on the tested
primes pertains to the auxiliary \(rw\). The search's trial bounds
on \(n\) concern a different integer.

## Checks

The replay enumerated 2,742 primitive triples of squared radius
\(S^2\) and 250 of squared radius \(2S\) for 37 values
\(S=9,21,\ldots,441\). It tested all 512 subsets of the primes
from 5 through 31 at each value, removing redundant primes of \(S\).
All 18,944 checks agreed on (1), the swap count and (2).
In 9,216 checks the partial result differed from full pair
coprimality. This is a count on the stated inputs and masks.

For example \(S=129\) gives the prime \(n=257\). At primes
5, 7 and 11 the reduced triples \((u,v,r)\) are
\((1,16,1)\) and \((5,8,13)\). The extra slice \(z=40\)
has norm \(13^2\cdot89\) and flips the answer to zero.
A separate check verified 43 small witnesses of the explicit
quadratic construction by factoring their shifted arguments.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_partial.py
~~~

The replay used 2.3367 CPU seconds inside the script, 2.54 seconds
elapsed and 113,278,976 bytes peak resident size on one low-priority
thread. GPU and Colab time was zero.
