# Can diffusion reach a factor through nearly idempotent residues?

## Protocol before the reduced runs

Start from the [two-factor count](proth_diffusion_fareyslit.md).
For each odd modulus \(n\), write \(w=2x-1\bmod n\). Score a state
by the absolute value of the centered residue \(r=x(x-1)\bmod n\).
Keep the states with \(|r|\le R\). A mixed root has score zero and
\(x\notin\{0,1\}\). It supplies a proper factor by \(\gcd(x,n)\).

Try nine moves with equal probability. On \(w\) use negation,
translation by either sign of two, doubling with either sign of one
added, the two inverse moves, tripling and division by three.
Division uses modular inverses. Reject moves outside the band and
stay at the same state. This is a symmetric random walk.
Check how many starting states can ever reach a mixed root and
whether a square test with one gcd at the start already exposes
a factor on all such states. Any counterexample falsifies the
proposed shortcut for evaluating the walk.

Use \(n=1+29s^2 2^m\) for \(s=1\) with \(m=11,13,15,17\),
\(s=7\) with \(m=7,9,11\), and \(s=13\) with \(m=5,7,9\).
Choose the largest integer \(R\) with \(n>(5(1+4R)+1)^2\).
Enumerate all states, derive connected components and compare
with exact predictions. Simulate 4,096 independent uniform starts
per modulus, 32 proposals each, Python Random seed 2026121797.
Record mixed-root visits including time zero and compare with
the direct square test on the identical starts. Check all factors.
A separate positive control starts at every predicted mixed state
and constructs a path to its root. Assess the limit for a wider
class of moves on the screened prize inputs before any scaling.
[Replay](proth_diffusion_fareycold.py)

## Result

**The walk found factors on 903 starts. A square test and one gcd
on the initial state found factors on 2,231, including all 903.**
Even unlimited time on this graph could only cover 1,053 of the
40,960 sampled starts. The 903 include starts already at a mixed
root. These are repeated trials on ten small integers, four with
mixed roots. They measure a factor-finding procedure on supplied
states. Generating a uniform state in a narrow band at full scale
would also require work.

| \(n\) | \(R\) | Band states | Mixed roots | Can reach | Direct at start | Reachable starts | Hits in 32 steps | Direct hits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 59,393 | 11 | 24 | 0 | 0 | 0 | 0 | 0 | 0 |
| 237,569 | 24 | 52 | 2 | 6 | 10 | 485 | 425 | 786 |
| 950,273 | 48 | 128 | 2 | 6 | 14 | 168 | 137 | 423 |
| 3,801,089 | 97 | 210 | 2 | 6 | 20 | 128 | 111 | 376 |
| 181,889 | 21 | 52 | 0 | 0 | 0 | 0 | 0 | 0 |
| 727,553 | 42 | 88 | 2 | 6 | 14 | 272 | 230 | 646 |
| 2,910,209 | 84 | 186 | 0 | 0 | 0 | 0 | 0 | 0 |
| 156,833 | 19 | 38 | 0 | 0 | 0 | 0 | 0 | 0 |
| 627,329 | 39 | 74 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2,509,313 | 78 | 156 | 0 | 0 | 0 | 0 | 0 | 0 |

The full enumeration covered 12,161,450 residues. Of 1,008 states
in the bands, 24 could reach a mixed root. The direct test succeeded
on 58. The walk cannot increase coverage after that test. Below,
the proof allows any proposal probabilities, a learned controller,
restarts within the component, and any number of steps. It depends
on the moves and on keeping every state inside the specified band.

## The direct factor test

Write
\[
 D=1+4r\equiv w^2\pmod n,\quad X=1+4R,\quad |D|\le X.
\]
Check whether \(D=j^2\) for an integer \(j\ge1\), and if so take
\(\gcd(w-j,n)\). When \(w\ne\pm j\bmod n\) this gives a proper
factor. Indeed \(n\mid(w-j)(w+j)\) and neither factor is a
multiple of \(n\). Call such a point mixed at scale \(j\).
The scale-one points are precisely the desired mixed roots.
A composite in the [quadratic pool](proth_diffusion_fareypool.md)
has at least two distinct prime factors, so it has such roots.

## Why the walk cannot enter from another state

For an affine step \(c w'=a w+b\bmod n\), define
\[
 E=c^2 D'-a^2 D-b^2,\qquad E\equiv 2ab w\pmod n.
\]
At a mixed state \(D=j^2\), if both \(E^2\) and \(4a^2b^2D\)
are below \(n\) they are equal as integers. For \(b\ne0\)
and \(2ab\) a unit this forces \(w=\pm j\bmod n\), a contradiction.
For \(b=0\) we get \(c^2D'=a^2j^2\). Thus \(D'\) is the square
of the integer \(|aj/c|\). If \(j,a,c\) are units, this new
scale is a unit and \(w'\) is mixed as well.

For the nine moves and \(\gcd(n,6)=1\), the shifted steps have
\(|E|\le 5X+1\) and \(4a^2b^2D\le16X\). The unshifted ones have
\(|E|\le10X<n\), enough to force \(E=0\) directly. The stated
condition \(n>(5X+1)^2\) suffices. Inverses are present. The entire
component of a mixed root \(w_0\) consists exactly of
\[
       w=\pm3^e w_0,\qquad e\ge0,\quad 9^e\le X .
\]
All these states are attainable by reflection and tripling.
A scale-one start cannot divide its scale by three and still
have an integral square. Every path into this component reverses
to a path from it. The direct test therefore works at the first
point of any successful path.

An independent implementation scanned 781,975 residues across
seven moduli and 18 bands including repeated factors. All 154
mixed components matched, and all 614 states in them gave proper
factors. The moduli and radii were 253 (0), 2,779 (1), 4,913
(0 and 1), 7,805 (2), 15,475 (3), 25,025 (0 through 3), and
725,725 (0 through 3 and 19 through 22). The height condition
matters. At \(n=91,R=2\), the mixed root 64 reaches 10 by tripling,
then 19 by doubling and subtracting one. This last point has
\(D=-3\), outside the predicted list. This example also passes
the saved replay.

## Any bounded affine rule at full size

Every [survivor](proth_diffusion_fareydouble.md) has all prime factors
above \(2^{24}\) and \(2^{M+28}<n<2^{M+63}\) at \(M=332\,192\,807\).
Take \(H=2^{16}\) and \(R=2^{166\,096\,380}\). Allow
\(0<|a|,|c|\le H,\ |b|\le H\). The inverse has the same bounds.
Now \(|E|\le3H^2 X\), and \(9H^4 X^2<n\), which also bounds
\(4a^2b^2D\) from above at a square. Consequently every path
from a mixed root stays at mixed states with scales \(j\)
whose prime factors are at most \(H\). Multiplication and
division by coefficients this small can introduce only such
primes. Starting at a mixed root, \(w=jw_0\) up to a sign.
This argument holds even if coefficients depend on the full
history.

Consider a uniform draw from the band. Write \(L=2^{83\,048\,190}\).
There are \(L\) positive odd \(j<2L\). For each prime factor of \(n\)
at most \(L/2^{24}+1\) of these are multiples. There are at most
13,841,369 distinct factors. More than \(L/8\) choices are coprime
to \(n\). For each such \(j\) and every square root of one,
\(jw_0\) is in the band, including for \(w_0=\pm1\).
These points are distinct because \(j^2\le X<n\) determines
\(j\) exactly and then \(j\) can be cancelled.

The numerator has at most the number of square roots of one
times the number of possible smooth positive scales. The sign
is absorbed into \(w_0\). There are 6,542 primes through \(H\).
Their exponents sum to at most 83,048,191. Hence the number of
possible scales is bounded by
\[
 \binom{83\,048\,191+6542}{6542}<2^{98\,611}.
\]
Cancelling the common root count gives a probability below
**\(2^{-82\,949\,576}\)** of ever reaching a mixed root
from a uniform band entry. A simpler count of 27 bits per
exponent gives \(2^{-82\,871\,553}\).

## Allowing fractional linear moves

Now set \(H=2048,\ R=2^{83\,048\,188}\) and allow
\[
        w'=(aw+b)/(cw+d)\bmod n
\]
with coefficient magnitudes at most \(H\), nonzero determinant
and invertible denominator. A nonzero determinant is automatically
a unit because \(2H^2<2^{24}\). Inverse moves satisfy the same
bounds. The case \(c=0\) follows by the affine calculation.
For \(c\ne0\) and \(D=j^2\), put
\[
  Q(t)=(at+b)^2-D'(ct+d)^2 .
\]
The product \(Q(j)Q(-j)\) is divisible by \(n\), since the
even polynomial \(Q(t)Q(-t)\) has the same value modulo \(n\)
at \(t=j\) and at \(t=w\), where \(Q(w)=0\bmod n\).
Each factor has absolute value at most \(8H^2 X^2\), and
\(64H^4 X^4<n\). Thus one vanishes over the integers.
At that signed value of \(j\) the rational image is an integer
of magnitude \(k\), with \(D'=k^2\). The denominator cannot
vanish there since the determinant is nonzero. It divides the
determinant since it divides the numerator. Applying this to
the inverse as well gives \(j,k\le2H^2+H<2^{24}\). In particular
\(k\) is a unit.

At the signed input used above the image is \(\pm k\).
The original mixed \(w\) agrees with that input modulo at least
one prime factor of \(n\), as \(w^2=j^2\bmod n\) with \(j\) a unit.
Its image thus cannot equal the opposite sign globally. Injectivity
excludes equality to the same sign globally. Therefore \(w'\)
is again mixed. All states in this larger component also give
a factor by the direct test.

Each nonaffine step resets the scale to at most \(2H^2+H\).
Between such steps the part supported on primes above \(H\)
can only stay fixed. It is below \(2^{24}\). The remaining part
uses the 309 primes through 2048, with at most 26 bits per exponent.
The preceding uniform bound now uses \(L=2^{41\,524\,094}\).
It gives probability below **\(2^{-41\,516\,033}\)**.

A separate check explored every nonsingular coefficient tuple of
height three from all mixed roots at \(R=60\) and moduli
\(23q,\ 31^2q,\ 29\cdot37q\), \(q=2^{61}-1\). It tried 67,584
moves from 32 reachable states. The 1,240 admissible moves included
696 with \(c\ne0\). Every endpoint passed the direct test.

## Cost and scope

The uniform probability bounds refer to a supplied point inside
the specified band. An earlier stage could concentrate mass very
differently. For any entry distribution, a successful in-band walk
of the indicated type already has a factor available at entry.
This leaves the cost of generating those special starting points
or jumping across the band boundary. The direct test itself uses
a modular square, an integer square test and at most one gcd.
A failed test leaves the candidate unresolved.

The final low-priority one-thread M4 replay took 0.97898 internal
CPU seconds, 1.23 elapsed and 41,271,296 peak resident bytes.
The independent component check took 0.120946 CPU seconds,
0.30 elapsed and 26,411,008 peak resident bytes. Development runs
used additional CPU. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycold.py
~~~
