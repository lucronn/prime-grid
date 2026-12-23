# Reciprocity before generalized Fermat trial powers

For \(K=2^{20}\) and \(N=(2^a v^4)^K+1\) with \(a=215\) or 223,
an extra quartic character of 2 can reject an entire trial prime
simultaneously for all \(v\). A separate combination of characters
reduced **46,336** individual power comparisons to **8,910** on a
small prize-width sample and retained all **62** factor incidences.
For product grids, matching exact residues directly was more useful.
Two implementations found the same **278 distinct composites** among
12,677,302 separate candidates at ten selected trial primes. These
are additional examples on a different family from the Proth parity list.

The gains apply to trial factoring. At a fixed trial limit the same
divisors are found. The full base-three proof still requires about
\(3.4\cdot10^8\) modular steps. [Replay](gfn_reciprocity.py)

## An explicit lift of the forced order

Take \(K=2^k\), \(k\ge2\), \(B=2t^2\) and \(N=B^K+1\).
Every prime divisor \(q\) sees \(B\) of order \(2K\).
There is a cheap square root even before knowing \(q\).
Put \(X=B^{K/4}\) and \(H=t(X-X^3)\). Modulo \(N\),
\[
 X^4=-1,\qquad (X-X^3)^2=2,\qquad H^2=B,\qquad H^{2K}=-1 .
\]
Thus \(H\) has order \(4K\) at every prime divisor, so \(q=4Kj+1\).
The same progression follows from the earlier quadratic test since
\(q=1\bmod8\) and \(B\) is twice a square. Now
\[
 (-1)^j=H^{(q-1)/2}=(t/q)\,2^{(q-1)/4}\pmod q,
\]
where the parenthesized term is a Legendre symbol. The sign at 2
is shared by the whole list. If \(t=2u^2\), then \((t/q)=1\).
In particular \(B=8u^4\), including \(u=2^{53}v\) and \(2^{55}v\)
in the two grids, allows a single check per trial prime.

## Which filters remain after the lift?

More generally let \(B=2^a v^{2^r}\), \(a\) odd positive and \(r\ge1\).
For each \(q=4Kj+1\) and \(v\) a unit, set
\[
 D=2^rK,\quad g=\gcd(D,q-1),\quad w=(q-1)/g,\quad
 y=-2^{-aK}\bmod q.
\]
Then \(q\mid N\) requires \(v^D=y\). In the cyclic group there are
exactly \(g\) roots if \(y^w=1\) and none otherwise. In the soluble
case take
\[
 \eta=y^{(D/g)^{-1}\bmod w}.
\]
At \(w=1\) use \(\eta=1\). Then the exact condition is \(v^g=\eta\).
Consequently, for every \(d\mid w\), the character of \(v\) must satisfy
\[
 v^{(q-1)/d}=\eta^{w/d}.
\]
For \(r=2\), \(g=D=4K\) and \(w=j\). At odd \(j\) the roots have
both quadratic signs equally often. At even \(j\) the sign is fixed,
and at \(4\mid j\) the quartic symbol is fixed too. For \(3\mid j\)
there is also a cubic requirement. These filters are simultaneous.

### Predicted reduction from further dyadic powers

Assume trial primes behave uniformly among the allowable progressions,
the 2-primary component of 2 behaves like a uniform square, and \(v\)
is uniform among units. For \(e=v_2((q-1)/K)\ge2\) the modeled
frequency is \(2^{1-e}\). The whole-prime check has conditional pass
rate \(2^{1-\min(r,e)}\). Indeed for a generator and discrete log
\(\ell\) of 2 the requirement is
\[
 a\ell=(q-1)/(2K)\bmod 2^{\min(r,e)} .
\]
The right side is even and \(a\) is odd, fixing one class among the
even logs. The quadratic filter on \(v\) retains half if \(e>r\);
the strongest available quadratic or quartic filter retains a
fraction \(2^{-\min(2,\max(0,e-r))}\).

Summing over \(e\) gives the following fractions relative to testing
every base in the \(4Kj+1\) progression.

| Last filter included | General retained fraction | \(r=2\) |
|---|---:|---:|
| Whole-prime image | \(1/3+(2/3)4^{1-r}\) | \(1/2\) |
| Quadratic | \(1/3+(1/6)4^{1-r}\) | \(3/8\) |
| Quartic | \(1/3+(1/24)4^{1-r}\) | \(11/32\) |
| Quartic plus cubic | \(2/9+(1/36)4^{1-r}\) | \(11/48\) |

The last row also assumes independence of the two nonzero prime
classes modulo 3. Half the primes allow the cubic test, which then
retains one third. This gives the extra factor \(2/3\).
Increasing \(r\) alone has diminishing returns. For \(e=2\), a
quarter of the original comparisons survive the whole-prime test
when \(r\ge2\), and no further dyadic symbol of \(v\) can help there.

## Evaluating the characters on smooth inputs

Write \(v\) as a product of primes from a small alphabet, excluding 3.
Use quadratic reciprocity at odd alphabet primes and \((2/q)=1\).
For \(d=3,4\) use the Eisenstein or Gaussian ring with
\(T^2-(d-4)T+1=0\), respectively. Find a primitive \(d\)-th root
\(z\) modulo \(q\), then take a primary associate
\(\pi=A+BT=\gcd(q,T-z)\), of norm \(q\). Thus \(T\) reduces to \(z\)
modulo \(\pi\). Use \(\pi=1\bmod3\) for the cubic calculation, and
\(B\) even with \(A+B=1\bmod4\) for the quartic calculation.

By cubic and quartic reciprocity the \(d\)-th symbol of an alphabet
prime \(p\) at \(\pi\) is the symbol of \(\pi\) at the rational
denominator \(p\), away from the ramified prime. Rational signs
have trivial symbol here. In the quartic reciprocity sign the
factor \((p^2-1)/4\) is even at odd \(p\). For the supplementary
quartic symbol at 2, \(q=1\bmod8\) gives \(4\mid B\) and
\((2/\pi)_4=i^{-B/2}\).

A rational unit at denominator \(p\) has trivial symbol. In the
inert case this follows from \(p-1\mid(p^2-1)/d\), and in the split
case the two local exponents cancel. Thus for \(B\ne0\bmod p\)
the table index is simply \(x=A/B\bmod p\), and for \(B=0\bmod p\)
the result is one. Precompute the following expressions for
\(Z=x+T\) in the quadratic ring modulo \(p\).

* If \(p=-1\bmod d\), use \(Z^{(p^2-1)/d}\).
* If \(p=1\bmod d\), use \((Z/\bar Z)^{(p-1)/d}\). At one split
  embedding the second factor contributes the inverse of its
  power because the two reductions of \(T\) are inverses. Entries
  with zero norm cannot occur at \(q\ne p\).

The answers are powers of \(T\), so the exponents just add when
combining small primes. The replay independently powered every
alphabet prime at the trial modulus for 2,436 comparisons. The
reciprocity mechanism takes additional setup and lookups. It is
most attractive when many inputs share a small alphabet.

## Distinct candidates, proof and timings

Each large example has \(3\nmid v\). For \(a=223\) take
\(2^{24}\le v<2^{25}\). For \(a=215\) take
\(v=pb\) with \(16384<p<65536\) prime,
\(4096\le b<8192\), \(3\nmid b\). The respective \(B\) ranges are
between \(2^{319}\) and \(2^{323}\), and between \(2^{319}\)
and \(2^{331}\). Even the lower limit exceeds 100 million decimal
digits after taking the \(K\)-th power. In both cases \(v^4<2^a\).
For prime \(N\), \(N=5\bmod12\), so \(3^{(N-1)/2}=-1\bmod N\).
Conversely a match forces the order at every prime divisor to
contain the full 2-part of \(N-1\), at least \(2^{aK}>\sqrt N\).
This gives a deterministic Proth proof.

The first experiment sampled 256 distinct products of two smooth
axes at \(a=223\). Each axis lies between 4096 and 5792, and has
prime factors through 113, excluding 3. Every \(q=4Kj+1\) prime
with \(1\le j\le2048\) was included, giving 181 primes.

| Stage | Comparisons retained |
|---|---:|
| Original progression | 46,336 |
| Whole-prime filter | 20,736 |
| Quadratic | 15,071 |
| Quartic | 13,448 |
| Quartic and cubic | 8,910 |
| Actual factors | 62 |

All 62 survived every filter. The script also checks 800 root
identities and 8,000 small prime and base combinations exhaustively.

For a product \(v=ab\), a stronger option is to hash \(a^g\) and
match it to \(\eta/b^g\). Store every axis with a given key. The
smooth version obtains axis powers by multiplying precomputed prime
powers. The existing product-grid method already uses two-sided
matching. On eight soluble trial primes the full smooth grid of 47,185
distinct products gave the same 3,050 hits as 377,480 direct checks.
One low-priority Python run took 0.00411 CPU seconds for the joins
and 0.40723 seconds for individual powers. The comparison excludes
generation of the axes and trial primes for both methods.

For the second grid, \(p>b\) and \(p\) prime guarantee uniqueness,
giving \(4642\cdot2731=12677302\) distinct parameters. The ten
first primes with \(j>131072\) gave three soluble lists.
The ten whole-prime checks and three joins took 0.03653 CPU seconds.
An unfiltered implementation hashing the opposite side, folding
\(2^{215}\) into the key and directly verifying every match, took
0.12797 seconds. Both gave 278 factor incidences on 278 different
parameters. One example is
\[
 549789368321\mid (2^{215}\cdot71967235^4)^{1048576}+1,
 \quad 71967235=17489\cdot4115.
\]
These are ten trials in a narrow interval, without a complete
trial-factor cutoff. Their reduction rate depends heavily on which
trial primes pass the whole-prime check.

The remaining tests dominate the discovery projection. For example,
if trial cost were linear in the prime limit, a fourfold speedup
would move a 60-bit cutoff to 62 bits. Under the usual rough-number
model that would shrink the remaining population by a factor of
\(62/60\). The individual-power comparison counts cannot be used
as an end-to-end speedup.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_reciprocity.py
~~~
