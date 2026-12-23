# Digit bounds on a singular cubic progression

## Protocol · 2026-12-19

Let \(L=10^{99999999},\ X=3^{209590328}\), and consider
\[
 H=7\cdot3^b,\quad B=3H^2,\quad D=3^a,\quad
 N_t=A-Bt^2>0
\]
on positive odd \(t\) with \(p\nmid t\). Impose
\(A=0\bmod8,\ A=2\bmod7,\ A=1\bmod D,\ A<D^3,\ a\le2b+1\).
Use an odd-power correction at \(t_0=p^e v\), with
\(p=13\bmod24\) prime, \(e\ge1,\ v\) odd and positive,
\(N_{t_0}=p^{2e+1}y^2>0\).

* Require all primitive terms to have at least 100 million
  digits. Classify all possibilities with \(A<X\) by the
  last positive odd parameter, before any further deletions.
  Test both an undersized excluded source and a source in
  \((X/2,X)\). Also price the prime 51,200,101 above the
  automatic sieve cutoff, allowing additional digits.
* Compare \(a\) minimal for the cubic criterion and a
  larger \(a=89470000\). Include the full CRT modulus,
  proof, independent replay and the known lower row.
  Test whether one can force every primitive marker to
  vanish even with the size, proof and sieve conditions.
  Use a separate prime of exact valuation one at each
  retained position in the short constructions.
* Check all last parameters through 101 on small integer
  grids with \(p=13,37\). Build reduced-wheel CRT centers
  with the same extra primes and compare exact term counts,
  size and local exclusions point by point. Use one local
  thread, rational logarithm bounds and no production powers.

## Endpoints

Let \(r\) be the largest odd integer at most
\(\lfloor\sqrt{(A-1)/B}\rfloor\). There is a source, so
\(r\ge p\). The last primitive parameter \(s\) is \(r-2\)
if \(p\mid r\), and \(r\) otherwise. There are exactly
\[
 \frac{r+1}{2}-
 \left\lfloor\frac{\lfloor r/p\rfloor+1}{2}\right\rfloor
\]
primitive terms. From \(A\le B(r+2)^2\), the digit
requirement gives
\[
 L\le A-Bs^2\le8Br,\qquad
 A\ge L+B(r-2)^2\ge L\left(\frac r8+\frac12+\frac1{2r}\right).
\]
In particular \(p>2^{24}\) forces \(A>2^{21}L\).
The bound concerns a complete row with just \(p\mid t\)
removed. Other deletions can change its last parameter.

The [rational replay](quadratic_line_radius_strip_singular_size.py)
gives \(18.7268<X/L<18.7270\). At \(b=104795158\),
\(.00517997<B/L<.00517999\). Any smaller \(b\)
would give \(64BX<L^2\), contradicting \(r<\sqrt{X/B}\)
and \(8Br\ge L\). Any larger \(b\) gives \(r<21\).
The source is \(2\bmod7\), so \(p\) must be a nonzero
square modulo seven. This excludes 13. At the remaining
\(b\) one has \(r<61\), forcing \(p=37,\ e=v=1\).
For \(39\le r\le47\), \(4(r+1)B<L\). At \(r=59\),
\(L+59^2B>X\).

Exactly the following six cases occur. Write
\(N_0=p^3y^2,\ A=N_0+Bp^2,\ \tau_0=N_0/L,\ \beta=B/L\).
In each case the open interval
\[
 \max\{\beta(r^2-p^2),\,1+\beta(s^2-p^2)\}<\tau_0
 <\min\{\beta((r+2)^2-p^2),\,X/L-\beta p^2\}
\]
has width greater than .01 even with the rational
enclosures used above. The CRT argument below provides \(y\).

| Last odd \(r\) | 37 | 49 | 51 | 53 | 55 | 57 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Retained | 18 | 24 | 25 | 26 | 27 | 28 |

* Taking \(.36<\tau_0<.49\) gives \(r=37\),
  \(7.45137<A/L<7.58141\). The source alone falls
  below the floor. Every retained label has exactly
  100 million digits.
* Taking \(10.81<\tau_0<10.90\) gives \(r=57\),
  \(17.90137<A/L<17.99141\). The source lies in
  \((X/2,X)\) and every positive label is large enough.

For a [larger supplied prime](quadratic_line_radius_strip_cofactor.md)
\(p=51200101\), take \(e=v=1,\ b=104795152\),
\(1.1<\tau_0<1.2\). Now
\(9.74703\cdot10^{-9}<\beta<9.74705\cdot10^{-9}\).
Since \(4(p+1)\beta>1.2\), the source is the last
positive term and there are 25,600,050 retained.
Here \(25551356<A/L<25551410\), at most 100,000,007
digits. The least \(a\) ensuring \(A<D^3\) is
69,863,447, since \(X3^{10}<A<X3^{13}\). For the
short rows it is 69,863,443, using \(X/9<A<X\).

## The correction and an all-zero construction

For both scales \(A=p^2(B+py^2)\) and \(r<3p\).
The only odd positive \(p\)-multiple is \(p\).
For \(p\nmid y\), the marker \(f(n)=\tau(n)/2\bmod2\)
for the divisor count \(\tau\) gives \(f(p^3y^2)=0\)
and \(f(py^2)=1\). The raw lower row at \(A/p^2\)
has just the parameter 1. Thus the
[square comparison](quadratic_line_radius_strip_hecke_local.md)
reads \(S=R_{\rm upper}\oplus R_{\rm lower}\oplus1
=R_{\rm upper}\). The missing quantity is still the raw
upper bit.

Both primes are \(5\bmod16,\ 1\bmod3\), with
\(p^3=1\bmod7\). Take \(y=1\bmod8,\ y=1\bmod p\),
\(y=3\bmod7\) and \(p^3y^2=1\bmod D\) by lifting 1
with unit derivative at three. Since \(b\) is even,
\(A=8\bmod16\). For each prime \(5\le q\le2^{24}\)
other than seven and \(p\), take \(y=H\eta_q\bmod q\)
where
\[
                   \left(\frac{9+3p\eta_q^2}{q}\right)=-1 .
\]
Summing over all residues gives \(-(3p/q)\) by the
difference-of-squares count, and there are at most two
zeros. At least \((q-3)/2\) choices work. Then \(3A\)
is a nonsquare at \(q\), whereas \(q\mid N_t\) would
make \(3A=(3Ht)^2\bmod q\). At \(p\) the primitive
restriction suffices. Thus every retained label passes
trial division through \(2^{24}\) and belongs to the
[cubic certificate class](quadratic_line_radius_strip_third.md).

**All six short rows can have zero marks throughout.**
For every odd \(1\le t\le57,\ t\ne37\), choose a distinct
prime \(q_t=11\bmod12\) above \(2^{24}\) at which
\(-3p(p^2-t^2)\) is a nonzero square. The replay finds
28 primes from 16,777,259 through 16,780,163, certified
by trial division. Divide the square root by \(p^2\)
modulo \(q_t\) to get \(s_t\). Add \(q_t\) if necessary
so that
\[
 q_t\parallel p^3s_t^2+3(p^2-t^2).
\]
The derivative is a unit. Requiring \(y=Hs_t\bmod q_t^2\)
then gives \(q_t\parallel N_t\). Since \(N_t/q_t=2\bmod3\)
is nonsquare, its divisor count is even and \(f(N_t)=0\).
Every label is composite. This disproves forced odd parity
from the source, spacing, congruences and sieve alone.

For \(P_{24}\) the product of primes from 5 through
\(2^{24}\), the CRT stride divides
\(8DP_{24}p\prod q_t^2\). The empty extra product suffices
at the larger pivot. For \(a\le89470000\), the
[wheel bound](quadratic_line_radius_strip_wide_center.md)
gives
\[
 \log_2 M<141806596+24286631+29+28\cdot50
 =166094656 .
\]
Each source interval has width greater than .01 within
\((0,20)\), so its square-root interval has width above
.001. Since \(p<2^{26}\) and \(\log_2 L>332192806\),
the interval for \(y\) has length above \(2^{166096354}\).
This leaves over 1,600 bits of margin even with all
the extra primes. Both choices satisfy \(a\le2b+1\).

## Costs and checks

Use the [sum ladder and centered gap](quadratic_line_radius_strip_third.md).
With bit caps \(k,f_0\) for \((N-1)/(4D),(N-1)/12\)
and product price \(z\) in squares, count
\(2k+a-1+z(a-1)\) for the primary path, plus
\(\min(2f_0,k+a+1+z(k+a-2))\) for independent replay.
Project 6.6899224 ms per square, fused additions and a
linear width adjustment above 332,192,811 bits. The
larger rows add 20 bits at the cap. The table rounds
both sizes to .01 T4-day. Remaining seconds use the
larger row, 365 days, one test and replay, 1 ms per
planned slot and a 75-day reserve for CRT and wheel
construction, lifting, initialization, gap arithmetic,
validation and retries. The allocation is unmeasured.

| \(a\) | \(z\) | Primary days | Joint days | Remaining seconds |
| --- | ---: | ---: | ---: | ---: |
| Minimum | 1 | 45.11 | 90.23 | 17,234,624 |
| Minimum | 1.5 | 47.82 | 99.26 | 16,454,132 |
| Minimum | 2 | 50.52 | 101.97 | 16,220,442 |
| 89,470,000 | 1 | 43.34 | 86.68 | 17,541,533 |
| 89,470,000 | 1.5 | 46.80 | 98.25 | 16,542,004 |
| 89,470,000 | 2 | 50.27 | 101.71 | 16,242,730 |

The [linear TF24 population](quadratic_line_radius_strip_square_budget.md)
has a conditional direct model of 5.37–5.40 million
trials for half odds and 664,219–747,038 T4-years.
Assigning the same marginal rate near \(1.29\cdot10^{-7}\)
to a short row would give an expected count below
\(3.7\cdot10^{-6}\). The constructed counterexamples
have exactly zero prime yield. The distribution over
other cofactors, joint success rate and cost of obtaining
and decoding the upper bit remain open. A next test
would require an additional center condition that
excludes the all-zero CRT construction while proving
an odd upper sum and controlling composite marks.

The replay directly enumerated 3,978 endpoint cases.
At \(b=3300,\ a=2207,\ L_{\rm toy}=193B\), it built
two centers of 10,479 and 10,480 bits with the wheel
through 19, the pivot and all 28 extra primes. All
18 and 28 retained labels passed their size and local
conditions and had the predicted exact divisor witnesses.
These are arithmetic checks without fitting or ranking.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_size.py
~~~

The preliminary log calculation and two M4 replays took
.01, .14 and .09 CPU seconds, .03, .21 and .11 wall
seconds, with 19,628,032 bytes peak RSS. No target powers,
GPU, cloud, training or inference.
