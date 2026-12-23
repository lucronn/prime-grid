# One order-256 root per generated integer

One 100,000,001-digit candidate passed screening through \(2^{28}\).
Its primality is open. Among uniform draws from the survivors of this
polynomial family, the prime fraction is below **one in 11,712**.
A 50% chance requires at least **8,119 guesses**. Even if screening
through \(2^{14600}\) were free, 14 uniform guesses would still fall
short of 50%.

[Generator, interval arithmetic and replay](grid_affine_distinct.py)

## Construction and proof path

Set \(N=332192810,\ s=1297629,\ a=1297627\). Draw j uniformly from
the consecutive integers satisfying
\[
 u=6j+1,\qquad 322\cdot2^{a-8}\le u<324\cdot2^{a-8}.
\]
Return \(n=1+x^{128}\) for \(x=2^s u\) after screening. The number J
of admissible j exceeds \(2^{1297617}\). The map is strictly increasing.
Every prime divisor of n is one modulo 256 because x has order 256
there. In particular each generated n has the [desired root](grid_affine_support.md)
at once, even though the [number of possible roots](grid_affine_root_mass.md)
depends on n. Sampling weights are constant over this polynomial image.
The uniformity guarantee for the full affine population requires a
different distribution. Here the total population even before screening
is below \(2^{1297618}\).

Since \(128(s+a)=N-42\), the bounds \(322^{128}>2^{1066}\) and
\(324^{128}+1<3\cdot2^{1066}\) give \(2^N<n<3\cdot2^N\).
Interval logs put all labels at exactly 100,000,001 decimal digits.
Here \(n=5\bmod12\) and \(n-1=2^{128s}u^{128}\) with odd
\(u^{128}<2^{128s}\), as \(u<2^{a+1}<2^s\). Consequently
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 3^{(n-1)/2}\equiv-1\pmod n .
\]
Necessity follows by quadratic reciprocity and Euler's criterion.
Sufficiency follows because every prime divisor would have order of
three divisible by \(2^{128s}>\sqrt n\). This is a Proth certificate.

Use \(B=2^{22}\) and let P be the product of the 2,298 primes through B
that are one modulo 256. The product has 46,962 bits. Test n modulo P
with seven squarings of \(2^su\bmod P\) and one gcd. Each such prime p
strikes exactly 128 residue classes of j because the units modulo p
are cyclic and \(6\cdot2^s\) is invertible. The survival probability on
a complete period is \(\prod_{p\mid P}(1-128/p)=0.22898765674686\ldots\).
The relative change on the interval is at most \(P/J<2^{-1000}\).
Thus rejection sampling takes fewer than 4.368 proposals per survivor
on average under fresh independent uniform input.

The reproducible example uses Python's Random(2310) and the bounds in
the script. Proposal seven passed. Its u has SHA-256 digest
\(\text{e80b530862cc1c19083a97b1f4f5c4c42b7733d109d8b070864234d840627b32}\)
in minimal unsigned little-endian bytes. The replay formed n separately
as \(1+2^{128s}u^{128}\), checked its 332,192,811-bit length and found
\(\gcd(n,B\#)=1\) using the full primorial.

To extend the check, the replay sieved all \(p=256k+1\) between
\(2^{22}\) and \(2^{28}\). There are 112,099 additional primes. Both the
full integer and the modular construction were coprime to their product.
The original construction after preparing the screen took about 0.48
CPU seconds. The primorial and extended checks together took about
2.84 seconds. The seeded run reproduces one specific example. The
probability bounds assume fresh uniform inputs.

At \(s=18,a=16\), 28 of 85 labels survived through \(2^{16}\), with one
Proth certificate. At \(s=23,a=21\) and degree 16, 1,006 of 2,730 survived
the same cutoff, with 45 certificates. In both cases all screen decisions
agreed with full primorial checks. The separate FLINT probable-prime
decisions agreed on every survivor, and FLINT verified all 46 primes.

## Limits under uniform selection

For the same family let \(b\) be the trial depth and \(B=2^b\).
The following lower bounds on guesses apply to uniform draws with or
without replacement among the survivors, with screening and selection
free. The table permits a different cutoff between guesses up to b as
long as each choice is uniform among eligible untried inputs. All primes
survive, so the deepest screen gives the smallest pool.

| b | Prime fraction at most one in | Success in 14 guesses below | Guesses needed for 50%, at least |
|---:|---:|---:|---:|
| 22 | 14,885.46 | 0.094011% | 10,318 |
| 28 | 11,712.61 | 0.119463% | 8,119 |
| 76 | 4,395.30 | 0.318051% | 3,047 |
| 256 | 1,323.91 | 1.05230% | 918 |
| 4,096 | 80.705 | 16.017% | 56 |
| 8,192 | 39.036 | 30.463% | 27 |
| 14,600 | 20.744 | 49.927% | 15 |

For orientation, allow one N-bit external write per binary squaring
after the first, ignoring reads and arithmetic. Each dense individual
test uses at least \(N-2\) charged squares. At 320 GB/s and 365 days,
731 tests fit one device-year. With the screen through \(2^{28}\),
731 uniform guesses have success probability below 6.051%. The
8,119 tests require at least 11.09 device-years in this model. Other
proof schedules, nonuniform ranking and shared decisions have separate costs.

## A Selberg bound at the finite prize size

Call primes one modulo 256 split. Products and sums over p in the proof
below are over split primes. Set \(Z=2^{646000}\),
\(V=\prod_{p\le B}(1-128/p)\), and for squarefree d made of split primes
put \(g(d)=\prod_{p\mid d}128/(p-128)\). Write
\(G(Z)=\sum_{d\le Z}g(d)\) over these d including one.
The [Selberg upper sieve](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
gives an upper bound on the number of prime labels divided by J of
\[
 \frac1{G(Z)}+\frac{Z^2(1+\log Z)^{254}}J .
\]
Every prime label exceeds Z. The mean of the squared sieve weights over
complete residue classes is \(1/G(Z)\). The weights have absolute values
at most one, and each pair d,e contributes at most
\(128^{\omega([d,e])}\le\tau_{128}(d)\tau_{128}(e)\) in rounding error
by counting residue classes. Summing the first 127 coordinates of the
ordered divisor function gives
\(\sum_{d\le Z}\tau_{128}(d)\le Z(1+\log Z)^{127}\).
The displayed additive error is below \(2^{-840}\).

Put \(L_0=33\log 2\). For \(t\ge L\ge L_0\), partial summation gives
\[
 \left|\sum_{e^L<p\le e^t}\frac{128\log p}p-(t-L)\right|
 \le E(L,t)=\frac{128}{840}\left(\log(t/L)+2/L\right),
\]
\[
 \left|\sum_{e^L<p\le e^t}\frac{128}p-\log(t/L)\right|
 \le D(L)=\frac{128}{840}(1/L+2/L^2).
\]
Both use \(|\theta(y;256,1)-y/128|\le y/(840\log y)\)
above \(2^{33}>8\cdot10^9\).
[BMOR Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

The replay sieves \(p=256k+1\) between \(2^{22}\) and \(2^{33}\),
finding 3,072,001 split primes. On this interval the sum of \(128/p\)
is between 0.40568 and 0.406. Through \(2^{22}\) that sum is below
1.27. Combining with the two estimates gives, for \(76\le b\le14600\),
\[
 \lambda_b=\sum_{p\le B}128/p<8,\qquad
 \sum_{p\le B}128\log(p)/p\le\log B+7 .
\]
Indeed the second sum through \(2^{33}\) is at most
\(1.27\cdot22\log2+0.406 L_0\). Also \(V>e^{-16}>2^{-24}\),
using \(128/p<1/2\). Bonferroni through order 65 bounds the survivor
fraction below by \(V(1-2^{-80})\). The missing ideal sum costs at most
\(8^{66}/66!<2^{-110}\), and rounding over at most 66 levels costs
at most \(66(128B)^{66}/J<2^{-1000}\).
For \(b=22,28\), \(\lambda_b<1.27+0.406<2\), so the same Bonferroni
estimate applies. For \(b=22\) the complete-period bound also suffices.

For \(b=22,28\) let \(T=(646000-100b)\log2\). At higher b let
\(T=(646000-6b)\log2\). Under normalized weights g on all products
of primes through B, inclusions are independent with probabilities
\(128/p\) and total unnormalized mass \(1/V\). At b=22 or 28 the mass fraction
on products at most \(B^{100}\) is at least
\(R=1-2^{-430}\), since \(2^{101}/101!<2^{-430}\). At larger b, the
fraction on products at most \(B^6\) is at least
\[
 R=1-\exp(6-\mu-6\log(6/\mu)),\qquad \mu=1+7/\log B .
\]
Indeed the log product divided by \(\log B\) is a sum of independent
variables in \([0,1]\) with mean at most \(\mu\). Apply the exponential
moment bound at \(\log(6/\mu)\) using convexity.

## Lower bound for the large split-prime mass

Define \(F(t)=\sum_{d\le e^t}128^{\omega(d)}/d\) on squarefree products
of split primes above B, including one. Multiplying small and large
products gives \(G(Z)\ge R F(T)/V\). Let \(U(t)=\int_0^t F(w)\,dw\) and
\(L=\max(b,33)\log2\). On the interval \(B<p\le e^L\) denote lower bounds by
\[
 A\le\sum 128/p,\qquad M\le\sum 128\log p/p,\qquad
 I\le\sum (128/p)(L-\log p).
\]
At b=22 the replay gets \(A>0.40568,\ M>7.61156,\ I>1.51036\).
At b=28 the 2,959,902 primes in the interval give
\(A>0.16415,\ M>3.45634,\ I>0.23491\). At higher listed b all three
bounds are zero.
For \(2^j<p<2^{j+1}\) use \(2^{-60}\lfloor2^{60}/p\rfloor\) for the
reciprocal, \(\log_2p\ge j-1+p/2^j\) by concavity, and
\(\log_2p\le j+1\) for I. The exact integer sums also check that the
uncovered log gap up to each next dyadic endpoint is below 16 at b=22
and below 20.2 at b=28 using only earlier bands.

Use
\[
 C=L-M+E(L,T)+128^2\left(\frac{\log B}{B^2}+
                              \frac{\log B+1}{256B}\right).
\]
The first three terms exceed the respective gap bounds and bound
\(t-\sum_{B<p\le e^t}128\log(p)/p\) for every \(0\le t\le T\).
The [squarefree product argument](grid_affine_root_mass.md#a-lower-bound-on-the-excess-weight)
now gives
\[
 tF(t)-U(t)=\sum_{d\le e^t}128^{\omega(d)}\log(d)/d
       \ge U(t)-C F(t).
\]
To see this, expand \(\log d=\sum_{p\mid d}\log p\), fix the other
factors e and apply the log-gap bound at \(t-\log e\). Excluding
\(p\mid e\) costs at most
\(128^2 F(t)\sum_{p>B}\log p/p^2\), covered by the last term of C
by spacing 256 and integrating the decreasing function from B.

It follows that \(U(t)/(t+C)^2\) is nondecreasing. Keep the single-prime
terms in F through \(2L\) and integrate the second partial summation
estimate above L to obtain
\[
 U(2L)\ge L(1+2\log2-D(L))+I+LA .
\]
Using the monotonicity and the inequality once more at T yields
\[
 F(T)\ge \frac{2(T+C)}{(2L+C)^2}
  \left[L(1+2\log2-D(L))+I+LA\right].
\]
Thus the chance of a prime on each uniform guess is bounded by
\((1/(R F(T))+2^{-816})/(1-2^{-80})\).
The replay includes a multiplicative \(1+2^{-100}\) for removal of
previous failures since the smallest pool exceeds \(2^{1297590}\)
and the table uses at most 10,318 guesses. With upper bound v, the
probability after r guesses is at most \(1-(1-v)^r\).

As a cross-check, retain the b=22 upper bound on the number of primes
and replace only the survivor lower bound by its b=28 counterpart.
The ratio \(V_{28}/V_{22}=\prod_{2^{22}<p\le2^{28}}(p-128)/p\)
is \(0.7854264647657192\ldots\) using the exact integer products.
This gives at least 8,104 guesses. Recomputing the full b=28 bound
gives the stronger 8,119 in the table.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_distinct.py
~~~
