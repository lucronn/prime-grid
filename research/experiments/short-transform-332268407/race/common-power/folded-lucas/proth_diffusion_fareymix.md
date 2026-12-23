# Interior false returns at large powers of two

For the [triangular walk](proth_diffusion_fareyheat.md) on the
[quadratic pool](proth_diffusion_fareypool.md), grant free sampling
conditioned on the endpoint norm matching the target modulo
\(2^k\), with the known start discarded. Even \(2^{100}\)
such draws **per original survivor** have probability below
\(2^{-64}\) of finding any extra integer point across the pool
for \(u\le k\) through the cutoffs below. The second column
holds on the fixed integers. The last column uses a separate
expected divisor-count hypothesis.

| Additional conditioning allowed | Largest \(k\), fixed pool | Largest \(k\), incidence model |
|---|---:|---:|
| No layer restriction | 307,815,231 | 332,192,375 |
| Any one of the first 60 layers | 307,814,965 | 332,192,109 |
| Any such layer and simultaneous returns at every odd modulus through \(2^{17}\) | 307,436,751 | 331,813,895 |

The first cutoff is about 1.85 times the coordinate exponent.
The corresponding model cutoff is \(2u-431\). These bounds concern
drawing actual displacements from the conditioned triangular law.
Reading a count directly, or selectively rejecting the false
returns constructed below, changes the problem.
[Replay](proth_diffusion_fareymix.py)

## Explicit false returns away from both axes

Write \(u=166\,096\,403\), \(S=2^u s,\ s=3073+6i,\ 0\le i<2^{26}\),
\(L=S/4\), \(n=1+58S^2\). The walk endpoint is
\((1+58a,S+2b)\) with weight
\[
 W(a,b)=(L-|a|)(2L-|b|),\qquad |a|<L,\quad |b|<2L.
\]
Let \(u\le k\le2u+1\), \(h=\lfloor k/2\rfloor\) and \(d=u-h\).
Choose a positive integer \(m\) with \(p=1+58m^2\) coprime to
an optional odd modulus \(P\). Use \(P=1\) for a pure dyadic test.
For each integer \(r\) with
\[
 S/2\le r<3S/4,\qquad
 r\equiv0\bmod 2^h,\qquad r\equiv S\bmod P,\qquad r\equiv m\bmod p,
\]
put
\[
 z=(r-m)/p,\qquad a=2mz,\qquad y=r-2z,\qquad b=(y-S)/2.
\]
All choices below have \(m<S/2\). Direct multiplication gives
\[
       (1+58a)^2+58(S+2b)^2=1+58r^2<n.
\]
The excess over \(1+58r^2\) expands to
\(232z(m-r+pz)=0\). The difference from \(n\) is divisible
by \(P2^k\), since \(1+2h\ge k\). Each different \(r\)
gives a different endpoint. We have \(0<a<L,\ -2L<b<0\)
and in fact
\[
 \frac{W(a,b)}{2L^2}=\left(1-\frac{4a}S\right)\frac yS
   > (1-6/59)(1-2/59)/2>2/5 .
\]
Here \(a<3mS/(2p)\), \(m/p\le1/59\) and
\(y>(1-2/p)r\). These false returns remain even after requiring
\(a\ne0,\ b\ne0,\ y<S\) and discarding overshoots of the norm.

The three congruences put \(r\) in a single progression of
step \(2^h Pp\), so there are at least
\(\lfloor s2^d/(4 Pp)\rfloor\) such endpoints.
For the first row of the table, \(m=1,\ p=59,\ P=1\)
give at least \(13\cdot2^d\), even at \(k=2u+1\).
Consequently, conditionally on a modular return away from
the start, each particular displacement has mass at most
\[
              \frac5{26}\,2^{-d}<2^{-2-d}.                     \tag{1}
\]

For a specified layer \(t=\nu_2(y/2)\), \(0\le t<60\), take
\(m=2^t w_t\). The replay finds an odd \(49\le w_t\le141\)
at every such \(t\) with \(p=1+58m^2\) prime and
\(2^{17}<p<2^{139}\). Choose \(P=1\) or the odd lcm through
\(2^{17}\), of bit length 189,107. The congruences are therefore
compatible. Since \(h>t+1\), we have
\(\nu_2(z)=\nu_2(y/2)=\nu_2(b)=t\).
For \(P\le2^\ell\) take \(\ell=0\) or \(189\,107\).
For \(d\ge131+\ell\) the number of false returns in that layer
is at least \(3\cdot2^{d-131-\ell}\), using \(s\ge3073\).
Thus the maximum conditional mass after the layer restriction
and odd tests is below
\[
                         2^{131+\ell-d}.                        \tag{2}
\]
Any nonempty union of these layers also contains the required
number of false returns. Both (1) and (2) allow adaptive choices
within the specified ranges for each draw, provided its law
conditional on previous draws satisfies the stated mass bound.

## A fixed-pool upper bound for the number of exact points

The [positive norm identity](proth_diffusion_fareywhole.md)
gives \(\tau(n)/2\) genuine points including the starting point.
Each corresponds to at most one walk displacement since \(y>0\)
and the two signs of a positive first coordinate cannot both
be one modulo 58. On all original survivors, every prime factor
\(p\) exceeds \(2^{17}\) and has \((-58/p)=1\), by reducing
\(n=1+58S^2\) modulo \(p\).

Put \(\theta=7367/256\). For every prime \(p>2^{17}\),
\(p^{1/\theta}>3/2\), so for every \(e\ge1\)
\[
             (e+1)p^{-e/\theta}\le 2p^{-1/\theta}.
\]
Indeed the ratio from \(e\) to \(e+1\) is at most
\((3/2)p^{-1/\theta}\). Use \(n<2^{332\,192\,870}\) and
include all possible positive corrections, even from primes
which do not divide \(n\). With \(C_j\) the number of split
primes \(p\) for which \(\lfloor256\log_2 p\rfloor=j\),
\[
 \log_2\tau(n)
 \le \frac{332\,192\,870\cdot256+
       \sum_{j=17\cdot256}^{7366}(7367-j)C_j}{7367}
 =\frac{89\,793\,429\,040}{7367}<12\,188\,602 .
\]
The replay sieves odd split residues modulo 232 in short segments,
using exact bin boundaries from eight repeated integer square
roots of \(2^j\). Counts for the twelve dyadic intervals from
\(2^{17}\) through \(2^{29}\) were
5,378, 10,160, 19,396, 36,779, 70,099, 134,054, 256,966,
492,755, 946,391, 1,822,964, 3,512,660 and 6,780,699.
All 256 bins of the initial interval also matched direct primality
tests, Euler's criterion and bit lengths of \(p^{256}\).
The SHA-256 of the 3,072 counts in increasing order as four-byte
little-endian integers is

~~~text
64901bf225fed5906e6bf77aa2906bf13ee370171d229e862d346ac8724d77f8
~~~

There are \(19\,616\,945<2^{25}\) original survivors. Consequently
the total number of extra points on them is below \(2^J\) with
\(J=12\,188\,602-1+25\). A union bound over all draws and these
points gives a hit probability below \(2^{J+100+c-d}\),
where \(c=-2\) from (1) or \(c=131+\ell\) from (2).
Requiring \(d\ge J+100+c+64\) gives the fixed-pool column using
\(k\le2(u-d)+1\).

## An optional expected count bound near the full exponent

Extend the [omitted-divisor comparison](proth_diffusion_fareydepth.md)
to **all** nontrivial smaller divisor rows, without imposing
any lower bound on their layer. More precisely assume the total
expected number of extra points on the original pool is at most
four times the sum of \(2T/D\) over the possible smaller divisor
rows, where \(T=2^{26}\) and
\[
  D=g b_0^2+(58/g)c_0^2<2^{166\,096\,435},
  \qquad b_0,c_0>0,\qquad g\in\{1,29\}.
\]
This is an additional assumption about incidences at the fixed
exponent. In particular the observed sieve alone does not
establish it. Dropping all primitivity and sign constraints,
for fixed \(c_0,g\) the sum of \(1/D\) over \(b_0\ge1\) is
at most the integral from zero to infinity,
\(\pi/(2\sqrt{58}\,c_0)\). Summing both types and the harmonic
series for \(c_0<2^{83\,048\,218}\) gives
\[
 \mathbb E[\#\text{extra points}]
 \le 8T\frac{\pi}{\sqrt{58}}\big(1+83\,048\,218\log2\big)
 <1.275\cdot10^{16}<2^{54}.
\]
Since the union bound is linear in the number of points, take
\(J=54\) to obtain the last column. In the unrestricted case
the modeled hit probability remains below one half through
\(k=2u-305\). A hit here would identify a composite by finding
one extra point. Reaching a high probability of identifying
a prime requires a separate search argument.

## Verification and resources

For all 60 layers at each of \(u=384,416\) and \(k=u,\ldots,u+3\),
the replay constructs an interior false endpoint with simultaneous
odd tests through 31. It verifies the actual norm, triangular
weight, layer and congruence by direct integer arithmetic in all
480 cases. At \(u=380\,000,\ k=u+t\) it checks the full 189,107-bit
odd modulus for \(t=0,59\). The final low-priority single-thread
M4 replay used 0.7190 internal CPU seconds, 0.98 elapsed and
53,723,136 peak resident bytes. Earlier checks, including a
0.7097-second run with only the smaller controls, were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareymix.py
~~~
