# Reuse of one trial prime across arbitrary addresses

Grant a free screen using **every** trial prime above 2,279,113
that could hit at least two of the 35,852,234 remaining addresses.
The [local model](grid_inspector_prune.md) with a common scale for
each prime bounds the additional prime-density multiplier below
**2.071609**. Even at that ceiling, the [current estimate](grid_inspector_cube_directions.md)
requires at least **2,956,813** separate tests for a 50% chance.
At the borrowed step rate they take over **208,366 T4-years**.

The arithmetic bounds below apply to the actual address products and
any fixed pool this size. The multiplier uses a random local scale.
The archived scale is fixed, so its exact elimination count would
require additional evidence. The result addresses reuse of one prime
at several addresses. A shared algorithm spotting different primes at
different addresses is a separate possibility.

[Bounded replay](grid_inspector_cube_overlap.py) · [Quartic grid](grid_inspector_union.md)

## How many addresses can share one prime?

Write \(N_A=1+(8B V_A)^4\) with \(V_A=\prod_{i\in A}r_i\).
Each \(r_i\) is a distinct prime and \(r_i=1\bmod 17\cdot2^{2220}\).
If an odd prime p divides two labels, both products are units and
\[
 U=V_{A\setminus C},\quad V=V_{C\setminus A},\qquad
 p\mid(U-V)(U+V)(U^2+V^2).
\]
Define \(d=\max(|A\setminus C|,|C\setminus A|)\) and let \(R_d\)
be the product of the d largest variable factors. Put \(u=R_d\)
and \(v=R_{\min(d,27-d)}\). The larger of U,V is at most u and
the smaller at most v. For primes above the cutoff, three bounds apply.

| Grouping of hits | Groups at most | Upper bound on p within a group |
|---|---:|---:|
| All hits | 1 | \((u^2+v^2)/2\) |
| Equal \(V_A^2\bmod p\) | 2 | \((u+v)/2\) |
| Equal \(V_A\bmod p\) | 4 | \((u-1)/(17\cdot 2^{2220})\) |

The number of groups follows from the fourth power being fixed.
The last bound uses the common congruence and \(U\ne V\).
The other two use evenness of both sums. Given a lower bound on p,
take the first allowed d in each row. Every group requires at least
that distance between distinct addresses.

For minimum distance D, the weights below D together admit at most
one address. Their complements also admit at most one. When \(D>27\)
the entire code admits only one. In a remaining layer of weight w
on n coordinates let m be its size. Complement to take \(w\le n/2\).
Some coordinate appears at least \(wm/n\) times. Keep the addresses
containing it and drop that coordinate to obtain a bound recursively
at \(n-1,w-1\). Also, writing \(c_i\) for coordinate frequencies,
\[
 m(m-1)D\le\sum_i c_i(m-c_i)\le m^2 w(n-w)/n.
\]
Use the smaller upper bound, sum over layers, multiply by the number
of groups, and minimize over the three rows.

| p at least | Maximum simultaneous hits, upper bound |
|---:|---:|
| \(2^{5000}\) | 513,736 |
| \(2^{10000}\) | 6,200 |
| \(2^{12000}\) | 696 |
| \(2^{15000}\) | 232 |
| \(2^{20000}\) | 64 |
| \(2^{23000}\) | 28 |
| \(2^{28000}\) | 8 |
| \(2^{29567}\) | 4 |
| \(2^{59133}\) | 2 |
| \(2^{122049}\) | 1 |

## A budget over all possible partners

Fix A. The full grid contains
\(\binom{|A|}{j}\binom{27-|A|}{k}\) partners C with the two directed
differences of sizes j and k. For each distinct C put
\[
 D_{AC}=\frac{|U^4-V^4|}{17\cdot2^{2222}} .
\]
This positive integer is divisible by every possible shared prime above
the cutoff. Its bit length is at most that of
\(\lfloor R_{\max(j,k)}^4/(17\cdot2^{2222})\rfloor\).
For each of the 28 choices of \(|A|\), take the largest 35,852,233
such bounds with their multiplicities. The largest sum is
\(H=5,347,506,477,301\) bits.

Let \(S_m(A)\) include all primes \(p>L=2279113\), \(p=1\bmod8\),
for which \(V_A\) is a unit and its fourth power coincides with
those of at least \(m-1\) other survivors. This set depends only on
the addresses. Each such p occurs in at least \(m-1\) terms of
the product of the \(D_{AC}\). Hence
\[
             \sum_{p\in S_m(A)}\ln p < H\ln 2/(m-1)=T_m .
\]
An explicit table of all disjoint address differences up to reversal
on the full cube has \((3^{27}-1)/2=3,812,798,742,493\) entries.
Even an eight-byte index per entry costs 30.50 decimal TB. The bound
grants all qualifying screens for free.

## Density ceiling under the local model

For each p independently draw a uniform unit in place of \(8B\bmod p\),
using the same draw for every address. At an eligible p a unit address
is hit with probability \(4/(p-1)\) and every hit in its fourth-power
class occurs together. Under this model the inverse survival probability
of A from all m-way screens is exactly
\[
       G_m(A)=\prod_{p\in S_m(A)}(1-4/(p-1))^{-1}.
\]
Since primes survive these screens, the usual density estimate credits
this multiplier to survivors. No independence between addresses is
needed to bound this product.

Let \(W=8\cdot10^9\), \(\epsilon=1/(210\ln W)\),
\(X=\lceil4.01 T_m+200000000\rceil\). For \(t\ge W\),
\(\Theta(t)=4\sum_{p\le t,\ p=1\bmod8}\ln p\) lies between
\((1-\epsilon)t\) and \((1+\epsilon)t\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

For every row below \(X\ge W\) and
\((1-\epsilon)X/4-L\ln L>T_m\). Thus the eligible primes
in \((L,X]\) exhaust the log budget. Replacing the unknown set by
all these primes bounds the gain from above, since log gain per
unit log cost decreases with p. Using \(\ln(1+z)\le z\) and partial
summation against \(1/(t\ln t)\) gives
\[
 \ln G_m(A)\le\frac{L}{L-5}\left[
 4\!\!\sum_{\substack{L<p\le W\\p=1\bmod8}}\frac1p
 +(1+\epsilon)\ln\frac{\ln X}{\ln W}
 +\frac{2\epsilon}{\ln W}\right].
\]

| Minimum simultaneous hits m | X | Density multiplier below |
|---:|---:|---:|
| 2 | 14,863,702,241,447 | 2.071609 |
| 4 | 4,954,700,747,149 | 1.996557 |
| 16 | 991,100,149,430 | 1.886618 |
| 64 | 236,128,607,008 | 1.788624 |
| 256 | 58,488,244,085 | 1.693288 |
| 1,024 | 14,729,327,705 | 1.599085 |

The current continuous 50% crossing exceeds 6,125,359. For the test
count above, use the upper rate \(2.071609(1-2^{-1/6125359})\) in the
independent long-test model. Charge \(332192818\) squares per test at
\(27.401922131/4096\) seconds per square. The rate and timing are
extrapolations.

## Verification

The replay checked 496 disjoint-product relations at 2,277,481 and
2,279,113 on unscreened addresses of the original grid. It saw all
three cases. It computes the reciprocal sum through W above L as
\(0.11074737953\pm5.30\cdot10^{-12}\), using four odd classes mod eight
on the distinct floor quotients of W. Start with reciprocals of
integers at least two. At each odd prime p for \(x\ge p^2\) remove
the multiples with least prime p by the simultaneous update
\[
 S_r(x)\gets S_r(x)-
 (S_{rp\bmod8}(\lfloor x/p\rfloor)-S_{rp\bmod8}(p-1))/p .
\]
Here \(p^{-1}=p\bmod8\). The initialization uses direct interval
sums through a million and digamma differences above that. Fixed-point
endpoints use \(2^{54}\) units with outward rounding. For an overflow
check, initial widths are at most 125,000 units. Each update increases
the maximum width by a factor at most \(1+2/p\), plus two units.
Even taking every odd integer through 90,000, the factors telescope
to below 30,001, so each interval stays within one of its exact sum
in ordinary units. Exact sums lie between zero and \(\ln W<23\).
The same sieve through L enclosed the independent direct prime sum.
The complete replay used 0.91 CPU seconds in one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_overlap.py
~~~
