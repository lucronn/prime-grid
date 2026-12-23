# Does splitting the shared power into groups of 64 save time?

On 1,024 inputs of 513–576 bits, all seven group sizes located the
same **32 primes** as FLINT. Groups of 64 took **26.0 times as long**
as individual tests. At prize size each such group needs 2.66 GB
for one dense residue. Repeating this over a modeled half-chance
sample costs over **6,507 T4-years** for writes alone if each binary
square writes a full residue to device memory. [Replay](grid_order_new_theta36_chunks.py)

The [continued screen](grid_order_new_theta36_chunkextend.md) through
158 million removed 30,313 more labels. On [held-out small inputs](grid_order_new_theta36_chunkrates.md),
direct divisibility checks retained all 135 primes, whereas choosing
half the multipliers by estimated risk lost 72. The [sixfold pattern](grid_order_new_theta36_chunkalt.md)
locates each first strike by radius. A [shift selected on one annulus](grid_order_new_theta36_annulus.md)
gave 56 pairs in the next, versus 60.70 expected.

A separate [affine sampler](grid_order_new_theta36_screenyield.md)
gives a finite probability calculation for independent draws. Its
[operand cost](grid_order_new_theta36_chaincost.md) also covers
reordering the powers and changing the groups at every operation.

## A larger built-in screen

This variant of the [shared test](grid_order_new_theta36_thinpair.md)
uses \(N=332192810,\ Y=150000000\) and
\[
 R=\prod_{p\le Y,\ p\equiv1\bmod3}p,\quad e=36539381,\quad
 A=4R^2,\quad F=3^{2e+1},\quad H=AF,\quad n_b=1+Hb^2 .
\]
Take \(1\le b\le Y\) coprime to 30 with every prime divisor at most
16,384. They all divide the 41,809-bit C obtained by multiplying
the highest powers at most Y of primes from 7 through 16,384.

There are **10,914,022** such b. Among 40 million integers coprime
to 30, an excluded b has a unique prime factor \(p>16384\), since
\(16384^2>Y\). Counting by the possible cofactors using prime counts
and counting separately by p gave the same total. The wheel R uses
4,221,763 primes and has 108,182,855 bits. The replay checked
\(H/9<2^N<H<2^{N+1}\). The labels have 100,000,001 through at most
100,000,017 digits.

Every prime divisor of a label exceeds Y. Two and three are excluded,
and \((6\cdot 3^e Rb)^2=-3\bmod n_b\) forces the remaining primes to
be one modulo three. Those through Y divide R. Distinct labels are
coprime, since a shared prime would divide one of \((b-b')/2\)
and \((b+b')/2\), each nonzero and smaller than Y in absolute value.

## Prime certificate when F is below the square root

Suppose \(n_b=(1+Fu)(1+Fv)\) with positive u and v. Then
\[
 0<A/F-uv/b^2=(u+v)/(Fb^2)\le(A+F)/F^2<2^{-136}
\]
using \(u+v\le uv+1\). The fractional part of \(A/F\) starts with
the 200 bits in hexadecimal
61d9a259465d1ed2378e8d7e39a9d1c5e01c91d90c2acc1d87.
The nearest rational to this truncated fraction with denominator
at most \(Y^2\) is \(250152452632883/654460301551601\).
Its distance exceeds \(2^{-136}+2^{-200}\). The replay checks both
inequalities by integer arithmetic and continued fractions. This
rules out every such split, so a prime divisor one modulo F must
equal the label.

For any group take \(M=\prod n_b\) and let c be either C or the
least common multiple of the group's multipliers. Compute
\[
 E=Hc^2/3,\qquad Z=5^E\bmod M,\qquad G=\gcd(M,Z^2+Z+1).
\]
At a prime label the [cubic reciprocity calculation](grid_eisenstein_slice.md#why-the-same-two-residues-detect-every-prime)
gives a primitive cube root at exponent \((n_b-1)/3\). Raising to
\((c/b)^2\) preserves it since \(3\nmid c\). Conversely, at any
prime dividing G the order of 5 contains F, since \(v_3(E)=2e\)
and the order of Z is three. The separation certificate forces that
prime to be the whole label. Hence **G equals the product of all prime
labels in the group**. A reported label can be checked separately with
the single-label power and the same certificate.

If \(G=1\) there are no hits. For one or two, the low two base-H
digits of \((G-1)/H\) are the sum of the squared multipliers and
their pair product, zero for the latter on a singleton. Solve the
quadratic and take square roots. Since \(H>2Y^4\), exactly the cases
with three or more hits have \(G\ge H^3\). For those, test which
labels divide G. This handles every number of hits.

## Timed comparison

The reduced wheel uses \(Y=240,\ 64\le e<80\) and all 64 multipliers
coprime to 30 in each row. All rows have \(F^2<H\) and pass a 48-bit
separation check. Each run starts with the same already constructed
labels. The individual run uses the exact cube-root test. The other
runs include the group lcm and product, common power, gcd and location.
The independent FLINT checks run outside the timers.

| Group size | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Median CPU ms, three runs | 45.519 | 68.278 | 121.057 | 217.155 | 390.541 | 735.947 | 1,183.155 |

The 16 rows contained 0–5 primes apiece. Two runs of the full replay
agreed on every decision. The first timing comparison gave 45.245
and 1,178.110 ms at the two extremes. These CPU timings concern
small inputs. At full size the replay built R, H and the exponent,
and checked the population, size and separation inequalities.

## Price of writing intermediate values

For scale only, assume independent hits with probability
\(e^\gamma\log(Y)/(N\log 2)\approx1.45622\cdot10^{-7}\). This
uses the ordinary screened-integer estimate and the lower endpoint
of the size interval. It gives **4,759,904** tests for 50% discovery.
The actual prime density and dependence on this fixed list are unknown.
The [Mersenne archive](grid_census.md) has a different model.

Use one global \(c=C\) in the following table. E has 332,276,426 bits.
A 365-day year at 320 GB/s permits \(8\cdot320\cdot10^9\cdot31536000\)
bits of writes. The dense column charges just \(mN\) bits per square
for a group of size m. All groups together still write at least
\(kN\) bits per square on k labels. The last two columns allow
smaller explicit fractions as defined below. All three columns omit
reads, arithmetic, data movement between groups and independent proof.

| Labels | Groups of up to 64 | One dense residue across all groups | Dense write years | Fixed groups, fraction write years | Changing groups, fraction write years |
|---:|---:|---:|---:|---:|---:|
| 4,759,904 | 74,374 | 197.65 TB | >6,507 | >78.80 | >1.448 |
| 10,914,022 | 170,532 | 453.19 TB | >14,922 | >180.69 | >3.321 |

These lower bounds apply to the specified binary traversal and
off-chip writes. Using a separate c per group changes the binary
digits used below. Its exponent still exceeds \(2^N/3\), so even
the shorter dense schedules exceed 6,500 write years on the first row.

### Variable-width fractions

For each nonempty binary prefix j of E, store the corresponding
power of 5. Each group of at most 64 labels may store a common
reduced fraction \(X=P/Q\) in the Eisenstein integers, including
ordinary rationals. Require agreement modulo the fixed ideal
\((1+2\cdot3^e Rb\sqrt{-3})\) of norm \(n_b\) for each assigned
label and an invertible denominator there. Assignments and conversions
are free. Charge at least \(h(X)=\log_2\max(|P|,|Q|)+3\) bits written
per group per state. The model allows the same charge for the pair
as for one magnitude with three overhead bits.

A transition with bit d represents \(X'=5^d X^2\) modulo each common
label. If this fails as an equality in the field, the nonzero
cross-product \(P'Q^2-5^dP^2Q'\) has norm at least \(2^{mN}\) for m
common labels by coprimality. Its absolute value is at most six
times the two corresponding maximum magnitudes, the old one squared.
Thus \(2h(X)+h(X')\ge mN/2\). On an exact transition
\(h(X')\le2h(X)\), since \(\log_2 5<3\). Along any path the initial
height plus the sum of heights through state j is therefore at least
twice the j-th height up to the first inexact transition.

Consider w successive transitions whose first six bits include both
digits. If all are exact, the valuation of the final fraction at the
inert prime 5 is \(2^w v_5(X_0)+D\), where D is the integer formed
from those w bits. Its absolute value is at least \(2^{w-6}\).
The fraction is nonzero, and its reduced numerator or denominator
has magnitude at least \(5^{2^{w-6}}\). With \(w=32\) twice its height
exceeds \(N/2\). With \(w=38\) it exceeds \(64N/2\). Consequently
the initial height plus the sum of the window's heights is at least
\(N/2\) per individual path, or \(mN/2\) per fixed group of m labels
in the longer window. This covers composite-only groups as well.

The little-endian bytes of E have SHA-256
cb1f16f0eb00c93b37069694001430604363872a0a492d671bbd22cfd71e0cc4.
There are \(W=321893302\) qualifying 32-transition windows,
and at least \(W-6\) qualifying 38-transition windows. Each state
is charged at most \(w+2\) times for a path. With arbitrary regrouping
at each step, one group can pay for up to 64 paths. The respective
write bounds in bits for changing and fixed groups follow as
\[
 \frac{kNW}{2\cdot34\cdot64},\qquad
 \frac{kN(W-6)}{2\cdot40}.
\]
A method skipping the intermediate states, using another representation
or evaluating another statistic requires its own cost analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_chunks.py
~~~
