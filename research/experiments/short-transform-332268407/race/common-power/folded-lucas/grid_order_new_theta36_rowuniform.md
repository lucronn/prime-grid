# Transfer costs for any ordering of the survivors

One year of explicit operand transfers at 320 GB/s covers
**at most 281,315 distinct full Euler tests** on the
fresh grids below, except on draws of probability below \(2^{-40}\).
The limit holds at once for every ordering and grouping, including
orders chosen after seeing the labels. It applies to a total of
160,071,680 raw positions spread over one or several random starts.
[Transfer model](grid_order_new_theta36_chaincost.md#what-an-operation-can-share) ·
[Interval checks and reduced replay](grid_order_new_theta36_rowuniform.py)

The [combined analysis](grid_order_new_theta36_rowjoint.md) converts
these limits into success bounds for a selector that sees first
strikes and early congruence checks. A [binary alternative](grid_order_new_theta36_rowcache.md)
grants 20 MiB per operand at every step.

| Minimum absolute formal exponent per completed test | Paid labels at most | Nominations including one free success |
|---|---:|---:|
| \(2^{81,900,000}\) | 282,300 | 282,301 |
| \(2^{82,178,102}\) | 281,315 | 281,316 |

The full test computes \(2^{(n-1)/2}\bmod n\). Its formal exponent
exceeds both thresholds. The first row also covers a calculation that
rejects a composite after reaching the lower threshold.

## What is counted

Fix an eligible step q from the certified progression and set
\(N=332192810,\ D=\lceil2^N/q\rceil>2^L,\ L=221243946\).
Each position has the form
\[
 n=1+q(D+Z_j+h),\qquad 2^N<n<3\cdot2^N .
\]
The \(Z_j\) are independent and uniform in \([0,D)\). Fix the start
assignments and offsets before drawing them. The unwrapped grid
can use \(h=tV+i\) with shared V, repeated rows and a separate start
for each block of rows. Condition on V and the row indices. Write
\(R=16384\cdot9770\) for the maximum combined position count. The
survivors avoid every prime through 150 million, as they do after
screening through \(2^{50}\).
[Step generation](grid_order_new_theta36_screenyield.md#choosing-the-progression) ·
[Grid sampling](grid_order_new_theta36_rowjump.md#choosing-the-grid)

Starting from 1 and 2, a gate forms
\(Z=2^dXY^{\pm1}\bmod n\), with \(|d|\le 2^{20}\), using the same
rational inputs, shift and output at every label it serves. Numerators
and denominators must be units there. Unary operations are allowed.
Track exponents by the corresponding signed sums and shifts along
each label's actual dependencies. Read each distinct input once per
gate and write its output once. Charge a fraction only the larger bit
length of its reduced numerator and denominator. All arithmetic,
screening, setup and final proof are free. This model charges transfers
at gate boundaries. Fused kernels with persistent on-chip values or
different representations need a separate traffic calculation.

The paid-label limit allows arbitrary feedback. The nominations column
assumes each distinct unsuccessful candidate incurs a completed test
before it can be discarded. Reusing a completed result is free. The
first success may be declared without charging its own test. A filter
that can discard a label earlier changes the link between transfers
and nominations.

For a discovery bound from a screen transcript,
the selector must also obey that transcript's information rules.
For example, if it sees only the specified screen data and true binary
primality responses, follow its all-failure path through the nomination
limit. A success outside the exceptional draws must appear on that
list. Add the exception probability once to the list's hit bound.
Using intermediate residues to choose the next label would require
another probability argument.
[Screen observations](grid_order_new_theta36_rowmask.md#the-information-in-a-screen)

## Simultaneous bounds over the whole draw

For each positive integer d, one position satisfies
\(\Pr(d\mid n)\le 1/d+2^{-L}\). There is at most one allowed residue
of its start. This estimate applies before screening, so the union
bounds below use all R raw positions. The estimates involve prime
divisors only in the proof.

### A large private divisor

For a survivor, let its small part contain all prime powers supported
through \(2^{1024}\), with their full multiplicities. If that part
reaches \(2^{20000}\), multiplying its prime factors until crossing
the threshold gives a divisor in \([2^{20000},2^{21024}]\). The
[smooth tail estimate](grid_order_new_theta36_chaincost.md#why-most-draws-satisfy-both-conditions)
at tilt 4 bounds the risk over R positions by \(2^{-53}\).

The chance that any label has a repeated prime above \(2^{1024}\)
is at most
\[
 R\left(2^{-1024}+2^{(N+2)/2-L}\right).
\]
This sums \(1/p^2+2^{-L}\) over possible primes, bounding the
reciprocal tail by the integral over all larger integers.

For two positions sharing a start, identical offsets give a single
label. Otherwise each common prime divides their fixed nonzero
difference, with fewer than \(H=N+44\) possible primes. For independent
starts, fix the first label and use its fewer than H prime divisors.
In either case the second divisibility estimate gives a combined
collision risk above \(2^{1024}\) of at most
\[
 \binom R2 H(2^{-1024}+2^{-L}).
\]
The repeat and collision terms together are below \(2^{-930}\).
After removing the small part, each distinct survivor therefore has
a divisor larger than \(2^U,\ U=N-20000\), coprime to every other
distinct survivor outside the exceptional draws.

### Counting the remaining primes

Put \(B=221000000\). If 101 distinct primes above \(2^{1024}\)
divide n, the smallest 67 have product below \(2^B\), since
\(67(N+2)<101B\). For such a product d, the divisibility estimate
is at most \(2/d\) because \(B<L\). With \(a=1024\log 2\), partial
summation of the [theta bound](grid_reciprocal_wide.md#draw-and-size-bounds)
against \(1/(x\log x)\) gives
\[
 \sum_{2^{1024}<p\le 2^B}\frac1p
 \le (1+0.05/a^2)\big(\log(B/1024)+1/a\big)<12.3 .
\]
The sum over unordered sets of 67 primes costs at most
\(2R\cdot12.3^{67}/67!<2^{-43}\). Thus at most 100 primes remain
on each survivor after removing its small part.

### Order of two

Write \(o_p\) for the multiplicative order of 2 modulo an odd prime p.
For every even \(1024\le j\le N/2\), a prime \(p\ge2^j\) with
\(o_p\le M=2^{(j-128)/2}\) must divide \(\prod_{i=1}^M(2^i-1)\).
Its bit length bounds the number of such primes by \(M^2\).
Each prime costs at most \(2^{-j}+2^{-L}\), so the combined risk is
at most \(R(N/2)2^{-127}<2^{-72}\). Taking j just below
\(\min(\log_2p,N/2)\) now gives
\[
 2\log_2 o_p \ge \min(\log_2p,N/2)-130
 \qquad(p>2^{1024},\ p\mid n).
\]

Sort the base-two logs of all prime factors of n, with multiplicity,
as \(a_1\ge a_2\ge\cdots\). If \(a_1\ge N/2\), select only that
prime. Otherwise select all except the largest. In both cases the
selected sum, clipping individual terms at \(N/2\), is at least
\(N/2\). Dropping the small part loses at most 20,000. For any pair
in the selection, the omitted largest term is at least half their
sum, so their sum is bounded by
\[
 B_*=\lceil 2(N+2)/3\rceil=221461875.
\]
At most one selected pair can exceed B. If a pair does, the omitted
largest term is less than \(N+2-B\) and both pair terms exceed
\(2B-N-2\). Four terms this large would exceed \(N+2\).

For distinct primes \(p,r\mid n,\ pr\le2^b\), exclude
\(\gcd(p-1,r-1)>2^g\). The union bound over all positions is
\[
 R(1+2^{b-L})\sum_{d>2^g}
     \left(\frac{1+b\log 2}{d}\right)^2
 \le R(1+2^{b-L})(1+b\log 2)^2\,2^{-g}.
\]
Indeed \(\Pr(pr\mid n)\le(1+2^{b-L})/(pr)\). For each d, sum the
reciprocals of integers \(1+jd\) with \(1\le j\le 2^b\).
The cases \((b,g)=(B,128),(B_*,220000)\) cost less than
\(2^{-45},2^{-1988}\), respectively.

The order modulo n is a multiple of the lcm of the selected orders.
In building that lcm, the product of the pairwise gcds bounds the
loss from the product of the orders. Each \(o_p\) divides \(p-1\).
Charging the larger allowance once in addition to every ordinary
pair allowance gives
\[
 2\log_2\operatorname{ord}_n(2)
 \ge N/2-20000-130\cdot100-256\binom{100}{2}-440000
 =164356205 .
\]
The replay sums all exceptional probabilities to less than
\(1.149\cdot10^{-13}<2^{-42}\). The exported allowance is \(2^{-40}\).

## Counting an arbitrary prefix

Suppose k distinct labels complete a formal power of absolute exponent
at least \(2^J\) within \(W=8\cdot320\cdot10^9\cdot365\cdot86400\)
bits. Keep just their ancestors, including shared gates also serving
other labels. A gate charging s bits has \(C=2s+A,\ A=2^{20}+1\).
For a discrepancy \(Z/(2^d X Y^{\pm1})\ne1\), its numerator minus
denominator is nonzero and divisible by every served label. Thus
\(C\ge mU\) for m distinct labels using it in this prefix.

By the [valuation minor argument](grid_order_new_theta36_chaincost.md#a-large-power-forces-expensive-discrepancies),
each completed label requires a sum of \(\log_2(2C)\) over its
distinct nonexact ancestors greater than \(J-75\). This allows for
the terminal valuation column since \(W<2^{68}\) and the order exceeds
\(2^J\) at both thresholds. The decreasing ratio \(\log_2(2C)/C\)
and \(m\le k\) give
\[
 m\log_2(2C)\le\frac{C}{U}\log_2(2kH)
 \le\frac{2s}{U-A}\log_2(2kH).
\]
Summing once per gate forces
\[
 k<\frac{2W\log_2(2kH)}{(U-A)(J-75)} .
\]
At \(k=282301,\ J=81900000\) the right side is 282,300.4885.
At \(k=281316,\ J=82178102\) it is 281,315.2222. Each contradicts
completion of that many labels. Any longer schedule would also
contain such a prefix, even if several tests finish together.

## Reduced checks

The replay checked 4,078 four-part integer log profiles at totals
61 and 62, including a pair above the reduced bound 40. A second
check used two starts, 12 surviving occurrences and four distinct
labels. One common squaring table and individual products reproduced
all four direct Euler residues. Both determinant cases occurred twice.
All 96 ordered prefixes satisfied the shared-gate charge inequalities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowuniform.py
~~~
