# Omitting sides from the generalized Fermat order proof

## Protocol · December 21, 2026

Test whether integrality of the product of prime predecessors
can replace some of the short side powers in the
[shift-one certificate](gfn_symmetric_carry.md). Keep the
old Euler endpoint, the same selected inputs and no credit
for also using the [earlier full symbol](gfn_rational_axis.md).
A design pilot counted 657 raw pairs with nine distinct odd
axes on [shift one](gfn_disjoint_grid.md), five on
[shift four](gfn_shift_four.md). The pilot used only the
input keys. No prime labels or deep sieve outcomes enter
this test.

* Check the product inequalities on every sorted multiset
  of three through six synthetic prime predecessors with
  common two-part F at least two, allowing extra twos.
  Use F equal to 2, 4, 8 and 16 and multipliers one through
  eight. Choose the smallest compatible index bound for
  each example, also try the trivial bound. Require the
  positive integer recurrences and strict upper bounds to
  hold whenever applicable. Count failures after giving
  the product one extra unearned factor of F.
* Prove that an entire odd prime power of the base can be
  dropped when it equals 5, 7, 11, 13 or 17 at shift one.
  On shift four or above allow any omitted product up to
  255 or equal to 385. Independently reproduce the five
  fixed remainder gates from a prime-researcher's exact
  powers with outward-rounded high bits. Require matching
  768-bit prefixes and uniform certification for every
  retained-side multiplier less than \(2^{333}\). No
  sampling argument may remove a side.
* At \(L=4,8,16\) check all odd cores from 5 through 199
  coprime to three at shifts 1 through 5. Enumerate subsets
  of entire odd prime powers. Replace the physical constants
  by the actual inequality for the small input and use one
  copy of each retained prime in W. Compare each qualifying
  certificate with direct powers, the complete order test
  and FLINT. Include repeated prime powers, actual primes,
  composites, inconclusive primes and the empty retained
  set. Reject any false certificate or loss of an old proof.
* Use the two raw axis cardinality histograms as upper
  bounds on expensive rows, before any sieving or
  deduplication. Compare the original charge, the tightened
  charge for exactly the old proof, omissions already
  justified by its index bound, and the new remainders.
  Use the existing binary tree, three copies, initial width
  and phase caps, conditional supply, retry charges, proof,
  independent replay and audit at both densities. Count
  any increase in long exponent length inside the full
  width envelope. Distinguish a tighter cost ceiling from
  measured time saved. Reject a price improvement that
  depends on selecting a favorable distribution of deep
  survivors.

After the first replay I tightened the two most expensive
bins by counting the actual union of the key supports on
every raw pair that could reach eight. I required the new
bounds to dominate the separate-count bounds on all arms.
The last run also compared both directed floors before
extracting their low 768 bits.

## A deterministic order bound

Write \(B=2^s d,\ d\) odd, \(L=2^{23},\ N=B^L+1,\ M=N-1\)
and \(F=2^{sL}\). Partition the odd prime powers of d
into the omitted product \(d_0\) and all remaining powers.
For each retained prime r use the least \(w_r=r^{e_r}\)
at least \(2^{37}\). Define
\[
 W=\prod w_r,\quad V=\prod(w_r/r)<2^{333},
 \quad U=d_0^L V,\quad K=M/U.
\]
There are at most nine separate primes and every
\(e_r\le16\). All required divisions are exact.
Test \(H=3^{M/(2W)}\) for \(H^W=-1\) and every
\(H^{W/w_r}\ne-1\) modulo N. On a sign pass the
order O of three divides M and has two-part F at every
prime divisor of N. Each side pass says
\(w_r\nmid M/O\), hence \(M/O\mid U\) and \(K\mid O\).
This is the [original order proof](gfn_symmetric_carry.md)
with some primes deliberately untested.

Assume \(U^2<N\). Two prime occurrences are impossible.
For \(N=pq\) the order modulo either prime divides M
and therefore both \(p-1\) and \(q-1\). Lifting to a
repeated prime cannot enlarge it since the extra prime
would divide both M and N. Thus \(O\le\sqrt N-1\),
contradicting \(O\ge M/U\).

Suppose there are \(k\ge3\) prime occurrences
\(q_i=1+F a_i\) in increasing order, repetitions allowed.
The lcm of their predecessors divides
\(\prod_i(q_i-1)/F^{k-1}\), so
\[
 t=\frac{\prod_i(q_i-1)}{K F^{k-1}}
\]
is a positive integer. It follows that \(U>F^{k-1}\)
because \(\prod_i(q_i-1)<M\). This already proves
primality for \(U\le F^2\).

For a stronger test take \(A_j=\prod_{i\le j}a_i\),
\(P_j=\prod_{i\le j}q_i\), starting at one. For \(0\le j<k\)
the integer
\[
 \Delta_j=A_j U-t F^{k-j-1}P_j
\]
satisfies
\[
 0 < \frac{\Delta_j}{A_j U}
 =1-\frac{N}{N-1}\prod_{i>j}(1-1/q_i)
 <\frac{k-j}{q_{j+1}}.
\]
For positivity the subtracted numerator is at most
\(N-N/q_{j+1}<N-1\). For the upper bound use the sum
of the tail reciprocals. Put
\(R=1+((U-1)\bmod F^{k-1})\). Then
\(\Delta_0\ge R\) and every other \(\Delta_j\ge1\).
In particular \(R F<kU\). Also
\[
 A_1< kU/(FR),\qquad A_{j+1}< (kU/F) A_j^2 .
\]
Iteration and \(q_i<2F a_i\) now require
\[
 \boxed{N < (2F)^k(kU/F)^{2^k-1}/R^{2^{k-1}}.}
\]
A prime-researcher supplied the positive prefix recurrence.
These are necessary inequalities for a composite **after**
the indicated order checks. Failing one rules out that k.
The checks do not need any of the \(q_i\) or \(a_i\).

## Five computations shared by the whole search

The physical width gives \(2^{39L}<N\) and \(B<2^{40}\).
On shift one take \(d_0\) in \(1,5,7,11,13,17\).
On shift four with \(4\le s\le10\) allow \(d_0\le255\)
or \(d_0=385\). All satisfy \(U^2<N\).
The [driver](gfn_order_remainders.py) verifies these
five fixed fractional parts
\[
 x=\left\{\frac{d_0^L}{F^{k-1}}\right\},
 \qquad w=\lfloor 2^{768}x\rfloor.
\]

| s | \(d_0\) | k | Bits of convergent denominator |
| ---: | ---: | ---: | ---: |
| 1 | 11 | 4 | 336 |
| 1 | 13 | 4 | 338 |
| 1 | 17 | 4 | 336 |
| 1 | 17 | 5 | 336 |
| 4 | 385 | 3 | 336 |

A prime-researcher computed each full integer \(d_0^L\)
using GMP and extracted the 96-byte big-endian prefix.
The driver checks each digest against two directed MPFR
powers of \(d_0/2^{s(k-1)}\) with precision the integer
bit bound plus 832. The two scaled floors agreed as
integers. Let \(D=2^{768}\). For each \(w/D\) the driver
takes the first ordinary convergent p/q with \(q>2^{335}\),
verifying \(q<2^{365},\ \gcd(p,q)=1\) and
\(q|wq-pD|<D\). For every \(1\le V<2^{333}\),
\[
 \|Vx\|_{\mathbb R/\mathbb Z}
 \ge 1/q-V/q^2-V/D > 2^{-367}.
\]
Thus \(R>F^{k-1}/2^{367}\) uniformly in every other side
of every physical input. All five checks are fixed setup.

* For shift one the boxed bound with \(R\ge1\) and
  \(17^4<2^{17}\) gives \(\log_2 N/L<25.751\) at k=3.
  At k=4, using \(d_0<8\) and \(R\ge1\) gives less
  than 34.001. For 11, 13 or 17 the certified R at
  k=4 instead gives less than 28.751. Each contradicts
  the strip minimum. At k=5 the direct \(U\le F^4\)
  covers all except 17, where \(RF<5U\) contradicts
  the gap since \(17^2<2^9\). For \(k\ge6\) use
  \(U<F^5\).
* On shift four, \(255^{256}<2^{2047}\) gives \(U<F^2\)
  for every omitted product through 255. For 385 the same
  direct argument works at \(s\ge5\). At s=4 the k=3
  gap contradicts \(RF<3U\) since \(385<2^9\), and
  \(U<F^3\) covers larger k.

## How many powers remain

Let m be the number of distinct odd primes in d. Sort the
corresponding **whole prime powers in d** as \(u_1<u_2<\dots\).
They are distinct integers. On shift one \(d<2^{39}\).
With eight axes \(u_1\le17\), since the eight smallest
allowed powers above 17 already have product above the
strip. With nine, at least one of 5 and 7 occurs exactly
once. Relative to \(5\cdot7\cdots31\), repeating both
costs a factor 35, repeating one while omitting the other
at least \(5\cdot37/7\), and omitting both at least
\(37\cdot41/35\). All three exceed the allowance.
Omit one such prime with nine axes, or the first with
eight. This leaves at most eight sides.

For shift four \(d\le\lfloor B_{\max}/16\rfloor\).
With five through seven axes \(u_1\le255\). With eight,
\(u_1u_2\le255\), since either \(u_2\le13\), or
\(u_2\ge17\) and the last six are at least
\(19,23,25,29,31,37\). With nine, 5, 7 and 11 all
occur once, since even the least repetition or a
replacement of 11 by 37 exceeds the strip. Drop the first
one, two or three powers respectively. This leaves at
most six sides. As a control use the old index bound only,
dropping just 5 and 7 in the nine-axis case. For rows
with fewer axes keep the old tree in both grids.

Dropping sides preserves every prior proof and may turn
some inconclusive primes into proofs. The full sign at
a fixed N is independent of W. The remaining inequalities
are exactly a subset of the old ones. Use the old conditional
fixed-three miss allowance in full. There is no added
assumption on composite outcomes.

## Finite controls

For synthetic sorted tuples use \(K=F\) and
\(K=\gcd(N-1,\prod(q_i-1)/F^{k-1})\), merging equal choices.
All 18,305 cases and 98,468 prefix inequalities passed.
An extra F in the denominator broke integrality in 5,098
cases. The synthetic q values need not be prime. This
control concerns the integer inequalities alone.

| L | Inputs | Primes | Old inconclusive primes | Subset checks | Omitted | Beyond old bound | Additional proof cases |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 330 | 69 | 10 | 478 | 148 | 7 | 5 |
| 8 | 330 | 22 | 2 | 487 | 157 | 16 | 1 |
| 16 | 330 | 22 | 2 | 494 | 164 | 23 | 2 |

There were 15 omissions involving repeated powers and 48
empty trees. All 1,459 decisions checked against the direct
powers preserved prior proofs. FLINT found no composite
acceptance. Counts are per input and subset and give no
estimate of physical prime density.

## Revised 50% upper budgets

The [binary tree](gfn_symmetric_carry.md) with m retained
sides has \(2m-1\) short powers including the full check.
Set \(b=39,36\) for shifts one and four, \(S=37m+b\), and
\(t=\lfloor\log_2m\rfloor\). At each of t complete levels
the product of the exponents divides W and is below \(2^S\).
Charge \(S-1\) squares and the same number of products
per level. The \(h=2m-2^{t+1}\) deepest leaves contribute
at most \(37h+b-1\) more of each when h is positive.
For \(m=3,5,7,9\) they are the h smallest powers under the
old recursive split, so use \(\lceil hS/m\rceil-1\).
At m=6 the deeper leaves are interleaved. Use the first
bound there. Finally charge at most
\(\min(49,\lceil S/m\rceil-1)\) for the smallest side.
At nine sides on shift one this reproduces the original
1,236 of each, 17 conversions and 17 comparisons. Each
copy still includes ten seconds of control work.

For a pair of raw keys, add their odd support sizes and cap
at nine. Wherever the sum could reach eight, count the exact
union, rounding up to at least seven. The resulting counts,
in ascending order from two through nine, are

~~~text
one      0     0 182744 1284210 2643778 1570674 73138 657
four    25  9360 887865 2386322 1964964  506705  4754   5
~~~

These overcount expensive inputs because even duplicate,
nonprimitive and struck rows participate. Every chosen
candidate can be assigned a distinct raw pair. The
maximum retained size is nondecreasing in the input bound
for each method. Charge the n most expensive raw rows.
All four quotas reach the bin of size six.

In the [joint width and valuation transfer](gfn_phase_transfer.md)
write \(D_0\) for the prior virtual discount, \(P_0\)
for the virtual price, P for the actual full-width price,
m and p here for the mixed and plain tariffs, and c for
the slope of the valuation bound. Let \(S_n\) be the total
three-copy saving on these n raw rows, and \(\delta_n\)
the saving on the last of them. A shorter list of \(n-j\)
rows saves at least \(S_n-j\delta_n\). Thus subtract
\(S_n\) and replace the width credit by
\[
 D_0\min\left\{
 \frac{P-cL(m-p)-\delta_n}{P_0},\frac m{m_0}
 \right\}.
\]
On the archived shift-four plan the second ratio stays
one. Use the original virtual admission rule and quotas.
A smaller W can add fewer than 50 mixed steps per dropped
prime up to rounding, hence at most 50 per omission. Both
arms already pay the full pre-division width. The old
span limits still cover the longer stream. Keep the old
12,000 terminal retries, all recovery and independent
replay prices, 100 audit years, all 79-bit screening,
supply assumptions and prime-rate uncertainty. Charge a
further ten seconds once for the five remainder checks.
Any additional unpriced setup can be compared directly
with the small marginal savings below.

| Projected T4-years | Previous | Same sides, tighter counts | Old omission bound | New bound |
| --- | ---: | ---: | ---: | ---: |
| One, archived | 99,995.960 | 99,995.006 | 99,995.006 | **99,994.987** |
| One, archived 99% | 100,987.446 | 100,986.479 | 100,986.479 | **100,986.460** |
| Four, peaks | 114,398.422 | 114,397.149 | 114,396.698 | **114,396.698** |
| Four, peaks 99% | 115,538.836 | 115,537.549 | 115,537.094 | **115,537.094** |
| Four, adverse | 115,812.414 | 115,811.141 | 115,810.690 | **115,810.690** |
| Four, adverse 99% | 116,966.977 | 116,965.690 | 116,965.235 | **116,965.235** |

At nominal peaks the total bound drops 1.72339 years
(.0015065%, 1.00001507×). At identical tightened counts
the saving over retaining every side is .450389 years
(.0003937%, 1.00000394×). The new theorem improves on
the old omission bound by only **28.46 seconds** because
just five raw pairs require its extra case. At archived
shift-one prices the total reduction is .972531 years
(.0009726%, 1.00000973×), of which **604,744.56 seconds**
(.00001916%, 1.00000019×) come from the new proof.
Independent decimal calculations reproduced both marginal
differences. These are differences of conservative budgets.
They do not measure the actual time saved on a deep list.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_order_remainders.py
~~~

The initial axis pilot and both pricing runs on one
low-priority M4 thread took 3.49 CPU / 3.55 wall seconds,
peak RSS 94,191,616 bytes. Exact independent powers took
.39 CPU / .41 wall seconds at 114,229,248 bytes. A decimal
replay took .03 CPU / .05 wall seconds at 17,022,976 bytes.
No new accelerator or cloud use or physical prime labels.

