# A collective zero test and its missing digits

Extending the [sextic screen](grid_pell_six.md) from \(2^{20}\) through
\(2^{22}\) excluded **834,189** additional composites. Both methods
left **8,357,520** labels without a known divisor from that range.
The [replay](grid_pell_collective.py) uses one low-priority thread.

A collective GCD gives exactly the product of prime labels in any
batch. Its output needs just 85 bits after an initial shift to
distinguish an empty result. On 140 reduced labels it took 54.27 ms
against 9.46 ms for individual Euler tests. Truncating the inputs
has a specific problem on the real grid. With only 213 of the
newly confirmed composites, **every possible prime** in the original
screen can be paired with an all-composite batch giving identical
symmetric polynomial observations through 221,461,748 binary places.

## Exact collective test

Write
\[
 m=110730874,\quad Q=2^m,\quad u_i=1000000001+10i,\quad
 h_i=11u_i^2,\quad N_i=1-Qh_i+Q^3h_i^3/4,\quad
 E_i=(N_i-1)/2
\]
for \(0\le i<2^{25}\). For any subset of the original 9,191,709
survivors define
\[
 M=\prod_i N_i,\qquad R_i=(1+5^{E_i})/2,\qquad
 W=\gcd(M,\prod_i R_i).
\]
Then \(W=\prod_{N_i\ {\rm prime}}N_i\).
Indeed if p divides a label and any \(R_j\), then the order of
5 at p has two-part Q because \(E_j\) has exact two-part \(Q/2\).
Thus \(p=1\bmod Q\). The [proper-divisor exclusion](grid_pell_six.md#candidates-and-a-deterministic-proof)
forces p to be the entire label. No other distinct label can
contain this prime, and the prime contributes its own Euler hit.
This works when composite labels share factors.

Each selected label is \(1-Qh_i\bmod Q^2\), so
\[
             11^{-1}(1-W)/Q\bmod2^{85}
               =\sum_{N_i\ {\rm prime}}u_i^2.
\]
The inverse is modulo \(2^{85}\) and the ordinary sum fits because
\(9191709\,u_{2^{25}-1}^2<2^{85}\). Zero certifies an all-composite
batch. Repeated halving can locate a hit. This adapts the
[aggregate octic comparison](grid_octic_powers.md).

In the direct implementation compute \(X=5^{Q/2}\) and
\(Y=X^{Q^2/4}\) modulo M. Each factor \(Y^{h_i^3}+X^{h_i}\)
equals \(2X^{h_i}R_i\bmod M\), with multiplier coprime to M.
The two shared powers require \(3m-3=332192619\) squarings on a
modulus whose bit length grows with batch size. At reduced
\(s=100,\ m=202,\ u=1+10i,\ 0\le i<140\), FLINT verified primes
at \(u=561,671,1291,1321\). Among 28 groups of five, 25 returned
one as their GCD, two returned one prime and one returned the
product of two primes. The medians above use three runs with the
same FLINT backend. The replay checks the low-word formulas
independently by direct modular powering.

## What the truncated inputs preserve

Put \(\lambda=(5^{Q/2}-1)/(2Q)\), an odd integer by repeated
squaring. Expand \(5^{E_i}\) in powers of \(2Q\lambda\), using
\(2E_i/Q=-h_i+Q^2h_i^3/4\). Thus
\[
             (N_i,R_i)=(1,1)-Qh_i(1,\lambda)\pmod{Q^2}.
\]
Every integer polynomial symmetric under simultaneous permutation
of the pairs has the same partial derivatives in each position of
a given type at the all-ones point. The higher-order terms vanish
modulo \(Q^2\). Consequently **all** such polynomial values modulo
\(Q^2\) depend only on the batch size and \(\sum h_i\).
This also covers ratios having odd denominators and adaptive
choices of the next such polynomial from prior answers.

This limitation concerns the raw pairs and symmetric operations.
It allows algorithms using label identities, asymmetric weights,
higher digits, or residues first reduced modulo odd candidate
products to obtain different information.

## An equal-sum construction for every possible hit

All helper positions below passed the original screen and have a
verified divisor between the two cutoffs. Reserve the five indices
\(180,731,12,298,179\), one per residue modulo five. For any
possible prime at i, choose its corresponding reserved index j.
Then \(200\mid u_i^2-u_j^2\) by expanding the difference. For any
rectangle of four distinct indices,
\[
 u_b^2+u_{b+d+e}^2-u_{b+d}^2-u_{b+e}^2=200de .
\]

The replay finds **52 disjoint rectangles** among the confirmed
composites, avoiding the five reserved indices. Taking the two
positive corners on the left of an equality and the two negative
ones on the right produces the weight \(de\) after division by 200.
Swapping sides negates it and omission gives zero.

The first two weights are 2 and 3. Their signed sums include every
integer from −3 to 3. Given coverage through absolute value L,
adding any weight \(w\le2L+1\) extends coverage through \(L+w\)
because the three translated integer intervals touch or overlap.
The replay verifies every weight anew by subtracting the four
squares and checks disjointness. The final L is
3,975,676,672,363,678, above the largest required integer
3,918,393,023,222,323.

Starting with i on the left and j on the right, use these signed
sums to cancel the difference exactly. Each side has the same
number of positions, at most 105. If i is prime the left batch has
that single prime, the right batch has none, and their symmetric
observations modulo \(Q^2\) are identical. In particular their
true GCDs differ at bit m. This conditional statement needs no
estimate of the number or locations of primes in the full grid.

## Screen verification

The first pass enumerates \(p=x^2+11y^2\), takes the six predicted
roots at each represented prime in the added band, and checks
direct substitution at the initial position of every progression.
The second pass computes the roots of the sextic directly modulo
every prime in the band. It verifies equality of the removed sets.
The function **composites()** returns the exclusion mask and the
new live mask, each one byte per original index.

| Mask | SHA-256 |
|---|---|
| Newly excluded | 8b4e3d83ba2016cd8f51150702eedd605e31c7231c4da87317fa1d251c0e701c |
| Remaining | d407ea9469e910631d4e1d38de4be378966bbdb5cba42e451b156b6327e17c2d |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_collective.py
~~~

