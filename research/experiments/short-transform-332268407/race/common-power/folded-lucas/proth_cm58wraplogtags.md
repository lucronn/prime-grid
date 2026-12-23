# Two prime positions from one 61-bit product

The [replay](proth_cm58wraplogtags.py) selects 9,306,307 actual
positions and computes their product modulo \(2^{61}-1\). Dividing
out the composite contributions would give a word that can identify
a single prime or, with limited ambiguity, two primes. The division
requires a second product whose full-scale value is unknown.
Constructing it by scanning prime powers is prohibitive. The
[earlier graph](proth_cm58wraplogprune.md) and the 587-bit
[readout](proth_eta_prime_product.md) can both be omitted here.

The [shared factor calculation](proth_cm58wraplogtagband.py) also
proved **527,575 additional distinct candidates composite** in the
two existing lists. The details below distinguish the verified
factor results from simulations of the product decoder.

## Full-scale arithmetic

Set \(M=332192807,\ Q=2^M,\ Z=2^{28},\ D=3Q\) and
\(n_i=1+k_i Q,\ k_i=2+3i\) for \(0\le i<Z\). Start with the
[23,300,718 original trial survivors](proth_cm58wraplogroot.md).
Use
\[
 L=2^{61}-1,\quad A=2^{17},\quad
 w_i=A+k_i\equiv A n_i \pmod L .
\]
Indeed \(M=44\bmod61\). The largest \(w_i\) is 805,437,439,
so \(w_i^2<2^{60}<L\). Every candidate is a unit modulo L since
L is prime and \(0<w_i<L\).

The [tag sieve](proth_cm58wraplogtags.cpp) groups a position under
a prime \(p>28380\) dividing \(w_i\). Since \(28381^2>\max w_i\)
there is at most one such prime per position, with multiplicity one.
Its cofactor is at most 28,380. Take up to the first six survivors
in increasing index order for each p. To find them, iterate
\(w=p b\) with \(b=p\bmod3\), then add three to b each time.
Here \(w=1\bmod3\). This primality check on p concerns an auxiliary
30-bit number.

| Minimum number of selected positions per tag | Number of tags |
|---:|---:|
| 1 | 6,048,648 |
| 2 | 1,321,550 |
| 3 | 726,202 |
| 4 | 504,172 |
| 5 | 388,791 |
| 6 | 316,944 |

Call the selected set S. Independent segmented prime enumeration and
vector filtering reproduced the counts, sums of indices and tags,
digest of the first representatives, and sorted ratio digest below.
For the native list the SHA-256 of the pairs (index, tag) in tag and
then index order, as little-endian uint32, is
`11c2beb7490399c0580677aedd9be2176823511043907bc32c92ac298d9f241c`.
Direct native multiplication and a separate tree multiplying shifted
values with split 31-bit limbs agree on
\[
 \prod_{i\in S} w_i\bmod L=2051123114421843597,\qquad
 U=\prod_{i\in S} n_i\bmod L=1286963430046292535 .
\]

## Missing product

For every rational prime \(r>Z\) and \(d=r^e<D,\ e\ge1\), set
\[
 i(d)=(-2-2^{-M})/3\bmod d,\quad 0\le i(d)<d .
\]
Form \(V\) by multiplying r modulo L once per such power for
which \(i(d)\in S\) and \(d<n_{i(d)}\). No prime of interest
divides two different candidates. Their index difference would
be a nonzero multiple of r of magnitude below Z.

For a composite survivor every prime power dividing it is proper.
The integers are 2 modulo 3, excluding squares. If one were an
odd proper power, its base would be 1 modulo Q by invertibility
of odd powering on the units, making its cube too large.
The complementary divisor of any proper prime power exceeds Z.
Thus the power is below \(n_i/Z<D\). The contributions for r
multiply to \(r^{v_r(n_i)}\). Consequently
\[
       R=U/V\bmod L=\prod_{i\in S,\ n_i\ {\rm prime}} n_i\bmod L.
\]
Every operation on the output accumulator fits in one word plus
a wide product. Generating the powers and finding their positions
is the remaining bottleneck. For example, the direct loop already
visits all primes between Z and D at exponent one. Its size is
of order \(2^M/M\). Tracking the first factor of each composite
and deleting that whole label can stop near the square root, still
exponential. The 61-bit width supplies no discovery ETA.

## Decoding and collisions

Assuming at most two primes, the least residue of \(A^2 R\) is
the ordinary integer \(A^2,\ A w_i\) or \(w_iw_j\). Factor this
small integer. The number of factors above 28,380, with multiplicity,
distinguishes the three cases. A tag leads to at most six positions.
For a pair, choosing the first w fixes the other by exact division.
Return the smallest index in the lexicographically first admissible
pair and require a full base-three Proth proof. A count above two
may lead to an arbitrary word and is excluded from the model bound.

The replay checked 2,048 simulated singletons, 2,048 random pairs,
and pairs sharing a tag on the actual index list. Seven random pairs
had multiple possible preimages. An explicit collision occurs between
(22685, 488290) and (89304, 221814). The simulated inputs use
hypothetical winning positions. Their actual primalities are unknown
to this calculation.

For each tag, record the reduced ratios \(b_1/b_2\) for its
cofactors \(b_1<b_2\). If two different unordered pairs have
equal products, their tags are the same multiset. They share no
position since a common value cancels. Across two different tags
a collision is uniquely specified by matching two cofactor ratios
and crossing the endpoints. With a repeated tag and four sorted
values \(a<b<c<d\), only \(ad=bc\) can cause a collision, giving
the two ratio matches \(a/b=c/d,\ a/c=b/d\). Hence
\[
   E=\sum_\rho\binom{m_\rho}{2}=76514050616
\]
bounds the number of colliding pairs of pairs from above. A bucket
containing j possibilities loses at most \(j-1\le\binom j2\) pairs
when taking the first. The 7,426,354 recorded ratios occupy 10,839
values. The most frequent, \(1/4\), occurs 199,595 times. Sorted
numerator-shifted-by-15 plus denominator words have SHA-256
`3ae5aa6cc6b85b578dfd18161fb562c553923d61d1dd82c110f49a37c9a01e2d`.

## Conditional chance of finding a prime

Apply the [joint assumptions](proth_cm58wraplogroot.md) to the
chosen positions. For a trial bound B use marginal bounds
\(\ell,h\) of 149 and 151 per billion at 28 bits or 165 and 167
per billion at 31 bits. For distinct positions up through order
13, assume joint probabilities between the product of the
marginals and that product times \(1-\epsilon_j\), where
\(\epsilon_j=\binom j2/(B-j-1)\). Only clean positions need the
lower marginal bound. These are heuristic assumptions on fixed
numbers.

If n positions remain, at least \(c=n-1057\) are clean by the
original perfect-power screen. Put \(a_1=c\) and
\(a_2=\binom c2-E\). With \(v=n-t\), count the events of exactly
one or two correctly decodable clean primes using the lower bound
\[
 \sum_{t=1,2}a_t\ell^t\left[
 (1-h)^v-\binom{v}{12}h^{12}
 -\sum_{j=0,2,\dots,10}\binom vj h^j\epsilon_{j+t}\right].
\]
For each specified set of t primes, factor out its product of
marginals. Apply Bonferroni through eleven exclusions to the
remaining positions. The independent remainder costs at most
the twelfth term and the even terms incur the joint losses.

At the 28-bit cutoff this gives 0.34011105 from singletons and
0.23536226 from pairs, **0.57547331 in total**. The complete
31-bit screen leaves at least 7,052,638 of the selected positions
by subtraction alone. For every possible remaining count through
9,306,307, evaluating \(a_t\) at the bottom of each 10,000-wide
interval and all exclusion terms at its top gives a conditional
floor of 0.56517. Both figures require an exact value of V. They
describe the respective trial cutoffs, before conditioning on
any further archives. They are not measured discovery rates.

## Actual trial interval and merged masks

The [native sweep](proth_eta_band34.cpp) in wide-31 mode visited
50,697,537 primes of sum 81,507,897,728,041,027 in
\(2^{30}<r<2^{31}\). The original 178,659 prefix records matched
byte for byte. All 712,342 records passed independent FLINT primality
checks and positive binary powering. The extension contained
533,683 records at 525,096 positions. The full list after trial
division alone contains 21,047,049 survivors. The native 31-bit
stage took 5.18 seconds on one low-priority CPU thread.

Applying the results to the [previous merged lists](proth_diffusion_cofactor.md)
and using the [quadratic transfer](proth_cm58wraplogcross.md)
gave the following totals. Three removed positions belonged to both
lists.

| Population | Before | Newly excluded | Remaining |
|---|---:|---:|---:|
| Wide | 21,105,457 | 523,625 | 20,581,832 |
| Quadratic | 11,179,497 | 3,953 | 11,175,544 |
| Shared | 70 | 3 | 67 |
| Distinct | 32,284,884 | 527,575 | 31,757,309 |

Examples are \(1073743577\mid n_{173399880}\) and
\(1073921027\mid 1+29(3073+6\cdot9587742)^2Q\).
The ratio of old and new distinct populations is 1.01661. This
measures density gain for a uniform draw if the union contains
a prime. The replay regenerates both masks in memory and checks
their SHA-256 digests.

## Reduced checks and replay

Seven reduced lists used 129 selected survivors. The scan included
115 prime-power contributions, including the second power of 7 in
\(10241=7^2\cdot11\cdot19\). Every denominator matched the
independent Proth and FLINT classification. The true answer
occurred among the returned possibilities in 20,862 overlapping
windows with zero, one or two primes. In the measured run the
small prime-power scans cost 0.348 CPU seconds against 0.000303
for the direct tests. The decoder alone cannot justify extrapolating
a time saving.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogtags.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogtagband.py
~~~
