# How much the four address rows share

A new split-prime strip through **84 million** eliminated 23,786
additional labels from the [four address rows](grid_parallel_sqaddress.md).
That leaves **8,847,351** candidates of unknown primality. In a model
where one random shift drives all four rows at each unseen split prime,
and the remaining uncertainty is independent between labels, the
discovery estimate stays near 71.3%. Even selecting the best subset
in that model takes about **4.91 million tests for 50%**.
[Offline replay](grid_parallel_sqdepend.py)

| Screen | Surviving labels | Expected primes | Model chance of at least one | Tests for 50% in model |
|---:|---:|---:|---:|---:|
| 76 million | 8,896,048 | 1.248695 | 71.31198–71.31221% | 4,938,170–4,938,179 |
| 80 million | 8,871,137 | 1.248710 | 71.31241–71.31264% | 4,924,282–4,924,291 |
| 84 million | 8,847,351 | 1.248703 | 71.31222–71.31244% | 4,911,106–4,911,115 |

The narrow intervals bound the arithmetic **inside this model**.
The true event of a prime existing is identical at all three stages.
Predictions change slightly as each new screen supplies observations.
The main uncertainty is how prime outcomes behave after local
constraints are imposed.

## A fresh strip in the actual grid

The viewer's descending prime progression and an independent ascending
sieve agreed on all 109,830 split primes in \((80000000,84000000]\).
At each such p take \(r^2=-3\bmod p\). The value
\(w_j=(u_j-2/Y)/r\bmod p\) is an arithmetic progression in row j.
Of the two signs, at most one is an odd address below p. The replay
independently rebuilt Y from K and the power of three for every
reported hit and verified direct divisibility.

| Row | Strike incidences | Distinct addresses | New exclusions after 80 million | Remaining |
|---:|---:|---:|---:|---:|
| 1 | 6,043 | 6,033 | 6,016 | 2,211,769 |
| 2 | 6,039 | 6,036 | 6,021 | 2,211,654 |
| 3 | 5,971 | 5,963 | 5,949 | 2,211,888 |
| 4 | 5,824 | 5,820 | 5,800 | 2,212,040 |

Conditioned on the 80-million survivors, the model predicted
23,737.1 new exclusions. Of the survivors, 74,385 had an address hit
in a different row in the earlier strip. They incurred 205 new
exclusions against 199.44 expected after matching selection counts
within each row. This provides little evidence for prioritizing
shared addresses.

For simultaneous strikes by one prime, keep the **original** address
list in every row. The independent comparison gives a binomial
law at p with probability \(2\cdot2224012/p\). The shared simulation
adds one uniform residue to all four w values independently for
each p and repeats the whole strip 32 times.

| Rows struck | Actual primes | Independent mean | Shared simulation mean | Shared simulation SD |
|---:|---:|---:|---:|---:|
| 0 | 87,815 | 87,865.29 | 87,887.62 | 129.95 |
| 1 | 20,238 | 20,162.04 | 20,160.97 | 110.77 |
| 2 | 1,694 | 1,735.32 | 1,713.44 | 46.30 |
| 3 | 81 | 66.39 | 65.50 | 9.16 |
| 4 | 2 | 0.95 | 2.47 | 1.95 |

To reconstruct the survivors, use the full-size parameters from
the address replay and call `row_survivors(y, us, points)`.
It returns four sorted v arrays. Their concatenated little-endian
uint32 SHA-256 is
`3e923773e8d7af1c29f2ad71a28cd497c282f8f03e64c11e44480fed188fd68e`.
For the fresh strip alone, `strike_block(y, us, points)` returns the
primes and a row-by-prime array of hit addresses with zero for misses.

## One-point calibration

Use the notation of the address construction with screen T. Consider
translating all u values by a common multiple of \(2M\). At a prime
\(p>T\) there are two forbidden translations if \(p=1\bmod3\) and
\(p\ne F\), and zero otherwise. All labels are units at F.
For a particular survivor prescribe the Bateman–Horn local estimate
\(\rho_i=C_T/\log N_i\). With \(\chi\) the nonprincipal character
modulo three, write
\[
 C_T=
 \frac{1}{L(1,\chi)}
 \prod_{p\le T}\frac{1}{(1-1/p)(1-\chi(p)/p)}
 \cdot\frac{1}{1-2/F}
 \prod_{\substack{p>T\\p=1\bmod3}}
       \left(1-\frac{1}{(p-1)^2}\right)
 \prod_{\substack{p>T\\p=2\bmod3}} \frac{1}{1-1/p^2}.
\]
This factors the usual corrections
\((1-\nu(p)/p)/(1-1/p)\) through
\(L(1,\chi)=\pi/(3\sqrt3)\). For \(p\le T\) the imposed survival
contributes \(1/(1-1/p)\). The two remaining products together are
between \(1-1/(T-1)\) and \(\exp(1/(T-1))\) by integral comparison.
The replay multiplies the finite factors in blocks using exact
integer products and interval arithmetic.

At 84 million this gives
\(32.49836848<C_T<32.49836927\), or **1.00001040 to 1.00001043**
times \(e^\gamma\log T\). The split-prime structure adds about ten
parts per million over the ordinary Mertens estimate at the same
cutoff. The size bounds used for all labels are
\(100000001<\log_{10}N_i<100000003\).

## What the model assumes

At any finite set of unseen split primes above T except F, take
independent uniform translations modulo each p. Within one prime
use the same translation for every row and address. Each label
survives these trials with probability \(s=\prod_p(1-2/p)\).
Choose the set such that \(s\ge\max_i\rho_i\). Given the survivors,
declare each successful independently with probability \(\rho_i/s\).
The bounds hold uniformly in the finite set. This is a random local
model for a deterministic list.

The independent final choices matter. For example, keep the same
shared trials from 84 through 85 million. There are at most 166,667
possible split positions, each striking at most four labels. If all
survivors compare the **same** uniform draw to their individual
\(\rho_i/s\), the chance of any success is below
\(1.418\cdot10^{-7}\). Conversely place intervals of lengths
\(\rho_i/s\) consecutively around a unit circle and draw one
uniform point. Their total length exceeds one even at the minimum
survivor count, so a success is certain. Both couplings preserve
the same per-label probabilities and the same local trials. They
illustrate how little the marginals alone determine.

## Bounding the shared correlations

Fix any m surviving labels and a subset of k of these, \(k\le16\).
Let \(D_{i,p}\) be the two forbidden translations at prime p, with
union size \(d_p\) over the k labels. Their joint success probability
divided by \(\prod_i\rho_i\) is
\[
          \prod_p\frac{1-d_p/p}{(1-2/p)^k}.
\]
A lower bound follows from \(d_p\le2k\) and second-order Bonferroni
for the denominator. Since the primes are 1 modulo six, the product
is at least
\[
 1-\frac{4\binom{k}{2}}{1-2k/T}\left(\frac1{T^2}+\frac1{6T}\right).
\]

For the upper bound put
\(h_{ij}=\sum_p|D_{i,p}\cap D_{j,p}|/(p-2k)\).
Each local factor is at most
\(1+(2k-d_p)/(p-2k)\).
The ratio is therefore at most \(\exp(\sum_{i<j} h_{ij})\).
Different addresses in a row have disjoint forbidden sets.
Across rows an intersection has size at most one, since the centers
differ by \(2M\Delta\) with \(1\le|\Delta|\le3\) and p cannot
divide this. For addresses v and w, intersection requires p to
divide one of
\[
                     (2M\Delta)^2+3(v\pm w)^2 .
\]
Both positive integers are below \(2^{25826}\). Together they have
fewer than 2,000 distinct prime divisors above T. Hence
\(h_{ij}\le H=2000/(T-2k)\).

For a sharper average, each of the two forbidden residues of one
label can coincide with at most one label in each other row.
Summed over unordered pairs of m labels, the intersection count
at any p is at most \(3m\). Set \(U=2^{34}\). Sum through U over
all integers congruent to one modulo six, then use the divisor
bound above U. The pair average is at most
\[
 A=\frac6{m-1}\frac{1/T+\log(U/T)/6}{1-2k/T}
          +\frac{2000}{U-2k}.
\]
Averaging over all k-subsets gives an upper bound on the mean
joint ratio of \(1+\exp(\binom{k}{2}H)\binom{k}{2}A\)
by \(e^x\le1+xe^{\binom{k}{2}H}\) on this range.

Multiply the ratio bounds by
\(\binom mk(\min_i\rho_i)^k\) and
\(\binom mk(\max_i\rho_i)^k\), respectively. Alternating
Bonferroni sums through terms 16 and 15 bound the chance that
any of m tests succeeds. The comparison applies to any order
chosen using the known screen results, with subsequent decisions
based only on prime or composite outcomes. Until the first success,
the sequence of choices follows the all-failures path, fixing one
subset for each budget.

## Independent small-label control

The replay used a fresh auxiliary prime 1039 and 256 rows apiece at
bounds 73, 109, 151, 199 and 251. Within each group of four consecutive
rows it counted actual primes, panels with a prime, and unordered
prime pairs. FLINT rejected composites, and the exact signed cubic
test verified every remaining prime. For the model, use the local
constant through 4096 with its remaining relative correction below
0.025%. Simulate the shared shifts through 4096, skipping 1039,
with 2,048 draws per spacing pattern. Compute the final independent
probabilities conditionally on each simulated mask.

| Measure across 19,712 labels in 320 panels | Observed | Independent | Shared |
|---|---:|---:|---:|
| Primes | 350 | 341.51 | 341.51 |
| Panels with a prime | 203 | 210.53 | 210.51 |
| Prime pairs in a panel | 197 | 180.53 | 180.10 |

These controls check behavior on smaller integers. The prime
status of every giant survivor remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqdepend.py
~~~
