# A shared power for 8,924,558 Proth candidates

The [extended sieve](grid_affine_word_bands.md) leaves **7,572,086**
unresolved candidates. The [split square](grid_affine_word_split.md)
has passed full-size checks on three candidates. The benchmarks and ordinal
indices below use the original sieve for reproducibility.

The grid has **42,467,328** distinct numbers with 100,003,366 to
103,519,883 digits. The first trial division ruled out **33,542,770**.
The model below gives about **66.1%** for at least one prime among
the initial 8,924,558 survivors if hits are independent.

A common exponent reduces the sum of binary squaring counts by a
factor of **328,150**. The larger modulus dominates. A dense residue
covering the whole set occupies at least **4.51 TB**, even allowing
all common factors among candidates. On 64 reduced inputs, one common
power took 45.34 ms versus 1.495 ms for separate Proth powers.
The dense approach misses the one-year target even under the favorable
bandwidth assumptions below.

[Replay](grid_affine_word_shifts.py) · [Batch sieve and weighted square](grid_affine_word_shifts.cpp) ·
[Common field operations](grid_gold_transform.hpp)

The [prime product](grid_affine_word_decode.md) and
[index sums](grid_affine_word_orbits.md) can describe sparse hits in a
few words. Evaluating those words for the actual grid remains open.
The [projection checks](grid_affine_word_projection.md) and
[shared fractions](grid_affine_word_compress.md) give limits for specific
ways of representing the intermediate powers.

## The grid and proof

Set \(D=2^{24}\), with columns \(1\le k\le2^{19}\) and \(s=16k\).
Use 81 rows \(b=2^h u\) with \(10\le h\le19\), odd squarefree
\(3\le u<1024\) coprime to three and \(912987\le b\le1048568\).
The candidate and its Proth exponent are
\[
 n_{b,k}=1+2^s b^D=1+2^{hD+s}u^D,\qquad E_{b,k}=(n_{b,k}-1)/2 .
\]
The odd part and two-adic valuation of \(n-1\) recover u and then
h and s, since \(0<s<D\). Interval logs verify both size endpoints.
Since \(u<2^h\), the odd part is smaller than \(2^{hD+s}\).
Also \(n=5\bmod12\). Consequently
\[
 n\text{ is prime}\quad\Longleftrightarrow\quad 3^{E_{b,k}}=-1\bmod n.
\]
Necessity follows from quadratic reciprocity. A pass forces the order
of three modulo every prime divisor to contain the full two-part of
\(n-1\), which exceeds \(\sqrt n\).

## An exact spacing rule

Every odd column is divisible by 65,537. Indeed \(b^D=1\bmod65537\)
and \(2^{16}=-1\bmod65537\). This removes 21,233,664 candidates
regardless of their row.

For \(g=v_2(k)\), write \(s=2^{g+4}w\) with w odd. At any prime
divisor p the integer \(2^w b^{D/2^{g+4}}\) has order \(2^{g+5}\).
Thus \(p=1\bmod8\), so two is a square modulo p. The integer with
that order is itself a square. It follows that
\(p=1\bmod 2^{g+6}\). This gives the first sieve, which checks
every eligible p through \(2^{18}\) along a complete period of
\((p-1)/32\) columns, since \(2^{(p-1)/2}=1\bmod p\).

For an independent batch sieve, retain the even columns \(k=2j\)
and use only \(p=1\bmod128\). For \(p\le2^{23}\) write
\(p-1=2^a d\) with d odd. For a possible hit \(p\nmid b\) and
\((b^D)^d=1\bmod p\). Hence \((2^{32d})^j=-1\bmod p\).
If \(2^{32d}=1\bmod p\) discard this p. Otherwise let \(j_0\)
be the first power of two with \((2^{32d})^{j_0}=-1\bmod p\).
The admissible j are precisely the odd multiples of \(j_0\) for
this necessary condition.

For each p the native sieve groups the 81 rows by their residues
\(b^D\bmod p\). For \(0\le i<d\), visit all rows with residue
\(-2^{32j_0(2i+1)}\bmod p\). Strike their columns
\[
             k=2j_0(2d-2i-1)\pmod {4j_0d}.
\]
The two exponents sum to a multiple of \(64j_0d\), and these d
positions cover every admissible j modulo \(2j_0d\). Matching this
residue is equivalent to divisibility. This makes one pass per
prime across the row groups together.

| Cutoff | Active primes in added band | Period iterations | Remaining |
|---:|---:|---:|---:|
| \(2^{18}\) | 244 | 141,284 | 11,522,635 |
| \(2^{20}\) | 600 | 1,835,248 | 10,346,672 |
| \(2^{22}\) | 2,255 | 26,193,917 | 9,336,649 |
| \(2^{23}\) | 2,784 | 76,929,438 | 8,924,763 |

Both implementations agreed on all 42,467,328 positions through
\(2^{18}\). Direct modular powers against every prime one modulo
64 through \(2^{23}\) agreed at 486 sampled positions. The native
loop and counts took 0.481 CPU seconds, excluding prime generation,
planning, compilation and independent checks.

For \(15\le g\le19\), even the first prime in the required
progression exceeds \(2^{23}\). Directly extending these 1,296
positions through \(2^{32}\) removed 134, 35, 15, 5 and 16 candidates
respectively. This gives **8,924,558** survivors. The last column
equals \(1+(2b^2)^{2^{23}}\), with 65 survivors already present in
the [two-channel population](grid_affine_word_fermat.md). The other
columns have \(v_2(n-1)\) indivisible by \(2^{23}\) and are disjoint
from it. The counts here concern the shift grid alone.

An independent check used a full period of \(2^{-32j}\bmod p\) for
each prime \(p=1\bmod64\) through \(2^{23}\). For each row it marked
equality to \(-b^D\), using a period of \((p-1)/64\) since two is a
square modulo p. It checked odd columns directly with 65,537. On all
1,296 deep positions it used direct modular powers at trial primes
\(p=1\bmod 2^{g+5}\) through \(2^{32}\). The two calculations agreed
on all 42,467,328 positions.

## Can one exponent screen the entire grid?

Let \(A=\operatorname{lcm}_b b\) and \(E=A^D2^{D/2-1}\). This is
the least common multiple of the surviving Proth exponents. Every
row remains represented, and the row \(h=17,\ u=7\) retains its last
column, giving the maximum two-part. With \(L=\operatorname{lcm}_i n_i\),
form \(Z=3^E\bmod L\). A prime at i necessarily divides
\[
                 \gcd(Z-(-1)^{E/E_i},L).
\]
Individual Proth tests certify any remaining possibilities. For
example, with \(D=4,\ s=2,\ b=56,40,176,928\), the common power is
one modulo \(39,337,985=5\cdot61\cdot101\cdot1277\), as the even
quotient predicts. Its own Proth residue is 33,099,341, proving
compositeness.

| Power plan | Binary squarings after initialization |
|---|---:|
| All separately | 3,017,214,328,237,876 |
| One common power per row | 27,723,859,342 |
| One common power across the whole grid | 9,194,624,134 |

The counts follow from interval logs of the small parameters. To
bound the modulus, in any one row write
\(n_j=1+b^D 2^{32j}\), \(1\le j\le m=2^{18}\). For any subset S,
\[
 \prod_{j\in S} n_j \ \mid\
 \operatorname{lcm}_{j\in S}n_j
 \prod_{i=1}^{m-1}(2^{32i}-1).
\]
For each prime power dividing r selected entries, use the differences
from its first occurrence. These give \(r-1\) distinct indices i
where the prime power divides \(2^{32i}-1\). Summing over the powers
of a fixed prime accounts for every valuation in the product beyond
its maximum. The loss per row is less than \(16m(m-1)\) bits.

Summing the row bounds yields at least 2,928,154,235,051,202 bits.
Even if the rows overlap as much as possible, the largest row needs
at least their average, **36,150,052,284,582 bits**. With a fixed-width
external write after every square at 320 GB/s, the one-power approach
takes over **4,114 device-years** in writes alone.

For any selection of H candidates and any partition into batches,
the sum of batch modulus widths is at least
\[
        H(332204005+1)/81-16m(m-1).
\]
The product of their moduli must cover the selected least common
multiple. Every batch using an exponent multiple of its members'
Proth exponents requires at least 332,204,005 binary squarings.
At \(H=5,620,572\) this gives **90.26 device-years or more** in
the same write model, or **7,311** for batches confined to rows.
These bounds assume complete dense states and the specified powers.
A compressed calculation or a different test would need a new analysis.

On reduced inputs, all 120 shared sign decisions agreed with
independent modular powers. Both primes passed. The table reports
median process time for five GMP powers per plan, excluding modulus
construction, gcds and any final individual proof.

| Candidates | Common modulus bits | Separate ms | Common ms |
|---:|---:|---:|---:|
| 8 | 437 | 0.004 | 0.008 |
| 16 | 1,730 | 0.037 | 0.141 |
| 32 | 6,837 | 0.205 | 3.015 |
| 64 | 27,596 | 1.495 | 45.340 |

## Two transforms and one extra bit

Use place values \(W_i=b^i2^{e_i}\), \(e_i=\lceil is/D\rceil\).
The radix is \(b2^{\delta_i}\) with \(\delta_i=e_{i+1}-e_i\).
Since \(W_D=-1\bmod n\), a product at indices i and j is wrapped
with a minus sign if \(i+j\ge D\), and weighted by
\(2^{e_i+e_j-e_{i+j}}\). In the [Goldilocks field](grid_gold_transform.hpp)
with prime P, the replay verifies
\(4882691093261110209^D=2\bmod P\). Call this root \(\rho\).
Let \(\psi=7^{(P-1)/(2D)}\). Weight digit i by
\(2^{e_i}(\psi\rho^{-s})^i\). One cyclic forward transform with
root \(\psi^2\), pointwise squares, an inverse and removal of the
weights give the desired coefficients modulo P.

Put \(M=b/2+3\) and \(g_i=De_i-is\). A digit has magnitude at
most \(2^{\delta_i}M\). The weight exponent is one exactly when
\(g_i+g_j\ge D\). Both radices can double only if \(g_i,g_j<s\),
so \(s\le D/2\) bounds the combined exponent by two. Hence the
coefficient magnitude is at most \(4DM^2<P\). Its parity follows
from the diagonal products alone. Only \(i=j\) with \(g_i<D/2\)
can contribute an odd term, and the two possible indices for a
given even output are combined by XOR. For residue r the matching
parity chooses between r and \(r-P\) exactly.

After multiplying by one or three, balance each digit, returning
the top carry with a minus sign at zero. A further pass on balanced
digits gives outgoing magnitude at most \(|c|/b^D+b/(b-1)\) for
incoming carry c. This decreases for \(|c|>3\). The last three units
fit at zero.

The replay checked 720 boundary and random squares and every one
of 40,174 steps across 136 complete smaller tests. FLINT confirmed
all four primes. At full size, \(b=1046528,\ s=D/2\), put
\(C=2b^2\) and repeat the pair \((b,b/2)\) to form V. The replay
verifies the entire result R of one update by the independent identity
\[
        (C-1)^2R=12(b+b^2)^2\bmod (C^{D/2}+1).
\]
Indeed \((C-1)V=-2(b+b^2)\bmod n\) and \(\gcd(C-1,n)=1\).
Signed carry equations verify the identity at every position.
**2,774,293 coefficients** required the parity correction. The
step took **1.50338 CPU seconds** on one core.

## What the odds assume

For a survivor use \(p_i=F/\log(n_i-1)\), with
\(F=\prod_{p\le2^{23}}(1-1/p)^{-1}=28.39506469\ldots\).
For the 1,091 survivors screened through \(2^{32}\), multiply F
by \(32/23\) using the Mertens approximation. This assumes generic
local density beyond screening. On the held-out band from
\(2^{18}\) to \(2^{23}\), **77.454%** survived versus **78.268%**
predicted. This checks one sieve interval. Correlations between
columns and prime density far beyond the sieve remain uncertain.

The column spacing gives a better forecast of **trial division**.
For each odd prime p let \(r=\gcd(D,p-1)\) and \(c=(p-1)/r\).
There are exactly r solutions in b modulo p to \(n_{b,k}=0\bmod p\)
if \(2^{16\cdot 2^g c}=(-1)^c\bmod p\), and zero otherwise.
Indeed, the image of the D-th power map has order c and kernel
size r. Raising \(2^{16\cdot 2^g c}\) to the odd part of k permutes
the r-th roots of unity and fixes both signs. Under a uniform,
independent row-residue model multiply \(1-r/p\) over the applicable
primes in the new band. Weight each g by its population at entry.

| Sieve extension | Generic survival | Spacing model | Observed |
|---|---:|---:|---:|
| \(2^{18}\) to \(2^{23}\) | 78.268% | 77.405% | 77.454% |
| \(2^{23}\) to \(2^{32}\), \(g\ge15\) | 71.875% | 83.965% | 84.182% |

The second generic rate uses \(23/32\). These comparisons measure
small divisors. The prime probabilities below still assume generic
density beyond the actual cutoff.

The model sums to 1.08151 expected primes. Assuming independent
hits gives \(1-\prod(1-p_i)=66.09\%\). Grant all the extra log
probability from the deeper screen and the highest ordinary rate
to each entry. Reaching 50% still requires at least **5,620,572**
entries in this model. One read and write of each 64-bit element
per complete transform at 320 GB/s gives at least 6.45 days of
transfers for an individual chain, permitting 56 tests in a year.
Giving every one the highest adjusted rate gives **0.0009592%**.
At that transfer cost the modeled half-chance target exceeds 99,266
device-years. Even a free initial \(3^{u^D}\) leaves over 50,132
device-years of tail squarings. These are bandwidth scenarios.
The only full-size timings here are CPU measurements of single steps.

Ranking all 8,924,558 survivors by decreasing modeled probability
sharpens the earlier lower bound. The first crossing is candidate
\((b,k)=(1034240,251554)\) at rank **5,692,519**. Summing
\(-\log(1-p_i)\) over all entries ranked strictly above it gives
0.69314708283. Including that candidate gives 0.69314720358,
crossing \(\log 2\). This gives **100,537 device-years** rounded to
the nearest year if every separate test costs only the shortest
transfer time. The crossing is precise within the model. Its
assumptions dominate the uncertainty in the actual search time.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_shifts.py --full
~~~
