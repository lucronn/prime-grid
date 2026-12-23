# Shared factors across the signed Prime Grid strip

The scan ruled out **809,077** of the 13,075,745 candidates that
passed the [29-bit screen](grid_sphere_bucket.md#actual-rational-cells).
All **12,266,668** remaining integers are pairwise coprime. More
strongly, each is coprime to every other label in the original
interval, including even indices and previously rejected labels.
The same run settled the parity of 56,957 known composites.

[Verified divisors](grid_sphere_cross.bin) · [Scan](grid_sphere_cross.cpp) · [Replay and candidate reader](grid_sphere_cross.py)

| \(j\bmod12\) | Possible primes | Known composites awaiting parity | Proven parity zero |
|---|---:|---:|---:|
| 3 | 3,065,069 | 214,522 | 28,355,831 |
| 5 | 3,068,719 | 213,725 | 28,352,978 |
| 9 | 3,066,036 | 214,149 | 28,355,237 |
| 11 | 3,066,844 | 214,182 | 28,354,396 |
| Total | 12,266,668 | 856,578 | 113,418,442 |

The two unresolved columns total **13,123,246**. Every recorded
divisor has valuation one and lies below \(2^{53}\), so the
[class-order bound](grid_sphere_order.md) proves that its label
contributes zero to the divisor-pair parity.

## Reducing the comparison to small differences

Use the [signed family](grid_translate_family.md)
\[
 T=2^{166096393},\quad Q=2^{55},\quad J=189812531,\quad
 n_j=QT^2-(1+Tj)^2,\qquad -J\le j\le J.
\]
Fix a surviving candidate j and any different integer i in the
interval. A shared prime p exceeds \(2^{29}>2J\). Thus
\(i\ne j\bmod p\). Both \(i+T^{-1}\) and \(j+T^{-1}\) square to
Q modulo p, so they are opposite. Consequently
\[
          p\mid 4Q-(j-i)^2=2^{57}-(j-i)^2.
\]
This covers all 85,487,547,114,640 pairs of former candidates by
visiting **379,625,062 differences**. The [earlier half-gap
identity](grid_sphere_mirror.md) uses \((j-i)/2\) for two odd indices.
Using the full gap also captures factors shared with even neighbors.

For each \(1\le v\le 2J\), strip powers of two from \(2^{57}-v^2\).
Writing \(v=2^h a\) for odd a, the remaining value is
\(2^{57-2h}-a^2\). This brings the square complements at odd
exponents 31 through 57 into one scan. Smaller exponents are below
the starting cutoff. If the value has a prime divisor above \(2^{29}\)
then its complementary factor is below \(2^{28}\). Divide out all
prime powers with base at most \(2^{28}\). This necessarily leaves
the desired prime if it exists. A remaining product of two smaller
primes is possible, so the verifier checks primality of every
factor that produces a record.

A prime p appears only at \(v\) and possibly \(p-v\) in the interval,
so use the smaller root. Calculate the two strike positions
\[
                 j=-T^{-1}\pm v/2\bmod p.
\]
Each has at most one representative in the interval. Test both
even if just one is eligible. For any prime divisor of a candidate
through \(4J=759250124\), the least absolute root of \(4Q\bmod p\)
is at most \(p/2\le2J\). Thus coverage is complete through 759,250,124,
plus selected primes above it. The larger divisors contributed
654,038 records across both masks.

## Example witnesses

Each witness below gives \(p\mid 2^{57}-v^2\) and the nonzero
remainder of \(n_j\bmod p^2\) divided by p. The remainder uses the
two powers of two evaluated modulo \(p^2\).

| j | Difference v | Prime p | \((n_j\bmod p^2)/p\) |
|---:|---:|---:|---:|
| 38,184,339 | 3 | 1,326,173,183 | 249,726,601 |
| −127,531,905 | 67,029,236 | 2,478,384,507,191 | 468,396,126,610 |
| −60,502,669 | 67,029,236 | 2,478,384,507,191 | 2,432,659,866,049 |
| −170,639,143 | 24,736,172 | 1,281,279,552,416,449 | 682,740,317,192,331 |

The first divisor also occurs at the even neighbor 38,184,336.
The middle pair has the largest common divisor found on two
prior candidates. The last witness illustrates a one-sided strike.
Its partner lies outside the interval.

## How much computation can be shared?

There are 894,123 verified pairs \((j,p)\), 866,034 distinct j and
885,080 distinct p. Exactly 9,043 primes occur twice. Of these,
7,887 connect two former candidates, 1,111 connect a candidate and
a pending composite, and 45 connect two pending composites.

The 7,887 common primes give the **entire** overlap among the
13,075,745 candidate integers. No pair can share two such primes
because their product would exceed \(2^{57}-(i-j)^2\). A prime
cannot occur at three indices by the quadratic congruence. Hence
the base-two log of the product of the former candidates exceeds
the log of their least common multiple by just 239,515.75 bits.
The [previous width bound](grid_record_linked.md#how-much-integer-arithmetic-can-overlap)
can therefore be sharpened to a fractional saving under
\(5.52\cdot10^{-11}\). After the new screen the least common
multiple equals the product, requiring over 509 decimal TB for a
single full-width integer. This limits batching via a shared
integer modulus.

The screen removed 6.1876% of the former candidates. Charging an
equal price per full test and zero for this screen would reduce
exhaustive work by a factor of 1.066. This comparison concerns
one finite list, and supplies no measured change to the Mersenne
discovery-time model. The [later Lucas sign screen](grid_sphere_orbitsigns.md)
removed another 23 candidates. The smallest group under the
[grid parity rules](grid_sphere_holdout.md) then contained 1,225,613 candidates.

## Reproduction and checks

The single-threaded scan took 12.70 CPU seconds, excluding compilation,
restoring the earlier masks and verification. It evaluated 260,006,853
modular centers. The [inverse-power ladder](proth_eta_band34.cpp)
starts at \(-2^{-16}\) modulo each odd residual. Each step maps
\(-2^s\) to \(-2^{2s-64+c}\) by a subtractive Montgomery square
and optional doubling, with c the next bit of
\(80\cdot 2^{21}-64-166096393\). Twenty-one steps give \(-T^{-1}\).

The checks compared 185,114 reduced differences against explicit
factorization and agreed on all 1,298 hits. A separate direct prime
sieve in \((2^{29},4J]\) exposed an initial wraparound error. For
odd v, the positive shift \((v+p)/2\) and the center can sum to
\(2p+j\) with \(-J\le j<0\). Reducing to \([0,p)\) before selecting
the signed representative recovered 563 trial records and 48
pending-composite records. The corrected trial list in the band
agreed exactly on 224,265 records at 222,307 indices. Its sorted
digest is checked by the replay. Every record over the full range
passed FLINT primality and direct powering checks, which took
5.16 CPU seconds in the Python verifier. Both output masks were
checked against their stored SHA-256 digests.

The binary records are a signed 32-bit j followed by an unsigned
64-bit prime in little-endian order without padding. The current
reader yields each residue and its sorted indices. The verification
pass also checks these arrays against a fresh reconstruction.

~~~python
from grid_sphere_cross import remaining_labels

for residue, labels in remaining_labels():
    print(residue, len(labels))
~~~

Run the full calculation below. Append --verify to check the saved
records against the reconstructed masks, or --controls for just the
reduced arithmetic checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_cross.py
~~~
