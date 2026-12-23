# Halving the unresolved list with a shared factor calculation

A sieve through \(Z=2^{22}\) eliminated **12,078,699 additional
candidates** from the [earlier list](proth_divisor_recurrence.md).
This leaves 11,592,535 unresolved among the 67,108,864
[subset products](proth_divisor_order.md). All 55,516,329 exclusions
have proper divisors. Two implementations agreed on every bit of the
8 MiB mask and all 116,952,624 trial incidences in aggregate.

The first complete run took 14.84 seconds on the Mac, including
compilation, the independent run, archive checks and probability
calculations. A second took 14.15 seconds. The native programs ran
sequentially, each on one low-priority core. The [saved mask](proth_divisor_band.bits)
uses the low bit first in each byte, with a one at each survivor index.
[Driver](proth_divisor_band.py) · [Primary sieve](proth_divisor_band.cpp)
· [Independent checker](proth_divisor_band_check.cpp)

## Matching the two halves

Let \(B=2^{332192816}\) and \(n_j=1+B h_j\), with \(h_j\) the product
of the specified primes selected by the 26 label bits. Split the
bits in half and write \(h_j=ab\). For a fixed trial prime \(r\)
let \(H\) be the product of all 13 possible factors on the right.
Every multiplier prime exceeds the trial range, so
\[
             r\mid n_j\quad\Longleftrightarrow\quad
             -B H a\equiv H/b\pmod r .
\]
The right side runs over exactly the same subset products in
complemented index order. This version of the [earlier two-list
method](proth_divisor_recurrence.md) uses forward products on both
sides, avoiding inversions. Two lists of 8,192 residues cover all
67,108,864 inputs for a trial prime.

The first implementation doubles each list by multiplying by one
fixed \(a\bmod r\). For \(0\le x<r\), the estimate
\[
 q=\left\lfloor x\lfloor 2^{32}a/r\rfloor /2^{32}\right\rfloor
\]
underestimates \(\lfloor xa/r\rfloor\) by at most one.
Thus \(xa-qr\in[0,2r)\) can be obtained from the low 32 bits followed
by one conditional subtraction. Index one list by its low 16 bits and
check the full residue on every chain match.

The checker rebuilds the multiplier list from its CRT offsets. It
uses 12 alternating bits against the remaining 14, Montgomery products
and a counting sort with a six-bit secondary filter. Each implementation
checks the complete residue before marking a label.

| Inclusive trial cutoff | Primes from 13 | Factor incidences | Remaining after trials |
|---:|---:|---:|---:|
| 1,619 | 251 | 68,650,068 | 23,816,454 |
| 65,536 | 6,537 | 95,591,577 | 15,941,724 |
| 1,048,576 | 82,020 | 110,553,695 | 12,752,481 |
| 4,194,304 | 295,942 | 116,952,624 | 11,592,545 |

The original wheel covers primes through 11. The driver also verifies
the previous order-factor archive by SHA-256 and reapplies all
145,220 records. Only ten additional labels remain to clear after the
new trials. Direct substitution verifies the larger factors at each
of those positions. The merged bitmap has SHA-256

    32c47224b2df5a62e4268e96b1a120d2366dbb0699b86e43a5fec20f82a46984

## Probability bounds with shared residues

The numbers are fixed. The following probabilities concern an
explicit model for their unknown divisors. A uniform-prime-density
estimate using the largest bit length, adjusted for the primes already
tried, is
\[
 p=\left((m+3225)\log 2\prod_{r\in T}(1-1/r)\right)^{-1}
     \simeq 1.17957163275\cdot 10^{-7}.
\]
Here \(T\) contains all primes through \(Z\) and 76 other trial primes
from the order archive. Use the rounded model rate
\(\rho=11795716/10^{14}\) throughout. No independence of candidate
primality is assumed.

At each further prime \(r\) outside \(T\), the multiplier primes
and the common encoding prime \(q=134217773\), choose a uniform
nonzero residue of \(B\), independently across primes and shared
by all labels. Use a finite set with one-label survival probability
at least \(\rho\), then thin surviving labels independently to
marginal \(\rho\). This is a model assumption, including the use
of that rate for any selected subset of the mask.

For \(k\) distinct labels, put \(x=r-1\) and let \(\nu\) be the
number of distinct multipliers modulo \(r\). Their joint survival
relative to the product of marginals at that prime is
\[
                    \frac{1-\nu/x}{(1-1/x)^k}.
\]
Replacing \(\nu\) by \(k\) gives a lower bound. The second-order
union bound gives \((1-1/x)^k\le 1-k/x+\binom{k}{2}/x^2\).
The ratio thus exceeds or equals \(1-\binom{k}{2}/[x(x-k)]\).
Summing these losses over all integers \(x\ge Z\) costs at most
\(\binom{k}{2}/(Z-k-1)\).

For the upper bound, the log ratio is at most
\((k-\nu)/(x-k)\), by \((1-1/x)^k\ge1-k/x\). The numerator is
bounded by the number of pairs coinciding at \(r\). For each pair,
the difference is a nonzero multiple of \(2310q\) of magnitude
below \(2^{3225}\). Since \(2310q Z^{145}>2^{3225}\), at most
144 further primes can divide that difference. Exponentiate the
log bound using \(\exp(t)\le1/(1-t)\) for \(0\le t<1\).
The resulting joint probability for every specified \(k\)-set through
\(k=12\) lies between
\[
 l_k=\rho^k\left(1-\frac{\binom k2}{Z-k-1}\right),\qquad
 u_k=\frac{\rho^k}{1-144\binom k2/(Z-k)}.
\]

For \(n\) labels and \(X\) hits these bounds times \(\binom nk\)
enclose \(E\binom Xk\). For exactly \(j\) hits use the alternating
sum of \((-1)^{k-j}\binom kj E\binom Xk\) starting at \(k=j\).
For each prescribed \(j\)-set of hits this is inclusion-exclusion
on additional hits. Ending at odd \(k-j\) gives a lower bound and
even gives an upper bound. The driver uses rational arithmetic.
The intervals below round outward.

| Selected labels | At least one hit | One or two hits |
|---:|---:|---:|
| 6,000,000 | 50.723–50.726% | 47.210–47.220% |
| 6,700,000 | 54.628–54.631% | 50.018–50.033% |
| 11,592,535 | 74.516–74.530% | 58.602–58.706% |

A [decoder using the size of the terms](proth_divisor_peak.md)
raises the modeled lower bound on locating one prime to 50.139%
on the six-million-label prefix if the exact sum is available.

## How much time this saves

The unresolved population shrank by 51.03%, a factor of 2.042.
At the prior estimate of 2,256,001 seconds per full test, independent
indicators with the new marginal require 5,876,262 tests for 50%
discovery odds, about 420,372 T4 GPU-years. Using the earlier
Proth rate in the same calculation gives 863,320. Both estimates
use an assumed per-test cost. The separate Mersenne baseline is
110,663 T4 GPU-years.

Under the density model, the gain from trial division grows roughly
as the logarithm of its cutoff. Raising the cutoff from \(2^{22}\)
to \(2^{44}\) would only buy another factor near two and would
greatly increase the number of trial primes. The main open expense
is the [calculation on the remaining labels](proth_divisor_derivative.md).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_band.py
