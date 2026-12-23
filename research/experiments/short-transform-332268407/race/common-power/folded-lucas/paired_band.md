# One trial prime for two lists of 100-million-digit numbers

A shared sieve found **1,746,861 additional composites** in the two
archived lists. Each exclusion has a directly checkable proper divisor.
The first pass over the new range took 2.50 seconds on a low-priority
M4 CPU thread. Compiling, restoring the previous lists, reproducing two
archives, running the sieve twice and checking the results took 20.63 seconds.
[Results](paired_band.json) · [Sieve](paired_band.cpp) · [Verification](paired_band.py)

| List | After earlier exclusions | Additional composites | Left |
| --- | ---: | ---: | ---: |
| Riesel | 12,061,705 | 1,187,062 | 10,874,643 |
| Proth | 8,386,358 | 559,799 | 7,826,559 |
| Total | 20,448,063 | 1,746,861 | 18,701,202 |

Write \(m=332192808\), \(K=2^{30}+1\), \(A=5^{24}\).
For \(0\le i,j<2^{27}\) the two inputs are
\[
   R_i=(K+6i)2^m-1,\qquad P_j=1+A(1+6j)2^{m-56}.
\]
Only the previously eligible Proth multipliers enter the counts.
The [Riesel sieve](proof.md), [Proth pool](../pool.json),
[Proth factors](../aggregate-collision/result.json) and
[transferred factors](transfer.md) supply the starting lists.
The two signs give different residues modulo four, so the lists are disjoint.

## Sharing the expensive part

For each prime \(2^{27}<q<2^{30}\) compute \(x=2^{-m}\bmod q\) once.
The two possible indices are
\[
    i=(x-K)/6\bmod q,\qquad
    j=(-2^{56}x/A-1)/6\bmod q .
\]
All denominators are units. The least nonnegative representative is the
only possible index in each block because \(q>2^{27}\). Test it against
the corresponding original bitmap. Keep every factor, including multiple
divisors of a single candidate.

Let \(D=2^{32}\) and \(v=-q^{-1}\bmod D\). The Montgomery reduction
\[
   \mathrm{red}(t)=(t+(tv\bmod D)q)/D
\]
returns a representative of \(t/D\bmod q\) below \(2q\) for \(0\le t<Dq\).
Since \(4q<D\), even a square of the unreduced representative meets the
input bound. The sum in the numerator fits in 64 bits.
Start with \((1+(v\bmod128)q)/128\), representing \(2^{-7}\).
Squaring and reducing maps an inverse exponent \(e\) to \(2e+32\).
Each further bit therefore appends to \(e+32\), using one modular
halving for a set bit. The leading chunk of \(m+32\) is 39, leaving
23 bits. The code interleaves eight independent trial primes.

For the second list choose \(0\le h<125\) from a table indexed by
\(q\bmod125\) so that \(c=(2^{39}+hq)/125\) is integral.
Three Montgomery squarings and one reduced multiplication by \(x\)
give \(c^8 D^{-8}x=2^{56}x/5^{24}\bmod q\). Division by six uses a
similar small-integer correction.

## Checks and certificate

The range through \(2^{28}\) reproduced all 317,147 archived Proth
factor records and all 20,826 transferred Riesel records. The full pass
covered 46,796,475 primes with sum 27,928,069,733,973,863. A separate
[floor-quotient sieve](sieve.py) checked the count and sum. The second
pass used positive modular powers to check both computed roots for
**every** trial prime, including out-of-range and already eliminated
indices. The two passes emitted identical bytes.

| Factor length | Riesel records | Proth records |
| --- | ---: | ---: |
| 28 bits | 418,706 | 0 |
| 29 bits | 422,499 | 295,290 |
| 30 bits | 408,103 | 284,179 |

There are 1,828,777 factor records. The excess over distinct exclusions
is 62,246 for Riesel and 19,670 for Proth. A total of 14,317 trial primes
hit both lists. As examples, 134,217,781 divides \(R_{30723425}\) and
268,435,747 divides \(P_{73902696}\).

Each [record](paired_band.u32le) occupies eight bytes, two unsigned
little-endian 32-bit words. The first holds the index with bit 31 set
for Proth, the second holds \(q\). Records sort by \(q\), then family.
SHA-256 is `95a718ca8debc289c23b9e5b8c309d4d41a2fde912945477e53f654f8588238e`.
Calling `paired_band.screened_masks()` validates the digest, reconstructs
the two starting masks and checks both output hashes. A separate Python
replay checked all 1,828,777 divisibilities using the original formulas
and built-in modular powering, and checked the cleared bits.

## Effect on the search

Under the earlier independent rough-number model, the new Riesel
probability per candidate is \(e^\gamma 30/b\) with \(m+30\le b\le m+31\).
The number of distinct positions for 50% falls from 4,788,179 at the
complete 27-bit cutoff to **4,309,361**. The modeled chance of a prime
somewhere in this Riesel list is about 82.61%. Screening removes
composites and preserves every possible prime in the lists. The
Mersenne benchmark uses a different population. Each extra bit of trial
division increases the estimated density linearly while the number of
trial divisors grows roughly exponentially.

Replay the full two-pass comparison against the saved certificate with

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B paired_band.py
