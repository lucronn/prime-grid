# Can a recurrence skip the continued fractions?

The two [cycle parities](proth_diffusion_cycles.md) at each of the
last three scales can coincide while the next prime bit differs.
On 32,768 small numbers from 128 candidate multipliers, an exact
shared linear update over the binary field requires dimension at
least 254. For a method required to work at **every later scale**,
published primes give much larger lower bounds. These constraints
apply to fixed updates. They leave open a calculation that uses
the actual scale in its arithmetic. [Replay](proth_diffusion_transfer.py)

## Failure of a short history

At the first eligible multiplier, 29, set \(J=2^r\) and
\(n=1+29\cdot2^{2r+3}\). Use a bit for the parity of primitive
marks in each of the two viable classes, in order of odd values
3 and 7 modulo eight. The XOR of these bits is the prime indicator.
The replay evaluated both cycles and compared to direct circles
for \(3\le r\le14\).

| Three input levels | Three successive pairs | Next pair | Next prime bit |
| --- | --- | --- | ---: |
| 5, 6, 7 | 00, 00, 11 | 00 | 0 |
| 9, 10, 11 | 00, 00, 11 | 10 | 1 |

This rules out a single deterministic function of three consecutive
pairs for the next prime bit.

## A finite common recurrence

Take the first 128 odd positions from the [current list](proth_diffusion_walk.md),
ending at \(t=3379\). Set \(k=2+3t\) and for \(0\le i<256\) use
\(r=8+i,\ n=1+k2^{19+2i}\). All numbers are distinct since the
odd multiplier fixes the power of two in \(n-1\). Each satisfies
\(k<2^{19}\) and \(n=17\bmod24\). Trial division through 1,024
rejects composites. For the rest the congruence
\(3^{(n-1)/2}=-1\bmod n\) is necessary by reciprocity and sufficient
by Proth's theorem. FLINT checked all successes and a subset of
failures. The 128 rows contain 979 ones. The SHA-256 of their
little-endian 32-byte encodings in order is
21b98c2b988640c5f4d32081002213ab8f1c41322e5df76ab18b07ba9ebeee69.

For each width take all overlapping windows in each row and compute
their rank over \(\mathbf F_2\). These are arithmetic identities on
an exhaustive rectangle. The small exponents provide no primality
labels for the much larger target exponent.

| Width | First row alone | All rows |
| ---: | ---: | ---: |
| 16 | 16 | 16 |
| 32 | 32 | 32 |
| 64 | 64 | 64 |
| 128 | 128 | 128 |
| 192 | 65 | 192 |
| 224 | 33 | 224 |
| 254 | 3 | 253 |

Suppose a single matrix \(M\) of dimension \(b\) gives the answers
\(u_t^\mathsf T M^i v_t\), with arbitrary vectors depending on
the label. Cayley–Hamilton gives a common monic recurrence of
order \(b\). For \(b\le253\), multiplying its polynomial by
\(X^{253-b}\) would give an annihilator on the width-254 rows with
last coefficient 1. In fact the only nonzero annihilator has its
sole bit at index 205. It comes from three consecutive empty columns.
At one more shift the same relation fails at positions 245 and 661.
Thus \(b\ge254\). The first label alone requires \(b\ge128\) by
the width-128 test. Bit elimination and a separate FLINT matrix
calculation confirmed both ranks.

## Exact updates for unbounded scales

Fix one \(k\) and require the exact prime bit for every \(r\ge r_0\).
No eventually periodic part of this sequence can contain a prime.
If \(p=1+k2^{2r+3}\) were a prime in a periodic part with period
\(s\), the later index \(r+s(p-1)\) would have the same bit.
Its candidate is a larger multiple of \(p\) by Fermat's little
theorem. In particular a reversible finite-state update that reads
only the state cannot work from a level with any future prime.

For a fixed linear state map over a finite field, its images stabilize
by step \(b\) in dimension \(b\). The update is a bijection thereafter,
so even an arbitrary fixed readout must be periodic. A known prime
at \(r_*\) requires \(b\ge r_*-r_0+1\). The same argument bounds
the **number of states** for arbitrary deterministic updates.

Taking \(r_0=8\), the published records below give these lower bounds.
The first two multipliers are positions 9 and 63 in the current
selection. The last multiplier belongs to the broader progression.
These are published primality results used as input.

| \(k\) | Published exponent | \(r_*\) | Required dimension | Source |
| ---: | ---: | ---: | ---: | --- |
| 29 | 1,574,753 | 787,375 | 787,368 | [PrimeGrid PPS](https://www.primegrid.com/primes/primes.php?project=PPS&search=%4029%2A) |
| 191 | 5,531,015 | 2,765,506 | 2,765,499 | [PrimeGrid PPS](https://www.primegrid.com/primes/primes.php?project=PPS&search=%40191%2A) |
| 10,223 | 31,172,165 | 15,586,081 | 15,586,074 | [PrimeGrid announcement](https://www.primegrid.com/download/SOB-31172165.pdf) |

For all target multipliers the Proth size inequality holds from
\(r_0=13\) onward. A prime at \(r=166096402\) would therefore
need dimension at least 166,096,390 for an infinite exact linear
update starting there. This is conditional on that prime existing.
It gives no lower bound of that size for a single prescribed scale,
a finite prefix, or an update with fresh exponent-dependent input.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_transfer.py
~~~

One low-priority Apple M4 thread used 3.207 CPU seconds in the
script and 4.16 seconds elapsed, with 113,754,112 bytes maximum
resident size. The experiment used zero Colab and GPU time.
