# Sharing divisor checks between two prime diagonals

On the first [doubled-grid calculation](grid_scalar_double.md), archived
records and a shared sieve reduced the number of unresolved inputs from
286,169 to **254,672**. This removes 11.01% of the inputs. The requested
parity bit is still unknown.

The [direction search](grid_section_angles.md) used this mask to
compute a partial contribution for all 297 probe and follow-up
positions. It also explains why the 21 directions that reconstruct
the two visible tracks miss the eligible labels at prize size.

[Overlap image](<../../../../../figures/Matching diagonals in Prime Grid.png>) ·
[Interactive viewer](<../../../../../../Explore Prime Grid.html>) ·
[Replay](grid_joint_diagonals.py) · [Native sieve](proth_eta_band34.cpp) ·
[First-read divisors](grid_joint_diagonals.u64le) · [Full exclusion mask](grid_joint_diagonals.bits.z)

## The strongest overlap

In the upper half of the viewer use zero-based coordinates. Start
at (32,766, 16,382) for the first line and (16,381, 16,381) for the
second. At each step move three pixels up and three left.
For \(0\le t<5461\) the diagonals give
\[
 E(t)=1+2^{14}(6t+1),\qquad O(t)=1+2^{15}(3t+2).
\]
The viewer's `numberAt` function gave these values at all 10,922 positions
and the reflected values agreed. Its `primeProgression` function and FLINT
found 841 and 829 primes respectively. The reflected half repeats each
value, so each pair enters the score once.

For each shift \(d=-500,\ldots,500\) count prime pairs
\(E(t),O(t+d)\) where both indices are in range. The largest count
was **209** at \(d=-298\). Shifts 192 and 227 came next with 197
and 194. All eight highest scores shared the following pattern.
\[
 O(t+d)-E(t)=3\cdot2^{14}(2d+1),\qquad 35\mid 2d+1.
\]
At the winner \(2d+1=-595=-5\cdot7\cdot17\). Divisibility by each
of 5, 7 and 17 aligns exactly on both tracks. For example, \(E(368)\)
and \(O(70)\) are primes 36,192,257 and 6,946,817. The magnified strip
starts at the earliest maximum over windows of 66 paired positions.

Keep the shift fixed on two extensions beyond the image. Each reference
matches the two observed prime counts within consecutive blocks of 256
pairs. With \(x,y\) primes on the two sides of \(s>0\) eligible pairs,
the random-overlap mean is \(xy/s\). A screened pair must avoid primes
through 251 on both sides. No qualifying primes are lost at this cutoff.

| Starting \(t\) on each line | Pairs | Prime pairs | Raw mean | Screened pairs | Screened mean | Screened SD |
|---:|---:|---:|---:|---:|---:|---:|
| 0, original | 5,163 | 209 | 119.08 | 710 | 201.76 | 6.51 |
| 5,461 | 5,163 | 174 | 107.03 | 720 | 165.58 | 6.62 |
| 10,922 | 32,470 | 991 | 638.57 | 4,433 | 981.15 | 16.34 |

The 24,278-pair slice starting at \(t=18,256\) lies inside the final
row. It gave 724 pairs versus a screened mean of 723.81. The two
extensions show no clear predictive improvement after accounting for
small factors. The exact translations are useful for finding divisors.

## One computation for both tracks

Set \(m=332192807\), \(N_u=1+2^{m-1}(3u+1)\), \(0\le u<2^{27}\).
The two tracks are now \(N_{2t}\) and \(N_{2t+1}\), with \(t<2^{26}\).
For any prime \(q>3\), compute the position on the odd track
\[
 r_O=(-2^{-m}-2)/3\bmod q,\qquad r_E=r_O+(q+1)/2\bmod q.
\]
Indeed the tracks differ by half a step. The expensive power is shared.
For the 10,922 viewer values, two separate roots and the translated
root each recovered all 1,670 primes exactly. With 12 alternating runs
on a single thread the Python sieve took 2.365 and 1.744 median CPU ms
respectively, about 1.36 times faster for this part on these small inputs.

The native pass takes \(2^{28}<q\le2^{34}\), so at most one label fits.
It obtains \(h=-2^{-m}\bmod q\) using the existing Montgomery squarings.
Double \(h\) modulo \(q\). Of that residue and its translate by \(q\),
keep a value \(k<3\cdot2^{27}\) with \(k=1\bmod3\). The label is
\(u=(k-1)/3\). A third lift already exceeds the interval.

For example \(q=539072461\) gives \(r_O=270544883\), far beyond
the last index of the old track. Its translate \(r_E=1008653\)
rules out label **2,017,306**. That number has four separate witnesses
in this pass, 539,072,461, 2,271,037,117, 7,461,492,161 and 12,531,932,069.
Each can be checked by computing \(1+(3u+1)2^{m-1}\) modulo the divisor.

## What was eliminated

The scan visited 748,308,268 primes with sum 6,398,846,442,336,540,382.
An independent sieve of distinct floor quotients reproduced both totals.
The two native passes took 23.30 and 21.32 seconds at low priority on
one CPU thread, excluding setup and independent verification.

Of 12,777,167 possible parity inputs after the 28-bit screen, the pass
found 2,480,702 prime-divisor records on **2,254,006 distinct labels**.
The eligible subset went from 11,650,396 to 9,595,470. These counts
include previously known results on the odd track. The following table
deduplicates the records for the first read.

| First read | Remaining terms | Additional terms resolved |
|---|---:|---:|
| 28-bit screen | 309,023 | |
| Earlier odd-track checks | 286,169 | 22,854 |
| [Archive transfer](grid_joint_witness.md) | 285,564 | 605 |
| Joint pass | 254,672 | 30,892 |

The final pass supplied 33,920 new records in this read. They eliminate
28,717 even and 2,175 odd labels, including 26,208 ordinary trial
survivors. The other 4,684 were already known composite through a
small square factor. Their contribution to the parity had remained open.

The replay checked each prime with FLINT and independently powered
modulo \(q^2\) to verify \(q\parallel N_u\). The input bit is
\(\tau(N_u)/2\bmod 2\), which equals \(\tau(N_u/q)\bmod2\) here.
It can be one only when \(N_u/q\) is a square. This forces
\(q=17\bmod24\). In all 311,104 such records a prime at most 89
witnessed that \(qN_u\) is a nonsquare. The 4,304 such first-read
records needed primes only through 53.

Applying the [square cancellation](grid_joint_witness.md) separately
to the reduced set changes the requested coefficient. It removes
22,534 more terms with 266 extra squarefree substitutions, leaving
232,138 terms in that variant. The original decoder uses the 254,672
count. Neither computation supplies the exact first answer. The
[tree cancellations](grid_joint_tree.md) and [modular form](grid_joint_form.md)
also leave the cost of finding that answer open. A proposed prime
requires the exact base-three Proth check and independent verification.

## Reusing the results

`first_labels()` returns the sorted unresolved labels and the original
ordinary trial mask. The first-read file stores little-endian 64-bit
words \(2^{27}q+u\) sorted by \(q\). `exclusion_bits()` returns the
verified packed mask of 2,254,006 exclusions. A one at bit \(u\bmod8\)
of byte \(\lfloor u/8\rfloor\) marks an exclusion. Clear these bits
in a copy of either original 28-bit mask to reuse the pass. The
conditional probability calculation in the earlier work uses its
original inputs.

The default replay uses the saved records. Add `--full` to rerun
the entire sieve and verify every factor. The standard 30-to-31-bit
mode of the modified native loop also reproduced all 178,659 archived
pairs byte for byte.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_joint_diagonals.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_joint_picture.py
~~~
