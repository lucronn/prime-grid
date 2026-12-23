# Two small sums per occupied residue class

## Protocol · 2026-12-19

After the [short-interval test](prime_scalar_intervals.md), try
grouping far-apart coordinates on the same accepted draws. Use the
[double guard](prime_scalar_bands.md) with either assignment, the
uniform step-seven progression and one shared slope. Retain every
proper pair, once, oriented as \(n=1\bmod4,\ v=3\bmod4\).
Bin by \(n\bmod R,\ R=2^{128}\). Ask if the two ordinary sums
\[
                  C=\sum 1,\qquad D=\sum i \pmod{2^{21}}
\]
on each bin suffice to recover both field values. Also test an
implementation of \(D\) as the sum of a function of \(n\) and a
function of \(v\) separately. Use the high 21 bits of the inverse
residue \(A/n\bmod 2^{w+21}\), where \(w=v_2(s)\), and the same
bits of \(v\). Check the carry and the sign. Include the missing
trivial pairs in the final ordinary word.

For the odds calculation require a proved upper bound on the
chance of any two distinct slots in a read colliding, integrating
over the actual slope and conditioning on guard acceptance. Allow
all repetitions of one slot. Account separately for equal smaller
coordinates. Require loss under \(10^{-5}\) per read. Bound the
mean number of proper pairs through the full moving cutoff and
charge a deterministic cap on emitted records over each schedule.
Use the cap which spends .012 of discovery probability by Markov.
Reject the decoding budget if it leaves no time for constructing
the summaries at either proof price. A practical method must also
price how the nonempty bins and their two sums are obtained.

### Replay plan

* Reuse the small \(l=3,7,15\) panel of the interval test. For
  \(b=1,\ldots,12\) group by \(n\bmod 2^b\). Compare every
  slot parity and both primitive evaluations with the independent
  positive odd norm enumeration. Drop even counts. For odd counts
  take \(D/C\) modulo \(2^t\), \(t=\log_2(l+1)\). Check invalid
  indices explicitly. Test the wrong sign, using only parity
  instead of the count, and omitting the reflected class.
* In addition use \(s\) a multiple of 96 with exact valuations
  \(w=5,8,12,21,64,128,180\) and \(A=-1\bmod 2^{w-1}\).
  On synthetic arithmetic inputs test the separable sum with the
  physical width 21 for slots \(0,1,2,2^{20},l-1\), and the odd
  first coordinates \(5,9,13,17,21,25,29,33\). Choose the free
  multiple in \(A\) to make each positive product exact. Check
  the low-residue mirror only when the trailing ones suffice.
  Test first-hit and repeated-period estimates on a small grid of
  residue widths 4 through 12 with both coordinate orientations.
* Benchmark a C decoder on synthetic summaries with the real
  21-bit payload. Generate the input and reference bitset ahead
  of timing. Test only odd counts first, then mixed parities,
  in blocks of \(2^{18}\) records. Check every selected position
  by the complete resulting bitset and exercise the invalid tag.
  Measure five passes per case on one low-priority M4 thread.
  For projections charge the slower median plus eight bytes at
  320 GB/s and compare to 2, 4 and 8 ns arithmetic per record.
  Include a separate time allowance for the final bitmap scan.
  Keep the source acquisition, grouping and setup in the remaining
  budget. No target acquisition or prime label tests.

Also check residence widths 95, 96, 100 and 112 analytically alongside
128. Use the independent prime-researcher suggestion to estimate the
first inverse-class term by splitting \(uv+1=qR\), bounding
\(\tau(qR-1)\) up to the split and using a decreasing integral
above it. Use \(2^{28}\) for 95–100 and \(2^{40}\) for 112–128.
Apply an odd-wheel upper sieve to each repeated progression. Report
the effect of charging the cap separately from the collision loss.
For the actual measured medians round the larger one up to 1.313 ns.
Reserve 60 seconds per read for clearing, complementing and scanning
the final 256 KiB bitmap. Compare the calculated caps to the same
projection with dense traversal.

### Follow-up controls after the first two runs

The first run stopped because a negative control did not fail.
The repeat showed no parity-only error among the clean small rows.
Use the planted count three at slot one in a length-seven row as
a separate control, and look for a genuine odd repetition at a
nonzero slot on the small progression \(s=96\cdot5,\ l=3,\)
\(A=31+96a,\ 0\le a<1000\), for widths 1 through 5. This extra
panel tests the count only and allows \(A\ge s\).

The synthetic high-word test then exposed a missing hypothesis.
Replacing \(n\) by \(A/v\bmod 2^t\) requires \(w\ge t\).
Keep the original formula as an adverse control at \(w<21\).
For each short stride also check the unconditional formula with the
actual \(n\) as multiplier and the separable formula with a payload
of only \(w\) bits. Require full agreement for every \(w\ge21\).

## A sparse output with separable weights

Let \(t=21,\ l=2^t-1,\ w=v_2(s)\ge111070072,\ k=H/2\).
On the [actual row](prime_scalar_bands.md), use one term for each
proper pair \(nv=A+is,\ n=1\bmod4,\ v=3\bmod4\). Both coordinates
are below \(s\), and the [strict ordinary cut](prime_scalar_boundary.md)
counts every such pair once. The trivial pair adds one at each
slot. Its total at either primitive field phase is zero.

**One short word from each side.** Write \(z=s/2^w\), odd, and
\([x]_j=x\bmod2^j\) with the least nonnegative representative.
Set \(B(x)=\lfloor[x]_{w+t}/2^w\rfloor\). For a legal pair,
\[
 v=A/n+2^w i z/n\bmod2^{w+t}.
\]
The two sides being compared, \(v\) and \(A/n\), have identical
low \(w\) bits. There is no borrow into the high-word subtraction.
Since \(w\ge t\), also \(A/v=n\bmod 2^t\). Consequently
\[
 \boxed{i=-z^{-1}n B(A/n)+z^{-1}[A/v]_t B(v)\bmod 2^t.}
\]
Inverses in these expressions are at the indicated power of two.
The first term is a function of \(n\), the second a function of
\(v\). Computing the first weight individually still requires a
very long residue. The formula supplies a sum to target collectively.

For a bin containing one slot \(i\) with any multiplicity, the
two moments modulo \(2^t\) give \(D=iC\). An even count contributes
zero to the ordinary parity. Otherwise \(D/C\) in this ring recovers
the slot exactly. Toggle that bit, starting with all \(l\) bits one.
The two roots or any other desired mask can then be read from a
256 KiB bitmap. A returned index \(l\) signals an invalid summary.
In the probability estimate charge every mixed bin as failure even
if it happens to give the right answer. No collision assumption
is used to assert primality or to exclude a candidate with certainty.

## Uniform control of overlaps across slots

Use \(R=2^b,\ 95\le b\le128\), so \(A+is=-1\bmod R\).
For the smaller coordinate \(u\) of a proper pair, the bin key is
\(u\bmod R\) when \(u=1\bmod4\), otherwise \(-1/u\bmod R\).
This map is one-to-one on each of the two classes modulo \(R\).
The following calculation uses only \(u\le U=2^k\). It covers
the full moving cutoff, without treating different prime flags
as independent.

For two different slots \(i,j\) and fixed smaller coordinates
\(u,v\) coprime to \(m\), put \(x=a+i\Delta\).
In an interval of length at most \(K+lJ\), the first slot fixes
one residue of \(x\bmod u\). At fixed \(x\) the second slot fixes
one residue of the step-seven slope index modulo \(v\), since
\(7m(j-i)\) is a unit there. This works even if \(u,v\) share
primes. Ignoring the remaining endpoints can only enlarge the count.
For a random slope followed by an accepted anchor the joint
probability is bounded by
\[
 \frac{((K+lJ)/u+1)((J/8)/v+1)}{.803 K(J/8)}
 <\frac{1.25}{uv}.
\]
The acceptance bound is uniform at every slope. Across several
reads with this same slope use a union bound.

If the smaller coordinate is repeated across slots, then it divides
both \(A,s\), since all its prime factors exceed \(l+1\). Charge
this once, summing instead over a common prime through \(U\).
The same progression estimate and
[prime-count bound](prime_cache_edges.md) give at most
\[
 1.25\sum_{p>l+1}p^{-2}
 \le\frac{1.25\cdot 2\cdot1.25506}{2^{21}\log(2^{21})}
 <1.03\cdot10^{-7}.
\]
For the infinite sum the progression argument is used only up to
\(U\), then its numerical upper bound is extended.

For distinct smaller coordinates sort them as \(u<v\). The ordered
slot pair accounts for both assignments. A collision requires
\(v=u\bmod R\) or \(uv=-1\bmod R\). Bound the sum of \(1/(uv)\)
on these two progressions before multiplying by \(1.25l^2\).

### First member of the opposite class

For the least \(v>u\) with \(uv+1=jR\), split at \(j=D_0\).
For \(j\le D_0\) there are at most \(\tau(jR-1)/2\) such pairs
per \(j\). The elementary bound \(\tau(x)\le9x^{1/4}\) follows by
maximizing each \((e+1)^4/p^e\). Only primes below 16 can increase
the product and the product of their maxima is below \(9^4\).
For \(j>D_0\), each \(u\) contributes at most
\(\min(1/(RD_0),1/u^2)\). Summing by decreasing integrals gives
the combined bound
\[
          \frac{18D_0^{1/4}}{(R-1)^{3/4}}+\frac{2}{\sqrt{RD_0}} .
\]
Here \(D_0=2^{28}\) for the three smallest tested widths and
\(2^{40}\) otherwise.

### All subsequent members of both progressions

Write \(\rho=\varphi(m)/m<.03458,\ L=\log U,\ C_0=20000\).
Use the [full census](prime_shared_inverse.md) for the directed
upper bound. For a starting value \(v_0\ge u\), count
\(v_0+jR\) with \(1\le j\le y\) coprime to the odd wheel.
At every odd wheel prime omit one class. Their reciprocal sum
is below \(-\log(2\rho)<3\). Bonferroni through order 16 gives
an upper bound \(\delta y+\min(y,E)\), where
\(\delta=2\rho+3^{17}/17!<.06917,\ E=2^{352}\). Indeed the
number of rounded terms is at most \((1+\omega(m))^{16}<E\).
Partial summation bounds the sum of reciprocals through \(U\) by
\((\delta\log(U/u)+246)/R\) using \(1+\log E<246\).
Use \(v_0=u\) for the equal-residue progression and the least
opposite-class solution above \(u\) otherwise.

The [harmonic estimate](prime_scalar_output.md) applies also to
\(m\) alone, with the same \(C_0\). Integrating the bound
\(H_m(x)\le \rho(x+C_0)\) over \(0\le x\le L\) to account for
\(\log(U/u)\), the two tails cost at most
\[
       \frac{\rho}{R}\left(492(L+C_0)+
                   \delta(L^2+2C_0L)\right).
\]
These finite inequalities incorporate the independent prime-researcher
review of the mixed first term and the odd-wheel refinement.

## Collision and time estimates

The [directed calculation](prime_scalar_bins.py) charges the equal
coordinate event and all distinct-coordinate risks. The probability
columns subtract the collision union bound and .012 for a record
limit from the [reversed assignment](prime_scalar_bands.md).
All discovery estimates require Dirichlet GRH, zero prior exclusions,
the inherited .002002 execution loss and timely acquisition.

| Key bits | Mixed-bin probability upper per read | Four singleton reads, floor | Three pair reads, floor |
| ---: | ---: | ---: | ---: |
| 95 | .004405953 | .48815687 | .49413293 |
| 96 | .002204153 | .49696406 | .50073833 |
| 100 | .000138471 | .50522679 | .50693537 |
| 112 | .000000142 | .50578011 | .50735036 |
| 128 | .000000103 | .50578026 | .50735048 |

At each fixed slope a low hit at a specified wheel unit \(u\)
costs at most \((1/u+1/K)/.803\) in expected count per slot.
The mean number of proper pairs per accepted read is at most
\[
 \frac{l}{.803}\big(\rho(L+C_0)+2^{-400}\big)
 <10,395,626,446,606 .
\]
Every occupied bin requires at least one such pair. Cap the entire
four-read schedule at 3,465,208,815,535,096 output records or
the three-read schedule at 2,598,906,611,651,322. Markov's inequality
costs at most .012 in each case, even with the shared slope. This
permits one emission per occupied class, with no identifier if
the two sums have been completed together. Splitting classes into
several streams needs a new accounting of output counts or a bound
by the same number of pairs. The emitter must finish each subtotal
before sending its two 32-bit words.

The [M4 decoder](prime_scalar_bins.c) used three inverse refinements
from the odd count and toggled a bitmap. Median arithmetic cost
on 262,144 synthetic inputs was 1.293182 ns for all odd counts
and 1.312256 ns for mixed parities (131,079 odd). Five passes
per case, identical output to independent slot bitsets every time,
including the separate invalid-index test. This is a cache-resident
kernel measurement. Add .025 ns for eight bytes at 320 GB/s,
plus 60 seconds per read for bitmap handling. The inherited
16,096,586–17,645,511 seconds already reserve setup, proof and replay.

| Arithmetic ns per record | Four reads, decoder seconds ceil | Four reads, remaining seconds | Three reads, decoder seconds ceil | Three reads, remaining seconds |
| ---: | ---: | ---: | ---: | ---: |
| 1.313 | 4,636,690 | 11,459,896–13,008,821 | 3,477,518 | 12,619,068–14,167,993 |
| 2 | 7,017,288 | 9,079,298–10,628,223 | 5,262,966 | 10,833,620–12,382,545 |
| 4 | 13,947,706 | 2,148,880–3,697,805 | 10,460,780 | 5,635,806–7,184,731 |
| 8 | 27,808,541 | over budget | 20,856,406 | over budget |

The remaining time must cover acquisition, all grouping and sorting,
any additional setup or CRT costs, retries, validation and memory.
There are \(2^{126}\) possible 128-bit keys of the correct orientation.
Even one bit per possible key exceeds the deadline. The unresolved
step is producing the sparse summaries without enumerating either
all keys or long individual coordinates. No measured end-to-end
speedup follows from the decoder.

## Arithmetic controls and reproduction

Across 1,932 reduced row-width cases, all 944 without mixed slots
agreed with the independent norm bitmap, including 26 with repeated
contributions. Of 988 mixed cases, 984 had wrong words, including
50 invalid indices. There were 1,759 phase errors in 3,468 checks,
all on mixed cases. On clean cases sign reversal changed 721 words
and dropping one orientation changed 798. The parity-only control
failed on 46 extra cases, first at \(A=8191,s=480,l=3,b=1\)
where the proper bin has positions \(1,1,1\). The odd count is
three and the naive parity-only decoder returns the invalid index
three. For the planted length-seven example it returns a wrong
valid index instead.

The separate weights passed all applicable tests among 280 synthetic
products, including 40 with the full 128-bit mirror. The version
without the \(w\ge t\) restriction failed 34 times. The reduced
progressions covered 14,299 first opposite-class terms and 42,870
tail terms over nine widths. These tests cover arithmetic and
output sensitivity. The physical probabilities come from the bounds.

Use the [same Python runner](prime_scalar_lift.md) and one local M4
thread. The 1.313 ns projection in the Python file is fixed to the
recorded benchmark.

~~~sh
run_scalar_check prime_scalar_bins.py
nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_scalar_bins.c -o /tmp/prime_scalar_decode116
nice -n 19 /tmp/prime_scalar_decode116
~~~
