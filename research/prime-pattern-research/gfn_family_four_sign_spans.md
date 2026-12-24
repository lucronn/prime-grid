# Testing the four-column carry at the ordinary 1,584-step spacing

## Protocol before the first comparisons · December 24, 2026

The [full-width comparison](gfn_family_four_sign_carry.md) gave
46.626% lower square CPU but 19.592% lower CPU with frequent
verification. Compare the same primary paths on whole smaller
Euler powers and on the first full span of the two target
exponents. Use the normal 1,584-step check spacing throughout.

* Use the [published inputs](gfn_family_four_sign_match.py)
  of weights one and two in that order. Start from three. At
  64 words check both full Euler powers with UBSan. At 128 and
  256 words use both complete powers in an optimized build.
  At 512 words take weight one. Require exact agreement with
  direct GMP modular powers at every complete endpoint. Check
  the required Euler sign in the signed ring against the GMP
  result. Use the actual remainder for the first transition
  and full width for all subsequent ones. Reject a damaged
  sample in an independent equation, and altered and zero
  endpoints in the resident verifier.
* Require identical parity and all eleven residue planes after
  each transition, independent state histories and a protected
  restart halfway through each span. Verify the two original
  rows on the same samples. Include arithmetic setup, fold
  tables, fresh draws at every transition, the restart, both
  live checks, decode and terminal comparisons in each visit.
  Time every primary step including the first. Alternate which
  path leads by transition and reverse the starting order at
  weight two. Separately report exponent and program preparation,
  cross-checks, builds and whole-process costs. Require lower
  primary CPU and wall time in both lead orders, at least 90%
  of chunks won on each clock, and at least 10% lower charged
  time on both clocks at every optimized size.
* On success, extract 1,048,577 actual leading bits on each
  target at two Arb precisions. Replay the 1,048,576 bit
  updates after the leading one in one span of 662 chunks
  starting with 1,552. Run weight one at 512 words, then
  weight two at 1,024 on success. Apply the same timing and
  equality checks. Verify the first and last transitions by
  separate GMP powers, and a third weighted equation over all
  exported samples. These two smaller rings exercise both
  transform layouts. The target bits drive a smaller modulus
  here. No inference about either target's primality follows.
* Use one low-priority M4 thread, no target search, no
  accelerator, no reserved labels. Report measured costs
  against the signed CPU implementation only. The [campaign
  price](gfn_family_intervals.md) covers a different family.

## What the comparison found

At the normal spacing the two million-step replays took
**83.830521 versus 48.437603 elapsed seconds** with both live
checks and a restart. That saves **42.220%** (1.7307×).
The five complete optimized reduced Euler tests took **3.768511
versus 2.238645 elapsed seconds**, saving **40.596%** (1.6834×).
Every one of the 1,324 long-stream and 130 short-stream chunks
used less CPU and elapsed time on the four-column path.

The [driver](gfn_family_four_sign_spans.py) uses $(x,y,k,\text{sign})$
equal to $(916592,57287,1,-1)$ and $(922270,92227,2,1)$. For a
ring of length n the modulus is the absolute norm of

$$
 G=\alpha^{4n}-\text{sign}\sqrt2\,\alpha^{2n}+1,\qquad
 \alpha=x+y\sqrt2 .
$$

At n = 64, 128, 256 and 512 the full Euler powers require
10,136, 20,274, 40,549 and 81,100 updates after the leading one.
All seven complete reduced tests, including the two UBSan
controls, rejected their candidates. Each modulus is 5 modulo
12 and the base-three Euler residue should be minus one at a
prime. Direct GMP powers agreed with all seven residues.

On each of the two 662-chunk runs, only the bits come from
the 100-million-digit target. The [extractor](gfn_family_four_sign_connected.py)
computed the prefix at 1,048,768 and 1,048,896 bits of precision
using both real embeddings and checked the leading norm term.
The bit streams have these SHA-256 digests after dropping the
leading bit, with ASCII digits and no newline.

~~~text
1 02236a1b1c299a9bdb75be5fbabb2f0c666eb315b948263339068836e6a57d21
2 cff0b7aff8da2bf9d627324064787337bbc588b81a924c4869c53ba0358a955b
~~~

The full-width ring has 2,097,152 words, compared with 512 and
1,024 here. The earlier [full-width result](gfn_family_four_sign_carry.md#full-width-results)
still covers only 174 updates. Combining measurements across
the two sizes would require a performance model or a matched
full-width replay. Both target primalities are unresolved.

## Verification

The [compiled comparison](gfn_family_four_sign_connected.cpp)
advances each primary from the original seed. The raw first
plane is zero at launch because U divides every seed coefficient.
The initial driver expected a nonzero first plane as in the
earlier warmup test and stopped while parsing the 64-word
controls. The driver now requires the exact initial zero plane.
The two histories match at every check boundary. The seven-plane
checkpoint rejects both single and paired changes in each arm.
A protected restore on the long streams occurs at update
$1552+330\cdot1584=524272$.

The two [live rows](gfn_family_four_sign_interval.h) use the
previous arithmetic with [decorated corrections](gfn_family_four_sign_schedule.md).
They consumed the common samples with separate working state.
The first long stream used 3,850 verifier squares and 1,380
products, the second 3,850 and 1,381. Each final comparison
required both agreements and a nonzero endpoint. Zero and
one-digit endpoint mutations were rejected.

For the integer check, decode each exported sample by evaluating
its shifted digits at $\alpha^8$ with a balanced tree and
multiplying by $(\sqrt2-1)^k$. For $G=u+v\sqrt2$ and
$P=u^2-2v^2$, all tested examples have $\gcd(u,v)=1$ and
$\gcd(3U,P)=1$. Use $\sqrt2=-u/v\bmod P$ and divide by U.
Also require both exact [ideal membership equations](gfn_family_four_sign_rows.md#what-transfers).
This recovers the ordinary residue without the two C++ check
programs. The equality of $\gcd(u,v)$ to one is checked on
these inputs and can fail elsewhere.

Let $X_0=3$, let $X_i$ be the decoded states after chunks
$1\le i\le T$, and let $c_i$ be the intended chunk values.
The first width is a, later widths are B. Check the first and
last transitions by direct GMP powers, and separately require

$$
 A=\prod_{i=1}^{T-1} X_i^{4^{T-1-i}},\qquad
 X_T=A^{2^B-4}\,3^{2^{a+2(T-1)}+\sum_{i=1}^T c_i4^{T-i}}
 \pmod P.
$$

This follows by multiplying each transition raised to
$4^{T-i}$. The direct integer check uses weight four, in
addition to the resident weights one and two. Tripling the
last interior multiplies A by three and failed this equation
in every case. These checks validate the long streams under
the arithmetic tested here. Only the shorter complete cases
also used a single independent GMP power for the entire test.

## Measured seconds

All times in each table use the same clock. A visit includes
the arithmetic setup, state entry, tables, all primary bits,
midpoint refreshes, both checks, capture and restore, final
conversion, verdict and the sign comparison on complete tests.
The shared checks run once and are charged in full to both arms.
The equality tests, damage probes and independent integer checks
are outside the visit. The last two rows are the longer replays.

### Elapsed time

| Words | Weight | Chunks | Old primary | New primary | Old visit | New visit | Visit saving |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 1 | 13 | 0.133937 | 0.074715 | 0.165246 | 0.106021 | 35.840% |
| 128 | 2 | 13 | 0.129236 | 0.072788 | 0.159677 | 0.103231 | 35.350% |
| 256 | 1 | 26 | 0.528452 | 0.294099 | 0.586722 | 0.352361 | 39.944% |
| 256 | 2 | 26 | 0.524351 | 0.292820 | 0.581885 | 0.350357 | 39.789% |
| 512 | 1 | 52 | 2.155290 | 1.206979 | 2.274981 | 1.326674 | 41.684% |
| 512 | 1 | 662 | 27.422507 | 15.364137 | 27.615987 | 15.557607 | 43.664% |
| 1024 | 2 | 662 | 55.826683 | 32.492143 | 56.214534 | 32.879996 | 41.510% |

### CPU time

| Words | Weight | Chunks | Old primary | New primary | Old visit | New visit | Visit saving |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 1 | 13 | 0.133663 | 0.074251 | 0.164689 | 0.105275 | 36.076% |
| 128 | 2 | 13 | 0.128780 | 0.072482 | 0.159069 | 0.102774 | 35.390% |
| 256 | 1 | 26 | 0.526761 | 0.292896 | 0.584895 | 0.351022 | 39.985% |
| 256 | 2 | 26 | 0.522319 | 0.291883 | 0.579713 | 0.349280 | 39.749% |
| 512 | 1 | 52 | 2.146527 | 1.202101 | 2.265764 | 1.321340 | 41.682% |
| 512 | 1 | 662 | 27.389361 | 15.351150 | 27.583077 | 15.544857 | 43.643% |
| 1024 | 2 | 662 | 55.790171 | 32.472561 | 56.178288 | 32.860681 | 41.506% |

Across the complete optimized powers the primary saving was
44.084% on CPU and 44.072% elapsed. For the long replays it
was 42.505% on CPU and 42.514% elapsed. With all visit charges
the CPU savings were 40.607% and 42.210% respectively. On the
two long streams, the elapsed primary savings were 43.962% and
41.748% with the old arm leading, and 43.984% and 41.849% with
the new arm leading. The two arms alternate on one machine.
Export reads the old arm's matching state between chunks, so
cache effects can be shared. Adjacent chunks are dependent.

### Additional charges and reproduction

| Process | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| UBSan controls and optimized complete cases | 38.03 | 38.53 | 303,874,048 |
| Weight one long stream | 51.73 | 51.80 | 236,306,432 |
| Weight two long stream | 104.91 | 104.99 | 300,236,800 |

These process costs include builds, both primary implementations
and independent integer verification. On the five optimized
cases, exponent and program preparation used .018773 CPU /
.018828 elapsed seconds, and the separate integer checks used
26.049169 CPU seconds. On the two long streams, preparation
took 2.099487 / 2.106807 seconds and the integer checks used
16.485392 CPU seconds. Charging preparation in full to both
visits gives 40.394% and 41.185% elapsed savings. Also charging
the additional integer check CPU to each gives 5.112% and
34.545% CPU savings. These sensitivities exclude exports,
test harness parsing, builds and deliberate faults.

Run in the [one-thread environment](gfn_family_four_flags.md#reproduction)
on Apple silicon. Each full visit is compared against its own
prior path. The timing checks now also set the driver's exit
status after printing the same results. Development, the first
64-word parser check and later replays are additional.

~~~sh
probe gfn_family_four_sign_spans.py
probe gfn_family_four_sign_spans.py --prefix 1
probe gfn_family_four_sign_spans.py --prefix 2
~~~
