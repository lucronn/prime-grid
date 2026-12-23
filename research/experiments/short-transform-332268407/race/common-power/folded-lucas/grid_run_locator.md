# Locating a hit from isolated inverse coefficients

A repeating block pattern lets a decoder propose a prime candidate using
at most **592 individual bits** of one binary power series. The decoder
works on the **67,108,864** ordinary Proth labels from the earlier
[eta experiment](proth_eta.md). The first requested bit has index
\(191897\cdot2^{332192807}-16\). After the [additional square
checks](grid_read_square.md), its direct expansion still depends on
**1,690 unresolved parities**. The [corrected cubic
calculation](grid_read_cube.md) works on the visible diagonal.
Fast computation of the prize-size reads is open.

[Inverse coefficients and controls](grid_run_locator.py) · [Adaptive decoder](grid_run_trigger.py) · [Grid parity filter](grid_run_theta.md)

## Why change the family?

In the [nine-layer construction](grid_run_theta.md), grouping eight
equal weights at a time helps with simple sums. Two sparse sums over
more than 145 million groups each reduce to counts of split primes,
and one direct computation found 129,184 active groups among the
highest 262,144. The weights needed to locate hits are much harder.
Combining repeated positions across the nine layers leaves at least
\(7\cdot2^{48409548}+9\) nonzero weights per field sum. This rules out
enumerating them. The proof also gives exponential lower bounds on
the rank of a split into low and high index bits and on recurrence
length for the weights. [End groups](grid_run_top.md) · [Weight bounds](grid_run_hecke.md)

One alternative, \(11\cdot2^m+1\), reduces the earlier formula to
two coefficients per exponent. A screen of 100,663,296 odd exponents
still left 39,369,338 distinct coefficients across the survivors.
[Two-term case](grid_run_family.md)

Here the ordinary family keeps the exponent fixed and varies the
multiplier. An isolated coefficient can cover many multipliers. The
decoder uses the relative positions of these contributions.

## Exact bits for all multipliers

Use \(B=2^m\), \(m=332192807\), \(K=2^{26}\),
\(n_t=1+B(3t+2)\) for \(0\le t<K\). Put
\[
 W(q)=\sum_{a>0,\,3\nmid a}q^{a^2}=qR(q^3),\qquad
 P(q)=W^{17}(1+W^3),\qquad v(W(q))=q
\]
over the binary field. Thus
\(R(z)=\sum_{a>0,3\nmid a}z^{(a^2-1)/3}\).
Since \(W+W^4=qW'\) counts odd squares prime to three,
\(P=(W+W^4)W^{16}\) counts representations by an odd square and
the square of a positive multiple of four, both prime to three.
Every representation of \(n_t=17\bmod24\) by an odd square and a
positive even square satisfies these restrictions. Consequently
\[
 a_t=[q^{n_t}]P(q)=\tau(n_t)/2\bmod2.
\]
Every prime hits, and a composite hit needs a squared prime divisor.
For a final proof check \(3^{(n_t-1)/2}=-1\bmod n_t\). Proth's theorem
applies because the odd part of \(n_t-1\) is smaller than \(B\), and
quadratic reciprocity gives the required sign at a prime.

For \(j\ge0,\ k=3j+2\) the bit we ask for is
\[
 \begin{aligned}
 X_j&=[w^{Bk-16}]\,w/v(w)\\
    &=[q^1]P(q)W(q)^{-Bk}\\
    &=\sum_{t=0}^j a_t [z^{j-t}]R(z)^{-3j-2}.
 \end{aligned}
\]
The middle line follows by formal residue substitution \(w=W(q)\),
using \(qW'/W=1+W^3\). Then \(W(q)^{-Bk}=W(q^B)^{-k}\).
Only negative powers \(-h\) of \(W(q)^{-k}\) contribute because \(P\)
starts at 17. They have \(h=3t+2\) and \(h\le k\). In particular the
transformation is triangular with ones on the diagonal.

## A repeated pattern of eight bits

Divide the labels into 1,024 blocks of \(L=65536\) positions. For a
block \(p\) read selected \(X_j\) at \(j=(p+1)L-1-u\), using these
eight offsets in the order shown.
\[
                  u=(1570,454,238,125,867,682,10,574).
\]
For a hit at \(t=bL+r\), its contribution vanishes until \(p\ge b\).
Write \(d=p-b\). The factor in the last line above is
\[
 R(z)^{-3j-2}=R(z)^{3u+1}R(z^L)^{-3(p+1)}.
\]
Therefore the same eight-bit response is reused at every possible
starting block. Its component at \(u\) and age \(d\) is
\[
 A_{d,r,u}=[z^{(d+1)L-1-u-r}]R(z)^{3u+1}.
\]
Use zero for a negative index. The observed contribution at block
\(p\) is
\[
 \sum_{i=0}^d A_{d-i,r,u}[z^i]R(z)^{-3(p+1)}.
\]
Only ages 0 through 51 enter the decoder's guarantee.
Since \(R(z)^{64}=1\bmod z^{64}\), the last factors depend just on
\(p\bmod64\). This makes exhaustive checking possible with 64 phases.
The response table uses ordinary indices below \(52L\), computed by
XORing shifts at the squared positions of \(W\) using Frobenius.

## Reading the first signal

1. At even blocks \(p=0,2,\ldots,1006\), read component
   \((p/2)\bmod4\), numbering from zero. Stop at the first one.
   Return no proposal if there is none.
2. For that phase list the hypotheses \((d,r)\) that would first
   trigger there, \(0\le d<36\). For each, tabulate all eight observed
   bits from \(p-7\) through \(p+16\), a 24-byte record. This includes
   hypothetical starts before block zero to make the coverage test
   conservative. Actual reads before block zero are known zeros.
3. Read the 64 bits in blocks \(p+1\) through \(p+8\). Keep the
   hypotheses agreeing on these bytes. If several remain, choose any
   bit where they disagree, read it and discard the incompatible
   hypotheses. Allow 24 such additional reads.
4. Accept only a unique in-range proposal \(t=(p-d)L+r\). Intersect
   it with the selected candidate list and check it by Proth's theorem.

The maximum is \(504+64+24=592\) reads. We count a hypothesis as
certified for decoding if its full record is unique and either its
64-bit group has at most 25 members or at most 24 bit positions
vary within that group. Each query removes at least one hypothesis
and resolves at least one varying bit. Both bounds justify the limit.

For the stated guarantee the first hit must be at the hypothesized
label, with no second hit through \(p+16\). Later hits have no effect
on the reads used for that proposal. The code recognizes no guarantee
from a returned label alone. Two simultaneous supplied hits at 9
and 19 canceled the initial scan bit and the decoder made no proposal.
A different collision could send it to a wrong label, making the final
primality check essential.

| Verification at the actual dimensions | Count |
|---|---:|
| Pairs of starting block phase and residue | 4,194,304 |
| Produce a trigger within 36 blocks | 4,098,376 |
| Also have a certified decoding path | 4,085,767 |
| Fraction with both properties, allowing full observation | 97.4123% |
| Eligible starts after applying the original 28-bit mask and the end boundary | 5,540,776 |
| Planted boundary cases decoded | 192 |
| Largest observed read count in those cases | 577 |

The phase and residue fraction describes responses to a single supplied
hit. An independent expansion and grouping reproduced all three counts
and the eligible starts. The test harness checked the empty signal too.
Building and checking the tables took 5.5 CPU seconds on one thread.
This timing omits computing the unknown series bits.

The initial decoder instead reverses the triangular mixing from
\(p-35\) and uses 24 bytes beginning at the first nonzero response.
It needs at most \(512+8(36+24-1)=984\) reads. There are 65,490 unique
keys. Full visibility and a usable key cover 4,097,848 phase-residue
pairs, leaving 5,498,310 eligible starts with a complete 36-block window.
The adaptive variant improves edge coverage by taking the end boundary
relative to the actual trigger.

## What has been evaluated

Direct series reversion at \(m=5,7,9\) computed 96, 40 and 12
coefficients. Two block sizes matched all 148 against the separately
factored inputs. With \(m=9\) the first hit \(1025=5^2\cdot41\) was a
composite. Removing its known contribution let the scaled decoder
locate \(t=7\), giving the prime \(11777\). An independent run compared
224 coefficients with lattice counts and 23,168 individual mixing entries.

The first actual query uses \(j=63965,\ k=191897\). Direct reciprocal
expansion of \(R^{-k}\) through the first block agrees with the response
formula. Its 21,313 terms include 2,019 positions after the small-prime
parity sieve through \(2^{28}\). Checking later divisor records through
\(2^{34}\) removes another 316 by proving valuation one and a nonsquare
cofactor. This leaves 1,703 unknown terms in this replay. The later
[square sweep](grid_read_square.md) removes 13 more, leaving 1,690,
including 1,532 on the [deeper eligible list](proth_eta_shift_extract.md).
Even at the
older cost projection for a single Proth test each, 1,532 tests alone
would take 109.6 T4-years. Tests on composites do not generally supply
their divisor-count parity.

Across the full 512 possible even blocks, the current-block portion
of each scan bit involves at least 149 deeper eligible labels, totaling
552,934 distinct positions. These rows are linearly independent on that
list by taking one nonzero column per block and using triangularity.
The adaptive scan uses the first 504 of them. The unknowns are specific
arithmetic values, so this rank statement allows a joint arithmetic
method.

## Conditional one-year budget

Use the [28-bit model](proth_eta.md#checking-the-whole-unmasked-interval)
at its original conditioning depth, with \(Z=2^{28}\). The native sieve
reproduced all 6,389,977 possible raw hits after removing odd small-prime
valuations. Of these, 5,826,647 are eligible for the model's prime
lower estimate. Let \(C_p\) count certified eligible starts with trigger
\(p\), and \(U_b\) count all possible raw hits through block \(b\).
The trigger computation is deterministic. The model assumes marginal
prime-cofactor probabilities at most \(h=151\cdot10^{-9}\), and at least
\(\ell=149\cdot10^{-9}\) on the eligible labels. It uses the shared-residue
joint bounds through 13 events and the separate upper bound
\(1/(s(s-1))\) per unqueried prime \(s\) for a square divisor at each
remaining label. Deeper archived results are used in the cost audit
above and are outside this probability model.

The events specifying one exact first hit and no other hit through
its trigger plus 16 are disjoint. One includes the earlier start in
its forbidden prefix whenever two starts differ. The independent
comparison and the allowance for dependence and truncation are
\[
 \begin{aligned}
 I&=\sum_{p=0,2,\ldots,1006} C_p\ell(1-h)^{U_{p+16}-1},\\
 E&=\frac{\mu^{13}}{12!}+
 \sum_{d=0,2,\ldots,10}
 \frac{\mu^{d+1}\binom{d+1}{2}}{d!(Z-d-2)},\qquad
 \mu=6389977h .
 \end{aligned}
\]
Here inclusion-exclusion through 11 further events yields a lower
bound. The next independent term bounds truncation error. On positive
terms the joint-to-product ratio loses at most
\(\binom{d+1}2/(Z-d-2)\). Summing over all possible designated starts
gives the displayed allowance. Subtract the earlier union bound for
unsieved square factors to obtain
\[
 I-E-\frac{6389977}{7Z}
 =0.5231995846\ldots-0.00000000772\ldots-0.0034006456\ldots
 >0.51979 .
\]
A separate high-precision calculation using independently tabulated
trigger counts agreed. The 984-read version gives \(0.51198\) under
the same assumptions. These figures depend on being able to read the
series at the required indices, a capability still missing at prize size.

The [cost projection](proth_interval_budget.md) charges 1,000 seconds
for setup, 2,256,001 for one Proth test and 564,000 for independent
verification. The resulting 28,714,999 seconds permit **48,505 seconds
per coefficient** at the maximum 592 reads. A practical method must
compute the isolated coefficient directly or share work across them.
Expanding the series up to the first requested index costs exponential
space in the exponent, and reverting to the original labels has the
cost above.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_locator.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_trigger.py
~~~
