# Diffusion over the signs of multiplicative probes

## Protocol fixed before evaluating new labels

Use both orientations \((a,b),(-a,b)\) of the six distinct
[shared norm probes](proth_diffusion_fareyboxsign.md) in
lexicographic order of the original pairs. These probes were
chosen for six known prime divisors at the prize exponent.
Here the evaluation uses fresh index ranges at smaller
exponents. Score using **only** the twelve Jacobi signs of
\(a+bS_i\) at \(n_i=1+58 S_i^2\), \(S_i=2^u(3073+6i)\).
A negative sign sets the corresponding bit. Sieve through
\(2^{17}\) and remove zero symbols for all comparisons.

| Split | \(u\) inclusive | First index | Raw indices per exponent |
|---|---:|---:|---:|
| Train | 54–69 | 3,175,021 | 4,096 |
| Test | 103–118 | 19,340,017 | 4,096 |
| Replication | 187–202 | 39,812,231 | 4,096 |
| Reserve | 249–264 | 55,122,755 | 4,096 |

Diffuse the frequency of each word \(x\) to each word \(y\)
with integer weight \(3^{12-d(x,y)}\), where \(d\) is
Hamming distance. This is independent 25% sign-flip noise,
with a common normalization omitted. Rank by the exact ratio of
smoothed prime counts to smoothed eligible counts. Break ties by
smaller index. Also fit on shuffled labels within each training
exponent and on a planted event that the first and last signs
agree. Use NumPy PCG64 streams from seed 2026121836. Fit once
and freeze both full rankings with SHA-256 before evaluating
either split. Keep the reserve closed unless both pass.

Choose twelve per exponent. Compare prime count with the exact
conditional random distribution, a random permutation and the
same permutation filtered through \(2^{18}\). Advance only with
at least 1.5 times the conditional uniform mean, above the deeper
sieve expectation, one-sided probability at most 0.01 and 95%
whole-exponent bootstrap lower endpoint above one for **each**
split. Use 20,000 resamples. Verify labels by Proth's theorem
and picks separately with FLINT as in the
[existing scorer](proth_diffusion_fareyheat.py).
Time a separate feature check at the actual exponent on the first
4,096 raw indices. [Replay](proth_diffusion_fareyboxwalk.py)

## Held-out outcomes

The new model picked **35 primes in 384 tries**, versus 33.368
expected at random. The deeper sieve picked 35. Neither block
passed the thresholds. The reserve was left unused.
The [full-size pattern counts](proth_diffusion_fareyboxcells.md)
also limit how much ranking on these signs can help.

| Quantity | Test | Replication |
|---|---:|---:|
| Candidate bits | 266–296 | 436–466 |
| Eligible, primes | 19,099 · 2,048 | 19,189 · 1,278 |
| Model hits among 192 | 21 | 14 |
| Random expectation, central 95% range | 20.591 [13, 29] | 12.777 [6, 20] |
| Model lift, bootstrap 95% range | 1.020 [0.604, 1.448] | 1.096 [0.550, 1.682] |
| Upper tail under random ranking | 0.49645 | 0.40133 |
| Recall | 1.0254% | 1.0955% |
| Random order hits | 20 | 11 |
| Shuffled training hits | 14 | 16 |
| Deeper sieve hits, expectation | 23 · 21.754 | 12 · 13.499 |
| Planted hits, expectation | 192 · 95.006 | 192 · 97.048 |

Training had 19,208 labels, 3,292 primes, 9,550 planted positives
and 4,056 different words. No additional zero hits occurred in
any split. All labels used the Proth criterion, valid because
\(n_i=17\bmod24\) and \(29s_i^2<2^{2u+1}\) throughout the
splits. The bootstrap measures sensitivity to the sampled
exponents assuming representative groups. The two pooled
hit counts are descriptive. These smaller numbers have much
higher prime rates than prize candidates.

An independent calculation used a modular-root sieve, literal
Jacobi symbols, polynomial multiplication with 40-bit coefficient
slots for the kernel, 25 direct checks of weighted sums and exact
rational sorting. Both primary ranking digests and the 21 and
14 prime counts agreed. The independent calculation used
1.152688 internal CPU seconds, 1.48 elapsed and 44,728,320
peak resident bytes.

## Why the twelve signs suffice for all products of these probes

Write \(w^2=-58\), \(z=b+aw\). For fixed \(i\), reduction
\(w\mapsto-58S_i\bmod n_i\) is a ring homomorphism. Multiplying
the image of \(z\) by \(S_i\) gives \(a+bS_i\).
The Jacobi symbol of \(S_i\) is \(+1\) by \(n_i=1\bmod8\)
and \(n_i=1\bmod s_i\) with \(s_i=3073+6i\) odd. Thus the
sign on an unnormalized product is simply the product of
signs, with zeros included.

Now allow conjugation and normalization by dividing out
the gcd of the two integer coordinates after any step.
Intermediate normalization only removes positive rational
scale. Cancel pairs \(z\bar z\) first since these are
positive scalars. This step must precede sign evaluation
because a canceled pair can have zero signs.
The six norms have distinct odd parts \(p\), all prime.
There is no odd content left after cancellation. If an odd
prime divided both coordinates it would divide the product
norm, so must equal one of those primes. For its remaining
orientation \(b+aw\), substituting \(w=b/a\bmod p\) is
valid and gives \(2b\ne0\). All other generators have norm
coprime to \(p\), so their images are units too. This
contradicts vanishing of both coordinates. Any remaining
power of two has Jacobi symbol \(+1\).

Consequently the sign of any such normalized product comes
from these twelve signs alone. This also applies to adaptive
choices made from preceding signs and independent coins.
Keep exponent one for odd multiplicities, two for positive
even multiplicities, and drop canceled pairs. On inputs
where all signs are nonzero the answer is simply a parity
of selected bits. New generators or deciding how to mix
them with additional index information can change what is
observable.

The main replay also factored the support by matching orientations
of the final primitive norm with the underlying twelve progressions.
It matched per-probe reciprocity calculations in 2,432 actual
checks of 64 products, including 47 zeros. A separate check
using the cancellation rule on 3,072 reduced products with
one constructed zero position per orientation gave 1,286
retained zeros and 1,285 cases where cancellation removed
a zero. All agreed with direct arithmetic.

## Reproduction

SHA-256 of the protocol above through the replay link with a
final newline, then the script, both full ranking digests and
both primary-only digests. Rankings are ordered by exponent.
Each list has a prefix of \(u\) and length, then absolute
indices in little-endian unsigned 32-bit integers. The full
version has the eligible list followed by the model, shuffled
training, planted, random and deeper-sieve orderings.

~~~text
7aa8143384e4d1a01634894728dce8355aa6e35d1997750a36151dace2a1454a
c13f509f933b2041520002ef637b9204d6eb2bc117ed3e7a394a1374c47c60c9
127daf6a2128af39c31e6d8212db820bffeaf00704d8051fb63a676774ac3985
3c76dfab3a235d443e6c938a3633a97384e191777b84394aef4f2dbc371b0590
9b686c64430b2451bdc76cdba497b5d5cf540c2aaf5a3e8bb54269c2be9ef958
fd32c26a5e0043d6c14e872873d0e9bc7d5b49f0f61c3ea05b9d829a3bb21c88
~~~

On one low-priority M4 thread the primary replay used 1.862482
internal CPU seconds, 2.28 elapsed and 97,697,792 peak resident
bytes. Setup and fitting used 0.353 seconds. Preparing the two
blocks took 0.153 and 0.156 seconds, ranking all three models
0.0020 and 0.0018, and extending the sieve 0.061 and 0.063.
All 4,096 raw full-size cases had nonzero signs. Computing them
took 12.665 ms and ranking 0.285 ms. Independent checks and a
second digest replay were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyboxwalk.py
~~~
