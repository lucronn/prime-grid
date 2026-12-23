# Can arithmetic remove the sampling bias after generating a root?

On three reduced progressions, **14,297 of the 14,463 distinct qualifying
integers were prime**. But only **40.22%** of their 4,549,760 pairs
of integers and roots had a prime integer. Keeping one root per orbit
left the percentage exactly the same. Three tests preferring smaller
roots left it between 36.98% and 41.00%.

At prize size, even a free supply of uniform root pairs and up to
\(2^{80}\) short modular equality checks on them still requires at
least **726,813 final guesses** for a 50% chance in the model below.
This strengthens the [raw proposal bound](grid_affine_root_mass.md),
which by itself allows cheap rejections between proposals and final
guesses. The practical problem is to generate qualifying integers with
much less emphasis on those that have many roots.

[Replay](grid_affine_root_filter.py) ·
[Short tests on the ordinary sieve survivors](grid_affine_early.md)

The [root position calculation](grid_affine_root_windows.md) now
requires at least 1,503,537 uniform pairs before any selection at
the 22-bit cutoff. It also tests predictors on unseen grids and
bounds selection using up to 17 bits of root positions.

## Direct comparisons on small grids

Use the progression from the [finite checks](grid_affine_root_mass.md#finite-checks)
with \(X=2^{39},\ S=768q,\ r=1+256q(256q)^{-1}_{\bmod 3}\),
\(K=\lceil X/S\rceil,\ n=r+SA,\ K\le A<2K\).
Use \(q=12289,16381,24593\) in sequence, skipping two repeated n.
Keep all n admitting a root of \(x^{128}=-1\bmod n\). These controls
use the small wheel of six. The prize-scale trial cutoff would exclude
every marked composite in these examples.

A sieve through the square root of the largest label removes every
position with a prime divisor outside the class one modulo 256. Any
larger remaining prime must be one modulo 256 by the label congruence.
FLINT verified every marked prime and the two distinct prime components
of every marked composite on these three particular grids. Enumerate
roots using a nonresidue at each known prime and combine them by CRT.
Direct exponentiation checked every root, and the counts and distinctness
checks verify completeness.

| Rule | Prime entries | Composite entries | Prime share | Average weight of a composite relative to a prime |
|---|---:|---:|---:|---:|
| Once per qualifying integer | 14,297 | 166 | 98.85% | 1 |
| Once per root pair | 1,830,016 | 2,719,744 | 40.22% | 128 |
| Smallest odd power in each orbit | 14,297 | 21,248 | 40.22% | 128 |
| \(0<x<n/128\) | 14,189 | 21,332 | 39.95% | 129.48 |
| \(0<x<n/4096\) | 446 | 642 | 40.99% | 123.98 |
| \(0<x<n/65536\) | 27 | 46 | 36.99% | 146.73 |

Each root has order exactly 256. Its 128 odd powers form one orbit
at a prime but give only one of 128 orbits at a product of two
distinct qualifying primes. One representative per orbit divides
all weights by 128. On a separate \(X=2^{24}, q=541\) control,
explicitly forming the orbits reproduced 261 representatives for
five primes and two composites. At each representative r, FLINT
also verified the resultant of \(Z^{128}+1\) and \(Z-r\) was a
nonzero multiple of n. This tests the exceptional case in the proof.

The small-root cutoffs are measured comparisons. Their ordering tests
use integer information beyond the following equality model.

## Model at prize size

Take one fresh q, and the full progression, shift h, wheel S and offset r
in the [root mass estimate](grid_affine_root_mass.md#which-distribution-is-being-sampled).
Each request supplies an independent uniform pair \((n,x)\) with
\(n=r+S(A+h)\) passing the screen through \(2^b\), and
\(x^{128}=-1\bmod n\). Allow adaptive choices of admissible h.
While the pair is hidden the controller may query equality to zero
modulo its own n for rational expressions in A, n and x. Binary gates
add, subtract, multiply and divide by units. Constants have numerator
and denominator of at most \(2^{60}\) bits. Include all dependencies
from the inputs in the depth limit \(D=221243000\). Failed required
inversions must abort or be impossible. Intermediate reductions preserve
values modulo n. The total query count is at most \(2^{80}\).

Before nominating a pair the controller sees only these bits and the
extra flag below. It may use arbitrary public computation, random coins,
and fully revealed previous nominations. Cross-pair arithmetic with two
hidden inputs, inspection of the digits, and numerical ordering lie
outside this claim. A nomination reveals the pair and decides primality
for free. Count all nominations including a final output. The bound is
on nominations, independently of their actual cost.

## A small exceptional set

For a good q give away membership in the following subfamily from the
[lower bound on excess weight](grid_affine_root_mass.md#a-lower-bound-on-the-excess-weight).
Let \(n=dP\), P prime, \(d\le 2^J,\ J=76000000\). Let d be a squarefree
product of fewer than 100 primes above \(2^{\max(b,33)}\), coprime to S
and one modulo 256. Include \(d=1\), so every prime belongs. Reveal
every pair outside this family for free.

Write \(P_d\) for the number of these labels at fixed d before weighting.
The simultaneous [prime-window estimate](grid_affine_root_mass.md#controlling-the-main-prime-and-its-multiplicative-shifts)
gives \(P_1>2^{221243885}\) and \(P_d/P_1<2/d\). In fact
\(K>2^{221243915}\), the relative error in the log sums is below
\(2^{-115}\), and all log weights for P are at least \((N-J)\log 2\).
The same theta bound for the allowed primes gives
\[
 \lambda=128\sum_{2^{33}<p\le 2^J,\ p=1\bmod256}1/p
 \le\log(J/33)+\frac{128}{840}(1/l+2/l^2)<15,\qquad l=33\log2.
\]
Normalize root counts by dividing by 128. Truncating at 99 factors
loses relative to \(P_1\) at most
\[
 2\sum_{j\ge100}15^j/j!\ \le\
 \epsilon=\frac{2\cdot15^{100}}{100!(1-15/101)}<2^{-132}.
\]
Thus inside the flag the conditional prime probability is at most
\(1/(F-\epsilon)\) for the unrounded lower mass F from the earlier
proof. Each remaining label has normalized weight at most \(2^{693}\).

## Why the equality tests usually behave identically

Substitute \(A=-r/S-h,\ n=0,\ x=\zeta_{256}\) and propagate integer
numerators and denominators in \(\mathbb Z[\zeta_{256}]\), without
cancellation. Use the formal numerator to answer each test. If zero,
it vanishes on every valid evaluation because \(Z^{128}+1\) is the
minimal polynomial, x satisfies it modulo n, and S is a unit.
Otherwise a modular zero forces n to divide the nonzero absolute norm C
of that numerator. Indeed the resultant with \(Z^{128}+1\) is an
integer polynomial combination of it and the numerator. Equivalently,
multiply over all 128 odd conjugates and reduce at x.

Every complex embedding of an input numerator or denominator has
base-two log size at most \(2^{60}+1\) for nonzero components. One
gate at most doubles the bound and adds one. Hence
\(\log_2 C<2^{D+70}\). Each possible P has over \(N-J>2^{27}\)
bits of logarithmic size, leaving fewer than \(2^{D+70-27}\) choices
dividing C. Each P fixes **at most one d** because \(dP=r\bmod S\),
P is a unit there and \(d\le 2^J<S\). Charge even all roots of
that one label. Across all queries the exceptional probability is below
\[
 2^{80+D+70-27+693-221243885}=2^{-69}.
\]

For adaptivity, simulate the search using formal equality answers for
all hidden inside pairs. Keep the actual flag and outside data and
reveal actual answers at nominations. Conditional on this history,
each unexamined inside pair still has its original conditional law.
Thus the exceptional bound applies up to the first changed answer.
Each new inside nomination in the simulation has prime probability
at most \(1/(F-\epsilon)\). A repeated failed nomination cannot help.
With g guesses, including the bad-q probability, the upper bound is
\[
 1-(1-1/(F-\epsilon))^g+2^{-69}+2^{-74}.
\]

| Screen b | Guesses g | Success upper | Upper with 14 guesses |
|---:|---:|---:|---:|
| 22 | 726,812 | 49.999978% | 0.001336% |
| 76 | 333,220 | 49.999950% | 0.002913% |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_root_filter.py
~~~
