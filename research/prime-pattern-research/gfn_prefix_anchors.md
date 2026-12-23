# Small powers of the literal witness as early predictors

## Protocol before labeling · December 21, 2026

The [common-witness comparison](gfn_prefix_common.md) varies
the multiplier. Supply the actual 27 signs of \(3^t-1\),
\(1\le t\le27\), as constraints on that family. Test two
routes. Look for any extra necessary sign laws beyond
coinciding powers and fixed suffix data. Separately test
whether the signs rank smaller screened candidates by
primality, including pairwise interactions.

The cutoff makes every positive anchor smaller than
\(2^{44}\). All [physical survivors](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
are coprime to them. At reduced sizes give all methods the
same screen through 257 and the gcd with the product of the
anchors. Check that the edge identities implied by overlaps
hold on composite survivors too. Zeros disclose a common
divisor and give no sign-ranking credit.

* Use \(N=(2^s d)^L+1\), odd d coprime to three from
  \(2^{s-1}+1\) in 32 consecutive strata of 256 odd numbers.
  Use \((s,L)=(22,4)\) for training, \((23,8)\) for primary
  evaluation and \((24,16)\) for transfer. Reserve (25,32)
  for independent confirmation on passage. The cores, shifts
  and levels are disjoint. Compute signs by the small odd
  moduli and verify against direct GMP Jacobi. Decide labels
  by the deterministic Proth test with witness three and
  independently replay every prime with Python modular powers.
* Use one frozen ridge regression with the 27 signs and all
  351 distinct pairs of coordinate indices. Center the features
  and response on the training set, add the training sample
  size times the identity to the Gram matrix, and rank by
  predicted score. Round to twelve decimals before breaking
  ties by the common random permutation. No hyperparameter
  search. Select the top tenth rounded down in every stratum.
  Match random selection and extending the sieve through 4,096
  with the same quota and random order. Record unfilled slots.
* Use seed 20261221819 plus L for each split. Require at least
  1.10× enrichment over stratified random expectation, lower
  95% stratum bootstrap limit above one, a one-sided shuffled
  p below .025, at least the deeper sieve's hits and better
  hits per charged CPU second than both controls on **both**
  evaluations. Use 1,999 conditional shuffles and 3,999
  bootstrap draws. Charge training separately in each test,
  time held-out scoring, selected powers and discarded labels.
  Retire on either failure, still reporting both evaluations.
* On every retained validation and transfer candidate compare
  signs from actual consecutive states to every overlapping
  anchor through the first five prefix positions of \(d^L\).
  Check the first five positions even when no collision is
  expected. Use the [existing ranking protocol](gfn_witness_rank.md)
  for matched quotas and labels where applicable. No
  accelerated hardware or extrapolation from reduced labels.

## Which new constraints survive?

Write \(J_t=(3^t-1\mid N)\) with the Jacobi symbol,
\(N=B^{2^{23}}+1\). Since \(N\equiv1\bmod8\),
the factor two contributes +1 and reciprocity has no flip.
For \(a_t\) the odd part of \(3^t-1\), evaluate
\[
                 J_t=(1+B^{2^{23}}\bmod a_t\mid a_t)
\]
where the numerator may be reduced modulo \(a_t\).
Use +1 at \(a_t=1\). The computation needs only the
small moduli and the base. No target-sized integer is needed.

Impose the actual 27 replies on \(X^t-1\) in the
[common-witness theorem](gfn_prefix_common.md#all-regular-signs-in-a-window).
In the early representation the primitive-root proof
applies to the union of labels, identifying duplicates.
If a difference \(E=e_b-e_a\) or its double coincides
with an anchor, the resulting rule already holds for
the literal chain over the composite ring wherever the
relevant signs are nonzero. In fact for the minus and
plus signs \(M_{ab},P_{ab}\) the identities are
\[
     M_{ab}=(3\mid N)^{e_a} J_E,\qquad
     M_{ab}P_{ab}=J_{2E}.
\]
Only use the relevant identity when its right-hand
anchor is included. An overlap can save evaluating a
sign but supplies no composite rejection on its own.

For the late parametrization \(X=3v^{-m2^j}\), an
anchor has monomial \(3^t v^{-m2^j t}\).
A shared root with an active edge of slope \(E/k\)
would imply \(3^{2Htk}=1\) by eliminating v with
\(\Delta=Hk-2^j E\) and \(2^j t\). This is impossible
because the order of three contains \(2^{sL}\),
H is odd, \(t\le27,\ k<2^{2048}\). Among the anchors
themselves the largest-index primitive-root argument
still works, using the inverse monomial. Pairs entirely
in the fixed suffix retain their own signs.

The anchors cost at most 27 further independent signs
and total degree \(378m2^h\) in the earlier notation.
Since \((n(n+1)+378)/(n(n+1))\le190\) for \(n\ge1\),
35 additional bits of reserve suffice. For 128 selected
window signs at n=2,048 the uncovered count increases by
at most 70 to **13,191 starts**. This result fixes the
27 actual signs on a varying family. An implication
depending on the exact multiplier beyond those signs
is still possible.

## The complete local distribution

The [checker](gfn_prefix_anchors.py) found 35 distinct
odd prime divisors of the 27 anchors. None is one
modulo 128. For any such prime q a root of
\(B^{2^{23}}+1\) would have order \(2^{24}\) in the
multiplicative group modulo q, which is impossible.
Thus every physical N is already a unit at every anchor
prime even before sieving.

Put \(C_q=(1+B^{2^{23}}\mid q)\). At 17 and 193 the
sign is always positive. A zero base yields one in
the numerator. For a unit base at 17 the power is one.
At 193 it is one or a primitive cube root y, and
\(1+y=-y^2\) in the latter case. Both primes are one
modulo eight. For a unit base at 5 the sign is always
negative. At all remaining primes both signs occur
among the first seven positive bases, checked directly.
Allowing the zero base at 5 also realizes both signs.

On a complete joint residue period, CRT permits all
combinations of these local choices. The column for q
has entry \(v_q(a_t)\bmod2\) at coordinate t. Binary
elimination gives rank 23 with arbitrary bases and 22
when the base is a unit at every anchor prime. All
unconditional affine equations are generated by
\[
          J_1=J_2=J_5=+1,\qquad J_{16}=J_8.
\]
For base units add \(J_4=-1\). Thus the full supports
have 8,388,608 and 4,194,304 vectors respectively.
The sign probabilities need not be uniform. At a
disjoint sieve prime each anchor residue class still
ranges over the complete local base space. Consequently
all anchor classes have the same complete-period sieve
survival. This argument does not assume uniform
representation on the finite product grid.

## Held-out outcomes

The shared gcd screen removed 35 of 2,845 training
survivors, 50 of 2,216 primary survivors and none of
3,917 transfer survivors. The 2,810 training rows
contained 260 primes. Since \(d<2^s\), these reduced
instances are Proth numbers. All have \(N\equiv17\bmod24\),
so witness three has sign −1. The half power being
−1 is necessary by Euler and sufficient by Proth.
Every positive passed the independent replay. The
full ordered label hashes are printed by the driver.

| Evaluation | Primes / pool | Quota | Ranked hits | Random expectation | Random hits | Deeper hits | Enrichment | 95% interval | Shuffled p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Primary | 95 / 2,166 | 203 | 8 | 8.9151 | 6 | 9 | .89736× | .34335–1.51287 | .666 |
| Transfer | 67 / 3,917 | 378 | 10 | 6.4794 | 4 | 6 | 1.54336× | .72144–2.46649 | .114 |

No control left a slot unfilled. Primary recall was
8.42%, missing 87 primes. Transfer recall was 14.93%,
missing 57. Both intervals include one. The selected
model fails the gate, including efficiency in both
panels. The conditional shuffled null respects the
per-stratum prime count. The interval resamples whole
strata, with uncertainty from only 32 strata and few
prime hits. The confirmation panel remains unused.

All 106,578 composite and 2,916 prime edge checks
passed. Within each panel those comparisons share
states and are algebraic checks, not independent trials.

| Evaluation and method | Own overhead s | Selected cost incl. training s | Discarded labels s | Hits / CPU s |
| --- | ---: | ---: | ---: | ---: |
| Primary ranked | .026762 | .162604 | .088943 | 49.20 |
| Primary random | .000656 | .044219 | .089445 | 135.69 |
| Primary deeper | .027180 | .071546 | .088642 | 125.79 |
| Transfer ranked | .054689 | .263207 | .824862 | 37.99 |
| Transfer random | .000405 | .104395 | .837613 | 38.32 |
| Transfer deeper | .026162 | .132897 | .834868 | 45.15 |

The ranked path includes .091777 CPU seconds of
training per evaluation. Selected costs include the
common screen, setup, the method's own scoring or
screening, selected tests and positive replay.
Discarded labels and direct audits were paid for
the experiment. These costs are small-input CPU
measurements and cannot price a full-size search.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_anchors.py
~~~

The M4 label and ranking run took 1.98 CPU / 4.91 wall
seconds with peak RSS 104,464,384 bytes. Adding and
running the separate physical-support check cost .25
CPU / .39 wall seconds, peak 50,888,704 bytes. The
independent local algebra checks took .16 CPU / .27
wall seconds, peak 16,465,920 bytes. The command above
now includes both checks. No physical candidate label,
GPU, cloud allocation or discovery. Retire this frozen
ranker and keep the [campaign estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
with no time credit.
