# Harvesting a signed square root in the high-band gate

## Protocol before controls · December 21, 2026

The [current T4 join](gfn_wave.md#measured-screen-times-and-checks)
builds all 4,800 keys from 391 starting powers. Splitting a
dense join by the quadratic signs of its axis values can halve
the eligible pairs without reducing the number of keys. Test
a different use of the sign. At a passing position q, try to
recover \(i^2=-1\bmod q\) from the [existing inverse Euler
gate](gfn_inverse_gate.md#inverse-power-with-no-table-or-seed-conversion).
Then stop **every** seed one square earlier. Compare modulo sign
as in the [Gaussian comparison](gfn_gaussian_conjugate.md#folding-the-two-target-signs).
Use the original 31-bit affine tags after canonicalizing to even
Montgomery representatives. Charge a new common multiplication
for the marked scale and a root verification. Fall back to full
powers at every pass lacking a verified root.

* Check the full 22-step and shorter four-step root recorders.
  On the high-band inverse chain retain the immediately
  preceding residue at the last checked step with low 24 bits
  below \(2^{16}\). Test steps 1–22 or 19–22. Compare with
  an independent direct-power reference. Use the six existing
  [host windows](gfn_complete_screen.py) to check behavior at
  different widths, including all their mask survivors. Preserve
  the gate exactly. Search for an Euler-passing composite built
  from \(m+1,3m+1\) with m an odd multiple of \(2^{24}\).
  Require a CRT example that loses a real composite hit under
  one common root, and explain what the earlier census must cover.
* After those checks draw independent uniform k with replacement
  on \([2^{48},13\cdot2^{56})\) using Python 3.12
  Random(2026122101137). Keep the first 4,096 positions passing
  the usual mask through 8,192 and base-two Euler test. Include
  composite passes. Require agreement with literal powering for
  each accepted gate. Count recoveries after verification.
  Test rates .998 full and .91 short via one-sided lower
  binomial KL bounds at risk .005 each. This covers the fixed
  high-band mix under the ideal sampling law, with no inference
  about primality labels or generalization to other exponents.
* On the first full recovery at each of the six archived windows,
  and at accepted ranks 1, 513, 1,025, 1,537, 2,049 and 2,561
  on the uniform panel, replay all 4,800 keys with the actual
  factor graph. Use the first following prime with a full root
  for any missing fixture. Compare direct full powers and
  independent half powers. Plant opposite fourth-root signs,
  duplicate left keys, and one false tag. Require all hits and
  reject the forced collision. Require exact fallback on a
  short-window miss. Preserve every lower band through 72 bits.
* Demand at least 2.4% fewer scalar modular products per full
  join on the measured 391-ladder plan at the full lower rate.
  Price root transfer, recorder and canonicalization separately.
  No GPU, cloud, 46-bit replay or target powers. Host arithmetic
  and count bounds provide no measured campaign saving.

## What the gate already knows

Write \(q=1+2^{24}k,\ L=2^{23},\ H=L/2,\ R=2^{87}\).
For prime q and a unit \(B=16xy\), a strike \(B^L=-1\)
requires \(\chi_q(x)\chi_q(y)=(-1)^k\). If one computes these
signs explicitly first, a key still needs powering whenever
one eligible partner has the required sign. The sign alone
does not prove a strike. The existing Euler gate computes
a more useful sign and a square root together.

After the exponent prefix it has \(z_0=R2^{-k}\bmod q\).
Its final 23 Montgomery squares produce representatives
\(z_j\equiv R2^{-k2^j}\) in \([0,2q)\). Euler accepts when
\(z_{23}\equiv R\), necessarily so at a prime since q is
one modulo eight. At prime q let the order of \(2^{-k}\)
be \(2^a,\ 0\le a\le23\). When \(a\ge2\), \(z_{a-1}\)
represents \(-R\), and the **preceding** \(z_{a-2}\)
represents \(Ri\) with \(i^2=-1\bmod q\).

For a representative of \(-R\), write \(z=tq-R\). Then
\(0<t<R/q+2<32770\). Hence its low 24 bits equal t and
are below 65,536. Conversely representatives of \(R\) have
form \(R-tq\) with \(0<t<32768\), giving low bits above
\(2^{23}\). Record the preceding three limbs whenever the
current low word passes the small test. Earlier accidental
triggers get overwritten by the true minus sign. Every
later square represents \(R\), so the **last** trigger is
correct. A first-trigger implementation lacks this guarantee.
The full recorder succeeds on primes exactly when
\(2^k\ne\pm1\bmod q\). Checking only steps 19 through 22
succeeds exactly when \(2^{k2^{19}}\ne1\bmod q\). Both
criteria follow by the order, without a model of its frequency.

At a passing position reduce the recorded residue once and
verify its Montgomery square equals the canonical representative
of \(-R\). If absent or invalid, use the old join. This handles
all prime positions unconditionally. A valid root on a composite
may still have a different interpretation, discussed below.

## The factor graph and its joins

For any odd q put \(C(d)=d\) for even canonical d and
\(C(d)=q-d\) for odd d. Exactly one of two opposite units
is even. For prime q, since the only roots of minus one are
\(i,-i\), the equality
\[
 C(R x^H\bmod q)= C(Ri(16y)^{-H}\bmod q)
\]
is equivalent to \(B^L=-1\bmod q\). Signed equivalence is
unchanged by the common Montgomery factor. In the
[measured graph](gfn_group_seeds.md#work-and-storage), shorten
each forward, inverse and inverse-two ladder by one square.
All triple and pair recoveries are still identities with H.
Multiply the inverse-sixteen scale by \(Ri\) in Montgomery
arithmetic once. Each right output contains exactly one marked
factor so receives i once. Both sides retain the same cache
layout and the original terminal rank order. Use the existing
[device index](gfn_progression.cuh) on each even representative.
Append all indices sharing a tag and verify each possible
strike by the original 23-square check. The index is still
applied to distinct canonical limb triples for unequal folded
keys. Affine hashing arguments apply under their original
random-parameter assumptions.

On a composite this can miss a true **composite** divisor.
An explicit checked example is
\[
\begin{aligned}
 p&=216040210433,\quad r=648120631297,\\
 q&=pr=140020117571372685721601,\\
 k&=8345849369250100,\quad i=104918986842587225030001,\\
 B&=76938005051814208812247.
\end{aligned}
\]
Both factors are prime, \(q\) clears the mask and Euler gate,
and step 20 gives the recorded root. The constructed B has
\(B^H=i\bmod p\), \(B^H=-i\bmod r\), so \(B^L=-1\bmod q\)
while \(B^H\ne\pm i\bmod q\). Using different orientations of
primitive \(2^{24}\)-th roots at the two factors gives this CRT
example. Therefore raw composite-hit lists need not agree.
Any composite \(q<2^{84}\) dividing a target has a prime divisor
below \(2^{42}\) dividing that target. Its order condition puts
it in the same progression. The [measured 46-bit census](gfn_wave_transfer.md#measured-removals)
has already removed that target. Keep the entire earlier sieve.
Compare candidate dispositions on those survivors, and require
direct confirmation before any exclusion.

## Measurements

The [driver](gfn_discovery_sign_price.py) replayed the raw
Montgomery recurrence with integer reduction. It checked the
initial power and final gate against GMP on all masked positions,
and every captured root against a separate direct power.

| q bits | Masked | Euler passes | Full roots | Last four |
| ---: | ---: | ---: | ---: | ---: |
| 73 | 1,051 | 321 | 321 | 300 |
| 79 | 993 | 304 | 304 | 291 |
| 84 | 1,037 | 278 | 278 | 262 |
| 74 | 996 | 347 | 347 | 328 |
| 80 | 1,031 | 316 | 316 | 301 |
| 83 | 1,027 | 295 | 295 | 273 |

All six archived position hashes matched. In the separate
uniform experiment 115,935 proposals gave 14,507 mask survivors
and 4,096 accepted positions, all prime by FLINT. All 4,096
gave verified roots and 3,826 worked in the last four steps.
There were 325 additional low-small triggers before the final
record. In steps 12 through 22 the counts of last triggers
were 2, 5, 8, 16, 35, 73, 131, 270, 550, 1,012 and 1,994.
No earlier step was last in this sample. For a comparison rate
r and observed fraction x, the one-sided rejection exponent
\(4096D_{\rm KL}(x\Vert r)\) was 8.20020 and 15.85620 at
r equal to .998 and .91 respectively, above \(\log200\)
for both. Rejection sampling makes the accepted positions
uniform on the passing set in the ideal independent draw law.
These bounds cover the mix in the stated domain, with total
risk at most .01. The recorder always has a full-price fallback.

Clang with undefined-behavior checks ran the actual graph with
12 recovered roots and one forced short-recorder fallback.
All 62,400 keys agreed with direct powers. Squaring each folded
key recovered the corresponding original key, accounting for
Montgomery scale. The planted root and its inverse realize both
signs of the half-power target. The duplicate and forced wrong
tag gave 39 hits in 52 confirmations and 36,403 links walked.
SHA-256 on the accepted k array as little-endian uint64, then
on the graph outputs in job order as triples of little-endian
uint32 limbs

~~~text
b9b4888cbc6628635b28bffb4c4ba1f7d994a715ba1b59f4227abdf69b2aff70
020cda279ad3a5bb674f611af108df9d29d405a43fe5bd6e1ad7f2d16ff95986
~~~

## Price and reproduction

A folded join removes 391 scalar modular squares and adds
one root square and one scale multiply. The cost passes from
15,364 to **14,975** products, 2.531893% fewer. Charging the
verification even on all fallbacks, a recovery fraction r saves
at least \(390r-1\) calls on average before other expenses.
At .998 this is 388.22 or **2.526816%**, passing the count gate.
The four-step endpoint .91 gives 2.303437%. The saved ladder
work is one square issue on each of 13 active seed warps before
charging the new operations in a warp schedule.

Each inspected step needs a masked test of the low limb and
selection of three limbs on **every masked position**, before
knowing the Euler result. A queue of the 12-byte roots with
zero meaning fallback needs 48 MiB additional allocation at the
existing \(2^{22}\)-position capacity. The ideal extra traffic
is 24 bytes per pass, .075 ns at 320 GB/s before transaction
losses. Charge the 4,800 signed terminal mappings on folded
positions, offset by replacing the old right-side subtraction.
Even at full capture, if everything else were free, the new
per-key treatment can cost at most \(389/4800=.081042\)
modular product equivalents before losing the gain.

Let f be the share of the [1,858.074102 T4-year variable high
screen](gfn_discovery_sieve_joint.md#cost-and-next-test)
proportional to scalar modular call count, and E the additional
cost in T4-years outside these calls. The conditional sensitivity
at the verified lower rate is \(46.950112 f-E\) years. At full
capture and \(f=1,E=0\), at most 47.044444 years would be saved,
.041809% / .041398% or 1.000419× / 1.000415× for nominal /
.99 density. The equal-price proxy treats squaring and
multiplication alike and grants free canonicalization, capture
and transfer at that endpoint. Actual device scheduling and
memory costs remain unmeasured. Keep the [conditional 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years, including generation,
screening, transfers, retries, recovery, deterministic proof,
independent verification and audit. The 3,129,803 unresolved
46-bit rows and the modeled deeper supply are unchanged.
Credit 0% elapsed saving, 1×. No new prime labels, training,
GPU, cloud, target tests or discovery.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_price.py
~~~

The first complete run used 2.18 CPU / 2.37 elapsed seconds on
one low-priority M4 thread, peak 85,721,088 bytes. A cheaper
folded tag and a matched end-to-end timing would decide whether
the scalar reduction saves real screening time.
