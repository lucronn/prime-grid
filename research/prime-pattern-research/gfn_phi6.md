# The companion cyclotomic family at matched degree

## Protocol and replay · December 21, 2026

A prime-researcher froze an exploratory alternative
to the current generalized Fermat search. Put
\(X=B^L\) with L a power of two and compare
\(\Phi_{6L}(B)=X^2-X+1\) against \(X^2+1\).
Use \(B=16D\), \(2\le D\le1024\), \(3\nmid D\).
Sieve by every prime through 97 separately on each
family and L=4,8. Rank \(B\bmod7\in\{2,3,4,5\}\)
first. Require excess yield with one-sided exact
random-ranking probability below .025 on both
lengths. Check the single witness 7 on the selected
cyclotomic rows. The agent used deterministic FLINT
labels and found no lift replicating across lengths.

Replay the entire panel using elementary certificates
and composite witnesses, flag any shared integers,
and repeat with collisions excluded. Compare with
the matched generalized Fermat score and witness 3.
Count related cases as one exploratory panel.
The side-condition counterexamples and their repairs
motivated a second proof check on **unsieved** scored
bases through D=1536. This is a retrospective test
of the certificate, with no new holdout or
independence claim. Verify the recovered base
bounds, the order restriction and the price of the
trailing squares before considering deeper work.

## Sieve geometry and ranking

For L a power of two at least four, any prime
\(q\mid X^2-X+1\) has \({\rm ord}_q(X)=6\).
Indeed \(X^3=-1\bmod q\), neither 2 nor 3 divides
the candidate, and \(X=-1\bmod q\) would imply
\(q=3\). Hence \({\rm ord}_q(B)=6L\).
The candidate \(X^2+1\) instead gives order \(4L\).
Although the spacings differ, \(\varphi(6L)=\varphi(4L)=2L\).
Each family has \(2L\) roots modulo each admissible
prime. The same local-average argument gives no
automatic density advantage after the same sieve.
Actual progression counts and root hits can differ.

At \(q=1+6Lk\), Euler's criterion gives
\((B/q)=(-1)^k\). As \(q\equiv1\bmod8\), this is
\((q/d)\) for d the odd squarefree core of B. The
square in X does not force k even. With \(B=928\)
and L=4, \(X=9\bmod73\), and the divisor 73 has k=3.
The special cases \(B=z^2,2z^2\) force even k in
both families. There are at most 65,742 such bases
in the physical interval before other restrictions.

On the scored bases \(X\bmod7\in\{2,4\}\).
The two possible cyclotomic residues are 3 and 6,
both nonsquares. The candidate is 1 modulo 4, so
quadratic reciprocity forces the Jacobi symbol of
7 to be −1. For \(X^2+1\), residues 5 and 3 are
also nonsquares. Moreover 3 is a nonsquare on all
the generalized Fermat primes here because those
candidates are 5 modulo 12. The feature needs
one small remainder per base. It is a witness
selection condition with no proved prime-yield gain.

## Measured small-panel results

The [parent replay](gfn_phi6.py) proved positive
labels by Pocklington with known factor X of
\(N-1\) for the cyclotomic case and \(X^2\) in the
control. The code verifies divisibility and the
square-root threshold, finds a witness for each
prime of B and demands a Fermat failure to label
a composite. An unresolved row stops the replay.
The labels agree with the agent's FLINT counts.

| Candidate, L | Selected | All survivors | Recall | Lift | Exact upper p | Central 95% random hits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(X^2-X+1\), 4 | 49/316 | 80/555 | 61.25% | 1.075752 | .236422 | 37–54 |
| \(X^2-X+1\), 8 | 22/325 | 43/570 | 51.16% | .897317 | .833246 | 18–31 |
| \(X^2+1\), 4 | 21/187 | 38/331 | 55.26% | .978187 | .633607 | 16–27 |
| \(X^2+1\), 8 | 20/325 | 39/570 | 51.28% | .899408 | .820698 | 16–28 |

The exact hypergeometric distribution averages
over all same-quota shuffled labels in each panel.
The intervals describe null hit counts. Three
cyclotomic integers and five controls occurred at
both lengths, all composite. Removing both copies
gave cyclotomic lifts 1.073333 and .895349,
p=.244092 and .837625. Control lifts became .979119
and .899825. Retire the ranker. A guarantee based
on this score would lose 31 and 21 proven primes
in the two cyclotomic panels.

## A reduced deterministic certificate

All 71 selected cyclotomic primes in the original
panel passed with a single witness 7 and each odd
prime r of B tested at power r. Two extensions
disprove universal coverage. At \(B=21760,L=4\)
the prime satisfies
\(7^{(N-1)/17^2}=1\bmod N\), and at
\(B=16544,L=8\) the corresponding equality holds
for 11. The sign is correct in both cases.

For each odd \(r\mid B\) pick \(w_r=r^{e_r}\mid X\).
Put
\[
 W=\prod w_r,\qquad R=\prod (w_r/r),\qquad
 F=X/R,\qquad H=7^{(N-1)/(2W)}\bmod N .
\]
Require the following three conditions.
\[
 F>R^2+R,\qquad H^W=-1\bmod N,\qquad
 \gcd\left(N,\prod_r(1+H^{W/w_r})\right)=1.
\]
For any \(q\mid N\) prime, the sign forces the
full two-part of X into the order of 7 modulo q.
If this order divided \((N-1)/w_r\), the element
\(H^{W/w_r}\) would square to one and its odd
\(w_r\)-th power would be −1, forcing it to be −1.
The gcd excludes that. Thus the r-part of the order
has valuation at least \(v_r(X)-e_r+1\), since
\(N-1=X(X-1)\). Consequently \(q\equiv1\bmod F\).
If N is composite write \(N=(1+aF)(1+bF)\)
for positive integers a,b. Expansion gives
\(ab<R^2\) and \(a+b\equiv-R\bmod F\).
But \(a+b\le ab+1\le R^2<F-R\), impossible.
This is a sufficient deterministic test. A failed
side condition requires another witness or proof.

On the unsieved extension there were 585 selected
rows per length. With every \(e_r=2\) the test
proved 67/68 and 30/30 primes. The remaining miss
at 21760 loses exactly \(17^2\) from the order.
Starting at two, visit odd r in decreasing order
and increase \(e_r\) while \(w_r\mid X\) and the
strict inequality on F survives. This proved all
98 primes and accepted zero of 1,072 composites.
The batched check agreed with direct GMP powers
and individual gcds whenever the sign passed.
This recovery was designed after seeing the misses.

## Supply and cost

For \(L=2^{22}\) use the [existing base interval](gfn_triple_sparse.py)
from 833,544,593,152 to 905,348,067,328. The
lower decimal-log bound
\(2L\log_{10}B+\log_{10}(1-1/B)\) exceeds
99,999,999. The upper bit length is 333,192,839.
For \(16\mid B,\ 3\nmid B\) there are at most
nine distinct odd prime divisors. Choosing each
least \(w_r\ge2^{37}\) gives \(R<2^{333}\), so
the strict condition on F holds with room. In a
cyclic group with a uniform nonsquare witness the
miss probability is at most \(9/2^{37}\) by the
union bound. This is an assumption for fixed 7.

Counting residue classes modulo 21 after imposing
\(2^s\mid B\), \(3\nmid B\) and the ranking condition
gives the following upper limits before sieve and
deduplication.

| s | 4 | 8 | 12 | 13 | 14 | 15 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw count | 1,709,606,529 | 106,850,409 | 6,678,152 | 3,339,076 | 1,669,538 | 834,769 |

At shift 15 even the raw count falls short of the
current 1,570,382 paid tests. These are different
integers from the GFN inventory. The actual
44-bit survivors and deeper supply have yet to
be measured for this family.

At the same base and W, the main exponent changes
from \(X^2/(2W)\) to \(X(X-1)/(2W)\). Its length
falls by at most one bit. It loses \(L v_2(B)\)
trailing plain squares. If all other prices were
identical, replacing at least \(4L\) plain steps
by mixed ones and allowing one fewer mixed step
costs at least 915.190 seconds per job at the
[slower paired rates](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
This is 45.542 T4-years over the nominal paid
quota, a component sensitivity. A different
modulus, witness, screen and independent replay
would all require pricing. The evidence supports
zero credited time savings and no physical run.

Use the [same offline command](gfn_rank_visibility.md#reproduction-and-decision)
with gfn_phi6.py. Two parent M4 runs including
tightening an initially inconclusive one-digit
endpoint bound used .52 CPU / .59 wall seconds,
peak RSS 35,323,904 bytes. Four agent runs used
.68 CPU / .86 wall seconds and peak RSS 35,553,280
bytes. No GPU or cloud work. A future comparison
would need a specific local progression advantage
or a cheaper proof operation before increasing
the search scale.

## Follow-up protocol on the progression cost

The degree-matched cyclotomic family has a third
fewer raw progression indices. This could matter
even with identical prime density. Test whether the
advantage survives a matched index filter for **all**
even cyclotomic indices n with \(\varphi(n)=2^{23}\).
Enumerate them exactly. Count \(q=1+nk\) after
removing multiples of 3, 5, 17, 257 and 65,537 at
\(2^{44}\) and \(5\cdot2^{81}\). Compare to
\(n=2^{24}\), include exceptions dividing the
index and check a small analogue by direct enumeration.
Require at least 1% fewer surviving indices before
considering a physical trial on this rationale.
This diagnostic counts integers admitted to a later
gate. Time for generating, filtering and testing
the indices requires separate measurements.

## Equal-degree wheel count

Write \(D=2^{23}\). An odd prime divisor r of n
occurs to the first power and \(r-1\) is a power
of two. Primality forces its exponent to be a power
of two as well. The eligible primes are exactly
\(r_j=2^{2^j}+1\) for \(0\le j\le4\), as the next
exponent exceeds 23. The complete even list is
\[
 m_s=\prod_{j:\,{\rm bit}_j(s)=1} r_j,\qquad
 n_s=2^{24-s}m_s,\qquad 0\le s\le23 .
\]
Odd indices of the same degree are covered by a
sign change \(\Phi_m(B)=\Phi_{2m}(-B)\). If an
odd prime q divides n and the cyclotomic value,
its base order is the part of n coprime to q.
This follows by reducing
\(\Phi_{qv}(B)=\Phi_v(B^q)/\Phi_v(B)\) modulo q
for \(q\nmid v\), giving \(\Phi_v(B)^{q-1}\).
As \(q-1\) is a power of two, no other odd prime
can divide n. Only \(s=16,\ n=256\cdot65537\)
has \(2^{24-s}\mid2^s\). Test the exceptional
divisor 65,537 directly on that family. The
[replay](gfn_cyclotomic_wheel.py) found all 128
order-256 residues. Even B excludes the divisor 2.

Let \(W=\prod r_j=2^{32}-1\).
Counting \(k\ge1\) with \(q=1+n_sk\le Q\) and
\(\gcd(q,W)=1\) gives
\[
 (Q-1)\frac1{n_s}\prod_{r\mid W,\ r\nmid m_s}(1-1/r)
   +E_s
 = (Q-1)\frac{128}{W}+E_s,\qquad
 |E_s|\le 2^{5-\operatorname{popcount}(s)} .
\]
Each inclusion-exclusion term counts a single
progression with rounding error at most one.
The parent used its first positive index, and
an independent BigInt check used floor sums with
the complementary inverse. The counts agreed.

| Upper Q | GFN | \(6L\) | Minimum | Maximum |
| --- | ---: | ---: | ---: | ---: |
| \(2^{44}\) | 524,286 | 524,286 | 524,286 | 524,288 |
| \(5\cdot2^{81}\) | 360,287,970,273,525,759 | 360,287,970,273,525,756 | 360,287,970,273,525,756 | 360,287,970,273,525,762 |

The full range spans only six positions at the
deeper cutoff. The one-percent gate fails.
For direct indexing set \(w=W/m_s\). Split a
\(31-s\) bit rank into fields \(d_r\) of width
\(\log_2(r-1)\) for \(r\mid w\). Solve
\(n_s k=d_r\bmod r\) simultaneously by CRT.
This is a bijection to the admissible residues
modulo w. The unreduced sum fits in 49 bits.
The replay verified extreme ranks and decoded
every index of the reduced wheels through 17
against exhaustive enumeration. It used .05 M4
CPU / .07 wall seconds, peak RSS 27,901,952 bytes.
Counting positions leaves per-position work open.
The current gate already masks all odd primes below
8,192. A fair follow-up is to try compressing that
gate directly on the original family.
