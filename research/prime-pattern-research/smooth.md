# Can compressed checkpoints use a fixed set of small primes?

## Protocol · 2026-12-16

Consider the narrow generalized Fermat interval \(N=x^d+1\),
\(x=2^{40}r,\ 3\cdot2^{38}\le r<2^{40},\ d=2^{22}\).
Use only \(3\nmid r\), so 3 is a common Proth witness. Keep the same
trial sieve through \(2^{38}\) as in [structure.md](structure.md)
and remove perfect powers of odd exponent as in [character.md](character.md).

Before computing ranks, fix every odd prime \(p\le509\) as a potential
generator. Identify the columns \((N/p)\) identically +1 by exhaustive
enumeration modulo each small prime. For 3 take only nonzero residues.
Test full binary column rank on the remaining generators using the
first 192 survivors in ascending order, then the first 192 in descending
order from the far end of the same interval. Reject the proposed
full-rank obstruction if either matrix has a nonzero kernel. Confirm
by an independent column elimination and separate modular powering
method. Also test rank on the union; do not select columns by fitting
the observed matrices.

For a local test on fully factored small examples, use \(d=16\) and
the first twelve positive multiples of 128 below 1,600. Verify
successive reductions of oriented power symbols to Jacobi symbols,
including composites. Small factors here will be obtained by exact
arithmetic or the group identity tested on individual verified prime
divisors. Keep \(d=8\) unused. A discrepancy rejects the implementation.
No primality labels will be inferred from the rank experiment.

### Extension fixed after examining single-prime residue tables

Four odd primes gave constant +1 in the preliminary scan. Computing
split power symbols modulo those primes suggests replacing their
columns by the first variable sign. Predict first orders 8, 4, 8 and
128 for 17, 97, 193 and 257. Report all ranks on the same two blocks
and their union. In particular 257 may be indistinguishable from 3
on a block missing multiples of 257. Record any deficiency. The
original 92-column test is primary. For a separate constructive
test, adjoin one screened multiple of each of 17 and 257 and one
survivor with a verified larger divisor q where 2 is a cube and 3
is not. Use \(2^{38}<q<2^{39}, q\equiv1\bmod(3\cdot2^{23})\).
This tests rigid **one-group** sharing including every survivor.
Adaptive regrouping or paying to discover and drop such inputs
is a different procedure. Compare the number of forced exponents
to the storage needed by a full chain.

For the order-128 control, test \(d=64,\ x=512r,\ 1\le r\le128\)
with \(3\nmid r\). Prove positive labels by Proth and compare the
reciprocity implementation to direct modular powers on every positive
at the four exceptional primes through each available split order.

### Extension after the first ranks, before generating new witnesses

The first 86 order-128 controls yielded zero primes. Extend only the
validation set to \(r\le511\). If necessary continue with \(x=4096r\)
until five prime controls in all or \(r=1024\), with \(3\nmid r\).
Test a separate rigid compression claim on the complete narrow pool
with a common witness. Allow a checkpoint

\[
 3^{2^t}\equiv \pm x^f\prod_{p\le509}p^{e_p}\pmod N
\]

with common integral exponents, including negative ones. Use an
optimistic 16 GiB limit on the literal rational coefficient after
extracting the free power of \(x\). For each pair
\((31,97),(37,83),(47,71),(53,59)\) generate 97 screened inputs with
a verified prime divisor \(q=1+2^{23}\ell_1\ell_2 j,\ 1\le j\le4096\).
Take distinct bases and the first usable prime for each, in increasing
j. Test the full 97-column rank over each of the eight finite fields.
Require exact agreement by at least two elimination procedures, or
independently verify the inverse. The first-order rank test above
and this extension measure algebraic consistency, not prime yield.
Use the corresponding exponent congruences and generalized CRT to
test whether any \(37\le t\le335544320\) could have a representation
within budget. Report all exceptions. The eight orders were selected
from small primes for their combined period and manageable divisor search.
Reject this representation if no such time exists. This does not
restrict arbitrary compressed formulas or a group missing the witnesses.

**Observed deficiency and follow-up fixed before taking more rows.**
The 59 matrix had rank 96. The other seven were invertible. The seven
constraints alone leave 70 possible late positions in five windows
of length 14, separated by 61,785,360 steps. Preserve this result.
Append the next single distinct admissible witness in the (53,59)
progression. Test whether it raises rank to 97. Require a checked
left inverse, and rerun the bounded CRT calculation on every full-rank
field. Use only these 389 explicit composites in this refinement.

### Symbolic exponents · refinement fixed before adding two more rows

The 389 supplied factors gave full dyadic rank including \(x\) and
the quartic sign of 2. The joint modulus for every small-prime exponent
is already larger than \(2^{68}\). Test a symbolic product allowing
each \(|e_p|<2^{64}\), with no restriction on \(f\). This is a larger
class than the 16 GiB literal coefficient. Test every \(64\le t\le
335544320\). Retain the 389-row file unchanged. For a small signed
representative of \(2^{t-23}\), use the auxiliary modulus

\[
R=2^{48}-1=9\cdot5\cdot7\cdot13\cdot17\cdot97\cdot241\cdot257\cdot673.
\]

Inspection found that orders of 3 at the original divisors already
cover all these prime powers except 257 and 673. For each missing
prime \(\ell\), try increasing \(j\le4096\) with
\(q=1+2^{23}\ell j>2^{38}\). Require a proved prime, a nontrivial
\(\ell\)-th symbol of 3, and a fresh screened base in the same pool
using the original root walk. Take the first admissible pair. If
either search fails, report the gap. Otherwise combine the balanced
residues modulo \(R\) with the measured period at the original eight
primes. Check the last allowed time, first forbidden time, negative
exponents and a periodic alias beyond the target interval. Require
an independent check of the added factors and the order argument.

## What a common checkpoint would save

Write \(D=2d=2^{23}\). Each prime divisor of \(N\) is 1 modulo
\(D\), so all generators are units. We have \(N\equiv5\bmod12\)
and hence \((3/N)=-1\). The [Proth proof](structure.md) can use the
common squares of 3 through \(t=40d-1=167772159\) followed by the
candidate-specific exponent \(r^d\). A small product representing a
late state on **every** member would offer a possible way to bypass
the common part. Even the ideal removal of this prefix leaves roughly
half the squarings for ordinary separate suffixes. The longer interval
through 335544320 also tests possible continued squares of 3. Those
are not the successive states of the candidate-specific suffix.

## Testing without any large factor

Use the oriented symbol in [character.md](character.md). Write
\(L_x(a)\bmod D\) for the sum of the local logarithms at order \(D\),
weighted by the valuations in \(N\). Raising each local equation to
\(D/m\) shows that reduction of \(L_x(a)\) modulo \(m\mid D\)
gives the order-\(m\) code. The codes of \(-1,2,x\) vanish here.
The code modulo 2 is the Jacobi sign in additive notation.

For the higher orders needed here \(p\equiv1\bmod m\). Set
\(y=x^{D/m}\), \(\beta=1-y\zeta_m^{-1}\). Its norm is \(N\) and
\(\zeta_m\mapsto y\) in the quotient by \(\beta\). At 2 the element
\(\beta\) is an \(m\)-th power by the repeated Hensel lifting in
the earlier proof, since \(4m\mid y\). Applying Hilbert reciprocity
to \(p,\beta\) leaves only the places over \(p\) and over \(N\).
The tame formula has opposite signs on these two sets. For a
primitive \(m\)-th root \(z\bmod p\), the place mapping \(\zeta_m\)
to \(z^c\) needs exponent \(c^{-1}\bmod m\) to return to the fixed
orientation. Therefore

\[
 z^{L_x(p)}=\prod_{c\ {\rm odd}\bmod m}
 (1-yz^{-c})^{((p-1)/m)(c^{-1}\bmod m)}\pmod p .
\]

At \(m=2\) this also follows from quadratic reciprocity. All the
signs used here are invariant under reversing the orientation.
Enumerating every allowed \(x\bmod p\) gives the first nonconstant
or nonzero sign at \(m_p=2\), except for \(17,97,193,257\), where
the orders are \(8,4,8,128\). The sign of 3 is always negative.
For 17 and 257 the higher sign is negative exactly on nonzero inputs.
For 97 and 193 it is negative exactly on nonzero noncubes.

| Input block | Ordinary 92 columns | All 96 normalized columns |
| --- | ---: | ---: |
| 192 smallest survivors | 92 | 96 |
| 192 largest survivors | 92 | 95 |
| Union | 92 | 96 |
| Union and three added inputs | 92 | 96 |

The high block has the relation \(3,257\). This prevents claiming
full rank there. The two procedures agreed on the columns and ranks.
Each \(L_x(p)\) is divisible by \(m_p/2\). On a full-rank block the
matrix of \(L_x(p)/(m_p/2)\) has a square minor odd in determinant,
so any chosen integral lifts give an invertible minor modulo \(D\).
With \(\Delta_p=e_p-{\bf1}_{p=3}2^t\), multiplicativity gives

\[
 \sum_p L_x(p)\Delta_p=0\bmod D
 \quad\Longrightarrow\quad (2D/m_p)\mid\Delta_p
 \quad\text{for every odd }p.
\]

For \(t\ge23\) the smallest nonzero odd contribution to log base two
of numerator or denominator is \(2^{17}\log_2 257>1049313\).
The additional \(r=1061832137632,\ q=275037290497\) has
\(x^d=-1\bmod q\) and \(2,x,-1\) cubic residues while 3 is a
noncube. Thus a product with no odd generator cannot work on the
augmented block. This intermediate bound alone still permits many
products within memory.

Thirteen verified local prime divisors in the degree-16 controls
gave 6,215 correct reductions. At degree 64 the first 86 inputs gave
zero primes. The extended set of 341 gave seven Proth primes and
154 direct symbol checks, all in agreement.

## Stronger test using explicit factors

The [ordered rows](smooth_certificates.txt) store \(q,a,x\) for the
original 389 factors, with SHA-256
**79efe2292b878364170cd3a23927e22caec25f1c4661a5fd5b75a2381bbe12ba**.
The blocks have 97, 97, 97 and 98 rows. The generator proves each
\(q\) by Pocklington with known factor \(D\ell_1\ell_2>\sqrt q\)
of \(q-1\). The independent check uses \(D^2>q\) and
\(a^{(q-1)/2}=-1\bmod q\), sufficient by Proth. Each \(q\) divides
the corresponding \(N\), and each \(x\) passes the original screens.
All these inputs are therefore proved composites.

Absorb the common sign into \(f\) using \(x^d=-1\). For each prime
\(\ell\) in a block, raise the proposed representation to
\((q-1)/\ell\) modulo \(q\). This kills \(x\). Take logarithms in
the order-\(\ell\) subgroup, obtaining 97 linear columns for the
primes from 2 to 509. The first seven full ranks and the rank
96 at 59 gave the 84 possible pairs in the protocol, including 14
early pairs. The next row \(q=38454905798657\) raised the last
rank to 97. Exact multiplication by the computed left inverses
and an independent row elimination both give

\[
 P=31\cdot97\cdot37\cdot83\cdot47\cdot71\cdot53\cdot59
 =96360120061103,\qquad P\mid\Delta_p \quad(p\le509).
\]

For the dyadic test, take logs modulo \(q-1\) relative to any
primitive root at each \(q\). Reduce the equations modulo \(D\).
The log of 2 is even since \(q=1\bmod8\). Divide that **column**
by two and multiply its unknown by two. The binary entries are
the Legendre signs of \(x\) and the 96 odd primes, and the quartic
sign \(2^{(q-1)/4}\). A rank of 98 means an odd minor, hence

\[
 D\mid f,\qquad D\mid\Delta_p\ (p\text{ odd}),\qquad
 (D/2)\mid e_2.
\]

Consequently all exponents other than \(e_3\) vanish under a strict
\(2^{68}\) magnitude bound, since \(PD/2=404163637012764557312\).
Also \(x^f=1\). For a 16 GiB literal reduced fraction, each
\(|e_p|<2^{37}\) by unique factorization. For \(t\ge23\) put
\(e_3=Dz\). Enumerating \(|z|<2^{14}\) and solving
\(z=2^{t-23}\bmod P\) gives precisely \(t=23,\ldots,36\) in the
time range. These are attained by the original power itself.
The independent implementation lifted the orbit of 2 in stages.

## Two more factors rule out machine-word shortcuts

The remaining equation for each supplied factor is
\({\rm ord}_q(3)\mid e_3-2^t\). A prime power \(p^v\mid q-1\)
divides that order if \(3^{(q-1)/p}\ne1\bmod q\). The following
two fresh rows supply the missing factors of \(R\). All earlier
in-range progression entries fail the base-2 Fermat check.

| \(\ell\) | \(j\) | \(q\) | \(a\) | \(x\) |
| ---: | ---: | ---: | ---: | ---: |
| 257 | 132 | 284575137793 | 5 | 998838323123962494582784 |
| 673 | 62 | 350023057409 | 3 | 1200937358525370455818240 |

The exact lcm of the 391 orders of 3 is divisible by \(R\).
For \(|e_p|<2^{64}\), we have \(|z|<2^{41}\). Writing
\(k=(t-23)\bmod48\) gives \(z=2^k\bmod R\). The sole negative
balanced representative among the 48 powers is \(1-2^{47}\),
too large in magnitude. Thus \(z=2^k\) as an integer with \(k\le40\).
The order of 2 modulo \(P\) is 1,791,775,440 by taking the lcm of
the eight individual orders. Hence \(t-23=k\) throughout the range.
The last feasible time is 63. This argument also proves the
corresponding cutoff at 67 for a 68-bit bound. Adding the period
repeats the two necessary congruences outside the time range but
fails at other factors in the supplied rows.

**Post-hoc strengthening, independently checked.** Once \(x^f=1\),
the 200 original rows with \(2^{24}\mid q-1\) have full rank 97
on the remaining columns. The odd discrepancies are multiples of
\(P2^{24}>2^{70}\). Under a strict 70-bit bound this leaves only
2 and 3. Among the 95 rows with \(2^{25}\mid q-1\) the entire matrix
has rank 94, but those two columns have rank two. It follows that
\(P2^{24}\mid e_2\) and \(2^{25}\mid\Delta_3\). The same argument
with \(z=e_3/2^{25}\), \(|z|<2^{45}\), excludes every
\(70\le t\le335544320\). Time 69 is attained by \(e_3=2^{69}\).

## Cost, scope and reproduction

The interval contains 183,251,937,962 bases with \(3\nmid r\).
Subtracting the earlier upper bound on **all** trial eliminations
and all 609 perfect powers leaves at least 95,280,605,257. Removing
the 391 known composites saves at most 4.104 parts per billion of
uniform full tests. Even sieving by all 391 factors removes at most
\(391d\) inputs since \(q>2^{38}\), under 1.722% of survivors.
That would improve yield by at most 1.01752× before its cost.
No prime is lost to a verified divisor. These constructed examples
test an identity on a specified group. Dropping even a few witnesses,
using other generators or allowing different exponents per group
requires a new argument. There are no fitted scores or prime-yield
estimates from these selected composites.

Under the [same conditional density and throughput](structure.md)
after restricting \(3\nmid r\), the median remains 3,418,623–3,436,451
Proth tests plus one replay, or 244,549–245,824 T4-years. Sampling
eligible \(r\) without replacement takes at most 6,609,282 raw inputs
in expectation for the upper test count by the finite survivor bound.
Direct trial screening can then cost up to 371,216,932,812 small
modular squarings in expectation, before extra factors, setup, I/O
and retries. Target Proth speed and conditional density are unmeasured.

Run each file with Python 3.14.6 and the default arguments, using
NumPy 2.5.1 for the two matrix experiments. The runs on the Apple M4
used no GPU.

| Command | Wall s | CPU s | Peak MiB |
| --- | ---: | ---: | ---: |
| [python3 -B smooth.py](smooth.py) | 12.46 | 4.84 | 20.9 |
| [python3 -B smooth_witness.py](smooth_witness.py) | 2.88 | 2.66 | 36.7 |
| [python3 -B smooth_exponents.py](smooth_exponents.py) | 0.30 | 0.26 | 41.5 |
| [python3 -B smooth_check.py](smooth_check.py) | 1.76 | 1.73 | 15.9 |
