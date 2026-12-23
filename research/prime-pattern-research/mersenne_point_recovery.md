# Recovering a failed group of proof points

The [local replay](mersenne_point_recovery.py) narrows
a failed group to **at most six suspect spans** using
\(2\log_2 H+1\) additional product registers. A suspect
is a span whose endpoint could be wrong **relative to
the recorded seed of that span**. An early bad seed can
still invalidate the entire rest of the computation.

Use the same [group acceptance checks](mersenne_direct_checks.md#checking-multiple-proof-points-together).
The following procedure runs after a rejection. It
requires a trusted start, immutable samples and point
metadata, and reliable recovery arithmetic. At most two
sample transitions in the group can be faulty. During
diagnosis, faults in the retained products or comparisons
may spoil all information from one of the three channels
\(k=0,1,2\). The other two must be intact. For the earlier
acceptance test the original one-row limit still applies.

## What to keep

Number the \(H=2^d\) spans from zero. Keep the original
group products available until acceptance. As each span
ends, its interior product \(J_{i,k}\) is available.
Use the following three \(d\)-bit labels for span \(i\),
identifying the bits with \(x\in\mathbb F_{2^d}\).

\[
 c_0(x)=x,\qquad c_1(x)=x^3,\qquad c_2(x)=x+x^3 .
\]

Each channel uses the product over all spans and one
product per bit over spans whose label has that bit set.
For \(k=0\) the existing index masks supply the latter.
Add one all-span product, borrowing a span's \(J_{i,0}\)
from any participating ordinary row, including the parity
row for index zero. For each of \(k=1,2\), reuse the global
product and add \(d\) bit products. Keep the three channels
separate. An error in the borrowed product can affect only
channel zero. The original parity mask still participates
in the initial check.

Test the product of all saved boundaries, including the
seed, with a reliable GCD on rejection. If this fails,
fall back to a trusted start. A nontrivial divisor suffices
to certify a composite for screening. A final unit alone
does not suffice after a failed group. Modulo 14, with the
four spans used below, the sequence
\(3,9,7,7,7,7,9,9,9,9,11,11,11\)
has two wrong transitions. The first span passes every
local product comparison with the wrong endpoint 7
while the last endpoint 11 is invertible.

## Decoding the products

Re-evaluate the ordinary \(k=0\) comparisons and the
direct \(k=1,2\) comparisons from the stored products
and boundaries. For a subset \(S\), write
\(A=\prod_{i\in S}J_{i,k}\), \(Y=\prod_{i\in S}Y_i\) and
\(D=\prod_{i\in S} S_i^{2^{a_i+kn}}\), where \(S_i\)
is the recorded seed, \(Y_i\) the endpoint, \(a_i\)
the initial gap, \(n\) the common full-block count and
\(B\ge4\) the even block size. The pairs of operands are

\[
 (L,R)=
 \begin{cases}
 (AY,A^{2^B}D),&k=0,\\
 (Y,A^{2^B-2^k}D),&k=1,2.
 \end{cases}
\]

In each channel let \((U,V)\) be the all-span pair.
For each bit compare \(L=R\) and \(LV=RU\) modulo the
candidate. Call the bit split when **both** tests fail.

- With no split bits and \(U\ne V\), report a single
  label whose set bits are the failed \(L=R\) tests.
  Several spans can have this label.
- Otherwise report the XOR indicated by the split bits.
  Keep a zero XOR, which can represent a collision.

**Why this works.** When all samples are units the
comparison ratio is the product of the corresponding
[weighted error products](mersenne_geometric_checks.md#why-the-three-checks-work).
A correct span contributes one. With two active spans in
a channel, write their nonidentity contributions as
\(u,v\). A subset contributes one, \(u\), \(v\) or \(uv\).
Exactly the two single contributions differ from both
one and \(uv\), even if \(uv=1\). Split bits therefore
give the XOR of the labels. If the two labels coincide
and \(uv\ne1\), the single label reported covers both.

A nonunit interior with unit boundaries consumes both bad
transitions in a single span, one entering and one leaving.
In each intact direct channel that span's right side is a
nonunit and the left side is a unit. In channel zero any
subset including that span has its operand pair times a
common unit from the other spans. This preserves both
equality and cross-product comparisons without division.
A blind ordinary row in this case still leaves an intact
direct channel in every intact pair.

**Decoding one intact pair of channels.** If either channel
reports a single label, intersect the preimages of all
single labels in the pair. If both errors are in one span,
a wrong local endpoint must affect at least one of the
two channels by the geometric recurrence. If errors are in
distinct spans, each wrong local endpoint contributes a
nonidentity value to *every* intact channel. Indeed,
\(e^{2^{kr}}=1\) would imply \(e^{2^{Br}}=1\) for a
single error \(e\) with \(r\) transitions left.

When both channels report XORs, a wrong endpoint requires
two contributing spans in both channels, allowing a label
collision in one. Recover the missing XOR by adding the two
known ones in characteristic two. For \(a=x+y\ne0\) and
\(b=x^3+y^3\), the identity \(b=a^3+axy\) fixes \(xy\).
The two indices are the unique unordered pair with that
sum and product. The code scans the \(H/2\) pairs with
the proposed first XOR and checks the second. Inconsistent
reports yield an empty set for that pair of channels.

**Bound.** Use the same frozen signal from each channel
in both pairings. Take the union over all three pairs.
At least one pair is intact. Each individual label has
at most three preimages, and two labels together determine
an index. With zero single-label reports the union contains
at most three pairs. With one such report it contains one
preimage and one pair. With two it is inside the union
of two preimages. With three, each pair contributes at
most one span. The upper bound is therefore six.
At \(H=8\), the three XORs \(2,3,6\) yield the possible
pairs \(\{0,2\},\{5,7\},\{3,6\}\) in the chosen basis.
This example allows one arbitrarily corrupted channel
report. A single damaged hardware register can have more
restricted effects.

## Reusing the suffix

Walk forward from the trusted start, replaying every
flagged span. For a span outside the list, the old endpoint
\(Y=S^{2^L}\) is correct relative to its old seed \(S\).
Check the following relations on the **actual** repaired
seed \(C\) before reusing a result.

| Seed relation | Correct endpoint |
|---|---|
| \(C=\pm S\) | \(Y\) |
| \(C=S^2\) | \(Y^2\) |
| \(C=\pm2^u S\bmod(2^p-1)\) | \(2^{u2^L\bmod p}Y\) |

The last rule is a cyclic rotation. Try signed shifts
of 1, 32 or 64 bits and carry the resulting shift to
the next boundary, checking the relation again. If no
rule applies, replay from \(C\). Reset any shift hint
after a replay. Induction then certifies every output
provided the replay itself is reliable. The reference
uses direct modular powers for that operation.

A 16-span example modulo 8191 needed one full span replay
after a boundary sign change, a one-bit rotation or a
skipped square, in separate runs. Resetting that boundary
to 1 left every later recorded value at 1. Every subsequent
span passed against its recorded seed, and all 16 spans
had to be replayed.

## Controls

For four spans of three transitions each, \(B=4\),
\(a=(1,4,2,3)\), start at 3 modulo 5, 8, 14 or 25.
Enumerate zero, one or two faulty transitions, each
replacing the correct next value by any other residue.

| Quantity | Count |
|---|---:|
| Trajectories | 54,040 |
| All boundaries invertible | 29,044 |
| Of these, nonunit interiors | 2,016 |
| Zero, one or two wrong local endpoints | 1,684 / 10,632 / 16,728 |
| Pairwise coverage checks | 87,132 |
| Missed wrong local endpoints | 0 |

Independent JavaScript BigInt enumeration gave the same
counts and candidate-set histogram. The union sizes
0 through 4 occurred 36, 5,500, 11,284, 10,738 and
1,486 times. The list can include every span in a small
group. The Python replay restored all 54,040 trajectories
including the fallback when any boundary failed the unit
test.

The decoder also passed 4,272 retained-product substitutions
on groups of 8 and 16 with two wrong boundary signs.
Exhausting all 36,864 signal triples for those group sizes
gave a maximum of six suspects. The label property held
for 698,026 distinct span pairs over nine group sizes,
4 through 1,024. With the actual first eight or all 1,024
native proof gaps at \(p=389151821\), independent powers
modulo 1,000,003 supplied the sampled states. Two boundary
sign flips in each trial led to exactly two replays.

## Cost of a rejected group

Freeze the [previous group spacings](mersenne_direct_checks.md#arithmetic-and-retry-tradeoff)
at \(p=389151821\). Preallocate at most \(2d+1\) extra
registers. One 10M register in the T4 representation
uses 80 MiB. A group of eight needs at most 560 MiB extra,
and a group of 1,024 needs at most 1,680 MiB. Neither
figure includes the main and normal check buffers or
temporary proof files. For each new stream with \(m\)
members copy its first product and then use \(m-1\)
multiplications. The failure path additionally checks
units once, reconstructs all three channels, compares
their operands by cross products and tries the seed
relations.

Use the previous 10M price of 7.668015 ms per main
square, 1.5 squares per product and 196.405 s per GCD.
Charge one second per boundary read including repeated
reads by the diagnosis rows. Assume the extra product
registers fit on the device. Copies, rotation and memory
pressure still need measurement. An isolated persistent
fault requires replay starting at the suspect span.
With just one erroneous transition, a wrong local
endpoint makes all three channels report a single label
and every pair identifies the right span. Assume its
location is uniform and checks are intact on this path.

Let \(x\) denote the Poisson mean per individual span.
Use \(C\) for one individually checked span, \(G\) for
the entire first grouped pass and \(A\) for one audit.
Charge any rejected group the audit and a fallback to
individual checks. Model the no-event and one-event
probabilities as \(P_0=e^{-Hx}\) and \(P_1=HxP_0\).
For one persistent event charge \(m=(H+1)/2\) spans
replayed on average. For the favorable case of a
transportable error charge \(m=1\). Price every multiple
event as a full fallback. Then expected costs are

\[
 T_{\rm individual}=HC e^x,\qquad
 T_{\rm group}=G+(1-P_0)A+
        \left[mP_1+H(1-P_0-P_1)\right]C e^x .
\]

The time model assumes detection whenever replay is
needed. The mathematical guarantee covers at most two
transition faults per group. Higher counts can escape
the original test. A production fault distribution,
reliability of the provisional state and independent
verification costs are still needed.

| Spans | Extra products | Audit seconds | Clean saving | Persistent break-even | Transportable break-even |
|---:|---:|---:|---:|---:|---:|
| 4 | 6 | 370 | 0.428% | 144M | 18.5M |
| 8 | 23 | 559 | 0.656% | 214M | 28.3M |
| 16 | 67 | 866 | 0.853% | 347M | 48.6M |
| 64 | 427 | 2,729 | 1.115% | 1.10B | 168M |
| 1,024 | 11,179 | 43,485 | 1.381% | 14.47B | 2.41B |

The last two columns give mean main steps between faults
for a tie with individual checks. Counting a full group
retry without this diagnostic put the eight-span threshold
at 404 million. It falls to 214 million for a persistent
fault under the new model. At one such event per 500
million steps, eight spans give the best modeled saving
among the tested groups, **0.375%** (1.0038×). At 100
million, individual checks win. Independent summation of
the expected charges reproduced the table thresholds.

These comparisons cover the same Mersenne main loop
and its checks. The benefit would overlap the earlier
verification prices. Current data do not establish the
event rate or the mix of errors eligible for transport.
The low-priority M4 replay took 1.55 s wall, 1.42 s user
CPU and 27,656,192 bytes peak RSS.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_point_recovery.py
~~~
