# What survives in the first two coefficient queries?

The [94-query schedule](grid_parallel_pelldiskmidprobe.md#the-first-unresolved-calculation)
starts with two bits. Using the full trial interval and six earlier archives
certifies zero on **158,483 of the 393,138 distinct terms** left by the
smaller screen. **234,655 terms remain unresolved**, of which 189,645
are still possible primes. The coefficients themselves remain unknown.
The 40.31% reduction measures terms in these two sums. The runtime of
an algorithm for computing the sums at prize size remains open.

[Certificate replay](grid_parallel_pelldiskmidfirst.py) ·
[Independent count](grid_parallel_pelldiskmidfirstcheck.py) ·
[Paired series](grid_parallel_pelldiskmid.md#the-decoder-input) ·
[Faber expansion](grid_parallel_pelldiskmidfaber.md)

## Exact counts at prize size

Set \(q=332192808,\ H=2^{27},\ \ell=H-8-64i\) with
\(0\le i<2^{21}\), and use both \(k=4\ell\pm1\).
Each individual term is the parity of the count of positive solutions
of \(x^2+8y^2=N_k=1+2^q k\). We count signed inputs once each in the
union even if they appear in both rows. The first 255 pairs in this
descending order have zero weight in both queries.

| Remaining parity terms | \(V_{134201400}\) | \(V_{134135864}\) | Shared | Union |
|---|---:|---:|---:|---:|
| Through 65,536 | 262,566 | 261,719 | 131,147 | 393,138 |
| Through 71,582,789 | 161,125 | 160,721 | 80,534 | 241,312 |
| Including six archives | 156,740 | 156,300 | 78,385 | 234,655 |
| Of these, possible primes | 126,524 | 126,484 | 63,363 | 189,645 |

A known composite can still supply a one. The [representation criterion](grid_parallel_pelldisklog.md#compressing-the-marks)
requires \(N_k=P u^2\) with P prime, \(P\equiv1\bmod8\) and
\(v_P(u)\) even. Each odd valuation at a checked prime p forces
\(P=p\) for a mark. If \(p\equiv1\bmod8\), the replay finds a prime
r for which \(pN_k\) is a quadratic nonresidue. This rules out
\(pN_k=(pu)^2\). The largest witness modulus needed was 97.
There are 45,010 known composites still contributing unknown terms.

For each \(k=k_0-256i\), hits at an odd prime power m have
\(i=(k_0+2^{-q})/256\bmod m\). The replay checks the small roots by
positive powering and toggles each valuation once per power. At larger
moduli it checks each hit on a live term directly, starting modulo
\(p^2\). Every archived prime used for such a hit passes a FLINT
primality check. The [archive list](grid_parallel_identities.py)
includes file fingerprints. The independent calculation works in
ascending order, generates the primes separately, builds the two
response rows by XOR shifts and checks all hits. It found three
even valuations above 65,536, at 109,847, 143,413 and 202,817.
Smaller primes 21,059, 401 and 13 respectively already certify zero
on those terms.

Both calculations agree on the full group of 4,194,304 signed labels.
In increasing order of \(\ell\), minus then plus, packed low bit first,
the SHA-256 digests are

| Mask after all archives | Count | SHA-256 |
|---|---:|---|
| Ordinary survivors | 252,478 | 431f2a73c0072c2482649fb13a9d5c810a8459c3f459c1dbbb0ef112d254c4c3 |
| Possible marks | 312,487 | d64ec93fa483106be060a2d986a0cb868aa240758a0ffeaf397957b8307829e4 |

For \(q=11,12\) the direct control counted representations at every
positive odd k below the first square and checked valuations through 97.
All 147 marks among 766 inputs survived. Of those marks 38 had a
known small divisor. A plain compositeness filter would lose all 38.

## What can cancel?

The first row alone has 78,355 exclusive terms, the second has 77,915,
and 78,385 appear in both. Taking the XOR cancels every shared term,
leaving 156,270. We still need one of the two original rows to recover
both answers. The cheapest invertible binary recombination by total
term occurrences reduces 313,040 to 312,570. Evaluating shared terms
once uses all 234,655 distinct inputs in any such basis. Every nonzero
two-bit column stays nonzero under an invertible matrix.

Two different labels cannot coincide after removing square divisors
down to a common squarefree part. Suppose \(N_k=d u^2\) and
\(N_{k'}=d v^2\) with d odd and squarefree. Then
\(2^q\mid(u-v)(u+v)\). For distinct positive odd u and v, exactly one
of the factors has valuation one, so the other is a nonzero multiple
of \(2^{q-1}\). Both absolute values are at most
\(u+v<2^{1+(q+29)/2}<2^{q-1}\), a contradiction. The reduced replay
also tests every pair of distinct labels within each control for a
square product. These arguments concern direct term reuse. They leave
open a formula evaluating many terms together.

## Cost of reading whole sections

The [four-form construction](grid_parallel_pelldiskmidtheta.md) groups
the terms by their powers of 3 and 5 and by residues of the remaining
number modulo 120. Each section is a progression from one product
of unary theta series. After the full screen, 199,691 of the 234,655
remaining terms are coprime to 15. The four forms contribute 59,563,
59,281, 57,646 and 58,165 unresolved terms in the order given there.

| Quantity for both queries together | Screen by 3 and 5 | Full screen |
|---|---:|---:|
| Requested terms | 1,966,594 | 234,655 |
| Sections with at least one requested term | 257 | 194 |
| Total positions if each such section is generated in full | 2,621,417 | 2,621,170 |

The 63 removed sections cover just 247 positions. Reading every
position in the remaining sections would save less than 0.01% of
the output length. This measures preassigned section lengths before
any trimming within a section. The [second dissection](grid_parallel_pelldiskmidjump.md)
also leaves a large weighted sum even though the number of nonzero
terms before weighting can be calculated compactly.

## How much of a single mark can we identify?

Using the new zero certificates on the opposite sign and excluding
proper powers of \(N_k-1\) gives 179,138 eligible signs visible in
the first two queries. Count a word as unique only when it has one
possible position among all positions still capable of a mark.

| Bits read on a trigger | Eligible targets with unique single-source words |
|---|---:|
| 20 | 133,864 |
| 22 | 166,120 |
| 24 | 175,332 |
| 26 | 177,594 |
| 28 | 178,164 |
| 30 | 178,301 |
| 32 | 178,328 |

The [previous calculation](grid_parallel_pelldiskmidprobe.md#the-first-unresolved-calculation)
gave 171,044 at 32 bits. These new counts apply to the first group.
The 94-query probability model still uses its original counts and
unverified assumptions.

The old example at \(\ell=133649272\) now has a certified zero on both
signs. A new example survives even among eligible targets with unique
32-bit words. Simulated marks at \(\ell=133710968,133589240\) give
\(\mathtt{0xc9}\oplus\mathtt{0xe3}=\mathtt{0x2a}\), the word for
\(\ell=133845944\). The three multipliers are 534,843,871, 534,356,961
and 535,383,775. Their true marks are unknown. An independent primality
proof remains essential.
