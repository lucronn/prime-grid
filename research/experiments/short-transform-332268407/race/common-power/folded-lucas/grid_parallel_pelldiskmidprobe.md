# Searching with individual coefficients of the paired series

A search can stop after at most **94 individual coefficient queries** and
one proof attempt. Its lower estimate for selecting a prime is 50.0209%
under the conditional moment assumptions below. These are unverified
assumptions about the arithmetic of this fixed grid. The estimate
excludes computing time, proof reliability, priority and publication.

The queries use the original [paired series V](grid_parallel_pelldiskmid.md#the-decoder-input).
They require neither a user-chosen subset mask on the source nor all
134,217,728 coefficients. Generating even the first answer at prize depth
remains open. Any improvement in the number of requested outputs has to
be checked against the work of generating them.

[Replay and search](grid_parallel_pelldiskmidprobe.py) ·
[Packed row calculation](grid_parallel_pelldiskseries.cpp) ·
[Lower table construction](grid_parallel_pelldiskmidrow.md) ·
[Full reconstruction](grid_parallel_pelldiskmidunit.md) ·
[Limits of explicit geometric enumeration](grid_parallel_pelldiskmidgeo.md)

## Applying old records to the new grid

Take \(q=332192808,\ H=2^{27}\), and
\(N_\pm(\ell)=1+2^q(4\ell\pm1)\) for \(1\le\ell<H\).
The [trial screen](grid_parallel_pelldiskmid.md#pairing-and-screening)
through \(T=71582789\) leaves 16,666,339 numbers. I reused the moduli
from [six earlier archives](grid_parallel_identities.md) on these survivors.

For each distinct archived modulus \(p>T\) within a file, solve
\(k=-2^{-q}\bmod p\). Start at the least positive odd representative,
advance by \(2p\) and strike the odd multipliers from 3 through \(4H-3\).
Four lifts suffice since \(8T>4H\). At small moduli the implementation
uses modular halving after squaring. For every strike on a survivor it
recomputes \(1+k2^q\) modulo p by positive powering. The archives have
overlapping moduli, so the attribution follows the replay order.

| Archive | Distinct moduli above T | Newly excluded |
|---|---:|---:|
| Aggregate | 317,147 | 28,425 |
| Paired | 1,814,460 | 79,007 |
| Eta through 30 bits | 401,965 | 100,351 |
| Eta through 31 bits | 178,659 | 43,923 |
| Eta through 34 bits | 485,599 | 115,736 |
| Norm grid | 1,533,549 | 142,367 |
| Total new exclusions | | 509,809 |

This leaves 16,156,530 trial survivors. Set aside proper powers of
\(N-1\) and require a certified zero mark at the other sign.
The [odd-valuation screen](grid_parallel_pelldiskmidunit.md#which-samples-to-supply)
checks every prime through 65,536. Its additional nonsquare tests allow
more partners to be certified, including ones with a prime divisor
congruent to one modulo eight. There are now **14,646,630 eligible
numbers**, comprising 7,331,603 minus and 7,315,027 plus. Every one has
a Jacobi-negative prime base at most 107. The eligibility mask with
the earlier packing has SHA-256
d81c6fe1d20a60d185e348ba7e7c515196e269f8ec8ffa552907f831d508660a.

## How an isolated mark locates itself

Over the binary field write \(m_\ell\) for the XOR of the two positive
\(x^2+8y^2\) representation counts modulo two. Include the auxiliary
position zero as in the paired calculation. For
\(\psi(z)=\sum_{i\ge0}z^{i(i+1)/2}\), \(\Delta(z)=z\psi(z)^8\) we have
\[
 V(\Delta(z))=\sum_{\ell<H}m_\ell z^\ell\bmod z^H,\qquad
 V_j=\bigoplus_{\ell\le j}m_\ell[z^{j-\ell}]\psi(z)^{-8j}.
\]
The second identity follows by substituting \(\Delta\) in the formal
residue for coefficient j, since \(z\Delta'/\Delta=1\).

Use twenty disjoint groups given by \(s=0,1,2,3,4\) and
\(a=2041,2043,2045,2047\). A group consists of the \(B=H/2^{s+3}\)
positions \(\ell\equiv-2^s a\bmod 2^{s+3}\).
With \(D=8192\), query the indices
\[
 j_i=H-2^s(a+iD),\qquad 0\le i<32.
\]
Only this group can contribute since \(\nu_2(j_i)=s\).
The last 255 positions in the group exceed \(j_0\) and have zero
response. For the others put \(\ell=H-2^s(a+8n)>0\), with \(n\ge0\).
The 32-bit response to a single mark there, in increasing bit order, is
\[
 \boxed{\quad C_i(n)=[z^{n-iD/8}]\psi(z)^{a+iD}.\quad}
\]
Indeed the factor \(\psi^{-8H}\) is one through the required precision.
Frobenius divides all remaining exponents by \(8\cdot2^s\).
Negative indices give zero. Every group with the same a therefore
uses a prefix of a single array. Start at \(\psi^a\) and multiply by
\(z^{D/8}\psi(z^D)\) once per extra row.

A nonzero word occurring exactly once among **all** positions of
the group identifies a unique possible single source. An eligible
source has its sign fixed by the partner screen. Sorting found the
duplicate words. Counting equal entries by binary search for every
eligible source independently checked the totals.

| s | Eligible up to the largest query | Unique nonzero word | Also nonzero in first four bits |
|---:|---:|---:|---:|
| 0 | 7,324,412 | 7,290,418 | 6,834,523 |
| 1 | 3,660,036 | 3,647,409 | 3,419,313 |
| 2 | 1,831,005 | 1,823,609 | 1,710,194 |
| 3 | 915,274 | 909,320 | 852,544 |
| 4 | 457,694 | 451,968 | 423,557 |
| Total | 14,188,421 | 14,122,724 | 13,240,131 |

This counts potential single sources across all groups. A particular
schedule can skip groups and can use other prefix lengths. Several
simultaneous marks give the XOR of their words.

## Choosing which coefficients to request

Visit s in decreasing order and a in increasing order. For a group
either skip it or read the first \(d\in\{1,\dots,8\}\) bits. On an
all-zero prefix continue to the next group. Otherwise read the rest of
the 32 bits. If exactly one position has that word and it is eligible,
attempt the [Proth proof](grid_parallel_pelldiskmid.md#proving-a-selected-number)
on its surviving sign and stop. Otherwise continue. A decision to start
a group requires at least 32 reads left.

For a given d let R count positions with nonzero prefix. Let G count
eligible positions with that prefix condition and a unique full word.
The following assumptions must hold **conditional on reaching the
group with the corresponding remaining budget**. Only states reached
with positive probability matter. Let Y count all marked signs among
the \(2B\) numbers of the group, including ineligible positions, and
X count primes among the G. Write \(u=2B\rho,\ t=2R\rho\).

* Assume \(E X\ge110G/10^9\) and \(E[X(Y-1)]\le u E X\).
* Assume \(E[Y(Y-1)]\le u^2\) and that the expected number of marked
  signs on the R positions is at most t.
* Assume the expected number of composite marks on the G eligible
  signs is at most \(\delta_G=G\,\delta_1\). Here \(\delta_1\) is
  the [large-square allowance](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
  per trial survivor. The unrounded value is used in the calculation.

These local assumptions differ from the [aggregate count model](grid_parallel_pelldiskmid.md#chance-of-selecting-a-prime-with-one-proof).
For scale, the rough-number heuristic after trial division gives
about 140 primes per billion survivors. Before screening, an odd
number near this size has heuristic prime rate \(2/(q\log 2)\).
Counting prime times odd square as well gives the reference rate
\((\pi^2/8)2/(q\log 2)\), about 10.72 per billion. Neither heuristic
verifies conditional moments for specific positions or histories.

The probability of a correct proposal in this group is at least
\(g=(110G/10^9)(1-u)\), since the singleton event
\(X=Y=1\) has probability at least \(E X-E[X(Y-1)]\).
A wrong proposal requires two or more marked signs or a marked
eligible composite. Its probability is at most
\(f=u^2/2+\delta_G\). Any nonzero prefix requires at least one
marked sign on its support, so its probability is at most t.

Let \(L_i(b)\) be the lower estimate at group i with b reads left.
It is zero after the last group. Compare skipping with every permitted
prefix length using \(L=L_{i+1}\):
\[
 L_i(b)=\max\left\{L(b),\
 \max_d\big(g+(1-t)L(b-d)+(t-g-f)L(b-32)\big)\right\}.
\]
The replay verifies \(g+f\le t<1\) and monotonicity in budget.
Indeed the expected next value, assigning one for a correct stop and
zero for a wrong stop, increases with correct-stop probability, decreases
with wrong-stop probability, and decreases with trigger probability
because \(L(b-d)\ge L(b-32)\). The displayed update uses their
conservative bounds. Summing these one-step inequalities weighted by
the probability of reaching each state gives the starting guarantee.
This allows multiple histories to reach the same state.

| \(\rho\) per billion | First budget with bound at least 50% | Bound there | 100 reads | 128 reads |
|---:|---:|---:|---:|---:|
| 11 | 86 | 50.2978% | 54.2165% | 58.9102% |
| 12 | 94 | 50.0209% | 51.2734% | 56.2209% |
| 13 | 108 | 50.0555% | 48.4617% | 53.6023% |
| 14 | 122 | 50.0355% | 45.8244% | 51.0823% |
| 15 | 137 | 50.0585% | 43.3746% | 48.6790% |

Percentages round down. The threshold applies to this group order,
query family and lower-bound recursion. At \(\rho=12/10^9\), the
bound with 93 reads is 49.8049%. The 94-read plan reaches 257
distinct states including 30 terminal budgets.

## What the experiments measured

The [replay](grid_parallel_pelldiskmidprobe.py) generates four
32-bit word tables with \(2^{24}\) entries each. They occupy 256 MiB.
On one low-priority CPU run construction and classification together
took 11.25 seconds, excluding the sieve and proof. These are response
tables for hypothetical single marks.

At \(H=4096,\ q=3,4,5,6,7\), the experiment generated V from the
actual two sections of \(f\Psi\). All 1,920 sampled coefficients
agreed with XORs of the response tables using directly counted marks.
For example, generation took 8.06 ms at \(q=3\) and 75.88 ms at
\(q=7\) on one replay. The [shorter calculation](grid_parallel_pelldiskmidrow.md#reduced-results)
at \(q=14,\ H=16\) took 1.881 ms including decoding against 27.133 ms
for the full table and 0.118 ms for the ordinary sieve. The
[geometric method](grid_parallel_pelldiskmidgeo.md) also lost to
direct tests on all four reduced grids.

At full width, independent inverse composition reproduced all 640
coefficients on a supplied pattern. A simulated isolated mark yielded
the supplied multiplier 534,471,583 in 34 reads. The experiment also
found an explicit ambiguity in the group \(s=3,a=2041\). Putting
marks at positions 134,134,520 and 133,649,272 gave the same word
0x0000010b as one mark at 133,651,384. Both input positions pass the
small parity screen on at least one side. This tests the decoder's
response to supplied bits. The actual marks of those numbers are unknown.

## The first unresolved calculation

With \(\rho=12/10^9\) and 94 reads, the first group uses \(s=3\),
\(a=2041\), \(d=2\). The two coefficients are
\(V_{134201400}, V_{134135864}\). In the notation of the
[paired section](grid_parallel_pelldiskmid.md#the-decoder-input),
\(K=2^{q-3},\ z(t)=t/\Psi(t)^8\), these are each a single coefficient
\[
 [t^{Kk}]\, f(t)\Psi(t)^{1+8K}(1+z(t))^{2K},
 \qquad k=536805601,\ 536543457\quad\text{respectively}.
\]
The first word bit has 1,048,713 pair positions in its support.
The two bits together see 1,572,853 positions. Of these, 171,044
are eligible and have unique full words. After applying the small
parity screen through 65,536 to both signs, the two sums still contain
262,566 and 261,719 individual terms respectively. An archive record
proving compositeness alone cannot set a representation parity to zero.

The [stronger valuation and nonsquare checks](grid_parallel_pelldiskmidfirst.md)
reduce the two sums to 156,740 and 156,300 terms, with 78,385 in
common. The counts and the schedule above use the earlier screen.

The [shorter tower](grid_parallel_pelldiskmidrow.md#prefix-equality-and-a-shorter-calculation)
also gives a formal cost bound here. At its cut the largest label
in each query is \(j_i\) itself, by the unit constant term. Thus
with \(N=2^{166096388}(4j_i+1)\), the same leading-term argument
gives at least \(N/2+1>2^{166096415}\) distinct monomial inputs for
either unrestricted query. Listing these inputs cannot meet the
budget. This counts formal inputs treated as independent and allows
a calculation using the specific correlations in \(f\Psi\).

If the proof and independent check average \(\tau\) seconds per update,
the available average seconds per query on the 94-read path are at most
\[
 (31{,}536{,}000-415{,}258{,}400\tau)/94
\]
before setup, I/O and selection overhead. At an illustrative 40 ms per
update that is about 158,784 seconds per query. Neither the T4 update
time nor a feasible prize-depth coefficient generator has been established.
