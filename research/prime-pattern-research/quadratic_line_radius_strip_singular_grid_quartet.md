# Removing the shared trace slice in four rows

## Protocol · 2026-12-19

Test the [transport](quadratic_line_radius_strip_singular_grid_transfer.md)
at a full period. Seek four **unshifted** cells
at depth 31, signed and split modulo nine, with an
odd ordinary parity after **all** proper lifts have
been removed. The two auxiliary heights should
both be prime. Require at least one intact quartet
above the size threshold via five disjoint copies.
Check the projected price including independent
replay and 75 reserve days at every height.

At \(R=2^{28}\) the pure period gives a shift of
\(2^{27}\) in \(n\). For \(59,61\) an equal upward
shift forces one auxiliary height divisible by
three. Instead try \(61,67\), congruent modulo
three and close enough to fit the upper price.
At each small seed take **all** positions with
\(W^2=1\bmod2^{31}\), test the true mark by exact
factorization and map to signed residues modulo 36.
Reject if the 67 seed cannot give an odd answer,
since the 61 seed is empty of marks there.

Take the first five consecutive qualifying primes
\(q\ne7\bmod24\) above \((2L+4096)/61\), where
\(L=332192807\), with \(61q+2^{27},67q+2^{27}\)
prime and the four size margins positive. Use a
rolling window and a cap of 100,000 integers.
Match the two lifted \(q\) slices at every signed
square class. Validate every trace map by a second
implementation, check distinct orders, and verify
the CRT orientations and size estimates. Keep all
successful classes. If the seed pretest fails or
the window is empty, try \(59,61\) with unequal
downward shifts \(2^{23},2^{24}\), charging all
additional cells. No sampled primality labels,
large powers or accelerator use.

## Secondary protocol after finding the quartets

The first successful five primes force two odd
quartets each. Test the stronger claim that at
least one of these ten odd parities has to survive
the restriction to \(w^2=1\bmod2^k\) because
of its signed mod-nine class. Use the [complete
deep lists](quadratic_line_radius_strip_singular_grid_deeppath.md)
at \(s=k+j,\ j=0,1,2,3\), and one further
refinement in the opposite direction at \(j=-1\).
Count each address in its actual class, using the
two representations of that class independently.
There are \(7\) unconditioned addresses at \(j=0\).
Also use \(j=-2\) as a fresh wider control.

Seek an exact counterexample to uniform preservation.
For each address try primes through \(2^{16}\).
A simple divisor with a nonsquare cofactor certifies
an ordinary zero. Use a second reduction modulo
the square of that divisor and an explicit quadratic
nonresidue test. Count any other position as
unresolved. Predict that at least one whole quartet
at \(j=0\) has no possible mark and that the union
of ten has at least one surviving address. Require
five empty quartets to guarantee a failure on a
wholly in-band quartet by the four-loss bound.
Do not use a surviving address as a positive label.
Record how many tests would still be necessary at
each refinement for exhaustive resolution.

The first ten quartets give three empty lists at
\(k\) and four at \(k+1\). The two shifted families
can share one size bound because
\(2(61q_{\min}+2^{27})-(67q_{\max}+2^{27})+2>2L\).
This is enough for \(k+1\). For a fresh test at
\(k\), use **every** admissible \(q\) from 10920000
through 10980000 inclusive within the original cap.
Check all three size bounds and require at least
four certified empty quartets, predicting at least
one failure on a wholly in-band collection. Report
all positions passing the same simple-divisor test,
including any surviving Mersenne positions. Reprice
the most expensive proof over the new band. No
increase of the sieve bound or label selection
based on these results.

Before running, direct substitution at the planned
endpoints gives a negative first margin,
\(61(2\cdot10920000-10980000)+2=662460002<2L\).
Raise the lower endpoint to **10940000**, which gives
664900002. Keep the other criteria.

## Two forced answers from a seed of even parity

Set \(D=2^{31},\ G=2^{27}\). At every height \(n\)
in the construction take \(w>0,\ w^2<2^{n+2}\)
prime to six, \(w^2=1\bmod D\). A signed class
is designated by the one representative
\(x=\pm w\bmod36\) with \(x=1\bmod4\). The six
possibilities are \(1,5,13,17,25,29\). Each
combines \(w^2\bmod9\) and the physical sign
\(\chi(w)=+1\) precisely at \(x=1\bmod3\).
The label is \(N=2^{n+2}-w^2\). Each parity is
the XOR of the ordinary marks \(\tau(N)/2\bmod2\).

Let \(C_n(x)\) denote this raw parity. For
\(n=2k+1,\ k\ge R+2\cdot31+6,\ R=2^{28}\),
the [period](quadratic_line_radius_strip_singular_grid_transfer.md)
at \(m=R/8\) gives
\[
                         C_n(x)=C_{n+G}(25x).
\]
Indeed the change in \(k\) is \(R/4=2^{26}\),
so the physical square class at nine is multiplied
by \(4^{2^{26}}=4\bmod9\). Multiplication by
25 preserves the sign and implements this change.
The dyadic class stays fixed. Here the period
eliminates all shifted dyadic cells.

At \(d=61,67\) generate every seed of square one
as \(W=2^{30}j\pm1\) within its size bound and
prime to six. There are 3 and 30 seeds respectively.
No 61-seed marks. Exactly two 67-seeds mark,
both proved prime:

| \(W\) | \(x\) | \(2^{69}-W^2\) |
| ---: | ---: | ---: |
| 8589934591 | 29 | 516508834081047314431 |
| 23622320129 | 5 | 32281802081747075071 |

Both have the same physical sign. Counting by
this sign alone gives zero. The mod-nine square
separates them. Factorization in the [main replay](quadratic_line_radius_strip_singular_grid_quartet.py)
agrees with the [independent certificate](quadratic_line_radius_strip_singular_grid_quartet_check.py),
which uses 27 valuation exclusions, four residual
cube bounds and two centered Lucas proofs.

### Cancellation and proof of exact order

Take prime \(q=2\bmod3\) with \(61q+G,67q+G\)
prime. All the multipliers \(q,61,67\) avoid
seven modulo 24, so the [lift](quadratic_line_radius_strip_singular_grid_order.md)
preserves every mark. Define
\[
 x_d(y)=\operatorname{tag}(V_d(y,2^q)),\qquad
 \operatorname{tag}(w)=\pm w\bmod36,\quad
 \operatorname{tag}(w)=1\bmod4.
\]
At both odd primes \(d\), the preimage of dyadic
square one is square one, since the lifted square
is the \(d\)-th power modulo \(D\). The signed
maps permute all six tags, verified for each
chosen \(q\). Let \(B_d(x)\) be parity of the
\(d\)-seeds after lifting by \(q\) into tag \(x\).
The lift from one has square nine modulo 16 and
misses every chosen cell. Thus the two proper
slices at \(dq\) have no intersection in the cell.
At \(dq+G\) only the height-one lift is proper.

Write \(E_n(x)\) for the parity after deleting
**every** proper lift. Then at \(x=x_d(y)\)
\[
 E_{dq}(x)+E_{dq+G}(25x)
     =C_q(y)+B_d(x) \qquad \text{over }\mathbb F_2 .
\]
Summing over the two bases cancels the entire
unknown \(q\)-row. Exactly two \(y\) give one,
since the lifted 67-seeds have distinct tags.
The answer includes only exact-order positions.
Within each such quartet at least one marked
label has prime core exceeding \(2^{54}\) by
the reduced-form bound. Different quartets have
different cores because the orders determine
the heights, each core occurs once per height,
and the selected tags there are disjoint.

The first admissible window of five ended at
offset 14,355 after one rejected window. The four
tags are ordered by \(61q,61q+G,67q,67q+G\).

| \(q\) | \(y\) and tags for the first answer | \(y\) and tags for the second |
| ---: | --- | --- |
| 10900583 | 1 → 17, 29, 1, 25 | 13 → 5, 17, 25, 13 |
| 10901183 | 1 → 17, 29, 1, 25 | 13 → 5, 17, 25, 13 |
| 10902209 | 17 → 1, 25, 17, 29 | 29 → 25, 13, 5, 17 |
| 10902473 | 17 → 1, 25, 17, 29 | 29 → 25, 13, 5, 17 |
| 10905989 | 1 → 17, 29, 1, 25 | 25 → 29, 5, 13, 1 |

For each group of heights with
\(2n_{\min}-n_{\max}+2>2L\) the [near-root
argument](quadratic_line_radius_strip_singular_grid_order.md)
permits just one off-size position. We may
group the two shifted families together by that
same inequality. There are at most **three**
off-size positions in all ten quartets, hence
at least seven intact odd answers in band.
The independent residue sieve verified the four
separate margins of 220185, 134437913, 65591247
and 199808975 bits. The main replay also checks
the shared margin.

### Testing the deep restriction

At \(n=2k+1\) write \(M=2^{k-3}\) so
\(N=512M^2-(tM+\delta)^2\), \(\delta=\pm1\).
For \(s=k-2\) exactly \(0\le t\le22\) are possible.
Use positive positions prime to six. Each label
exceeds \(M^2>2^L\). At \(s=k+j\) require
\(2^{j+2}\mid t\). Before sign and square selection
the six lists have sizes 30, 15, 7, 3, 2 and 1.
They miss every proper lift by the order bound
on deep residues. Select the actual signed tag,
cross-checked by the physical sign and square
modulo nine. For each selected address check primes
through \(2^{16}\) splitting at two. If \(p\mid N\)
simply, a mark requires \(Np\) square. A quadratic
nonresidue at an odd prime through 257 disproves
this. Every open address below means the screen
did not prove this ordinary zero.

The fresh window had 18 admissible \(q\)'s from
10943813 through 10979249, all orders disjoint
from the first window. Neither window received
a prior factor sieve. The counts include every
selected position, with no random sampling.

| \(j\) | Initial addresses | Open | Empty of marks out of 10 | Fresh addresses | Open | Empty of marks out of 36 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| −2 | 200 | 45 | 0 | 720 | 155 | 0 |
| −1 | 97 | 22 | 1 | 362 | 81 | 0 |
| 0 | 45 | 11 | 3 | 162 | 33 | 11 |
| 1 | 20 | 7 | 4 | 72 | 17 | 20 |
| 2 | 11 | 4 | 6 | 46 | 9 | 27 |
| 3 | 6 | 2 | 8 | 28 | 4 | 32 |

At \(j=0\) every quartet originally had positions.
At least **eight** of the fresh quartets have
all their coarse labels in band, an odd exact-order
answer and **no ordinary mark at all** in the
seven-position refinement of each row. Thus the
inference from a forced coarse answer to this
short list fails even on the intended large inputs.
The independent replay generated the addresses as
signed \(w=1+i2^{k-1},\ -5\le i\le5\) and verified
\(N/p\) against explicit squares using \(N\bmod p\ell\).
It recovered all 162 positions, 33 open and 11
empty quartets. The first four certified empty
\((q,y)\) are \((10943813,25),(10946363,5)\),
\((10951739,17),(10952243,17)\). It prints all
their divisor and nonsquare witnesses. The fresh
size margins are 1025385, 66475647 and 69367619
bits, combining the shifted groups for the last one.
The \(j=3\) open counts are the Mersenne addresses.
On the initial window their exponents are 730379263,
which is prime, and \(665034751=19\cdot35001829\).
The latter cannot give a prime label. The screen
counts it as open for the ordinary mark. All other
open positions also require resolution before any
complete determination of these parities.

### Supply and price

One progression modulo \(9\cdot 2^{s-1}\) below
\(2^{\lfloor(n+2)/2\rfloor}\) gives the stated
lower supply exponents, with \(s=31\) or
\(a=\lceil(n_{\max}+6)/3\rceil\). The number
of deleted proper lifts at \(dq\) is at most
\(2^{(d+2)/2}+2^{(q+2)/2}\), well within the
slack. All four classes in each quartet include
positions meeting the proof congruence. This
property does not locate a mark in that subclass.

| Initial family | Proof bits \(a\) | Coarse supply exponent | Proof supply exponent | Projected proof and replay, T4-days |
| --- | ---: | ---: | ---: | ---: |
| \(61q\) | 221755112 | 332467747 | 110712666 | 171.70–220.47 |
| \(61q+G\) | 266494355 | 399576611 | 133082287 | 206.35–264.95 |
| \(67q\) | 243567090 | 365169496 | 121602437 | 188.59–242.16 |
| \(67q+G\) | 288306333 | 432278360 | 143972058 | 223.23–286.64 |

The fresh largest family uses 289942473 proof
bits, with lower supply exponents 433726565 and
143784123. The [same optimistic price](quadratic_line_radius_strip_singular_grid_shift.md)
at 6.6899224 ms per square and 0–1 ms per linear
operation gives 224.50–288.26 T4-days. Including
75 reserve days leaves 1.74–65.50 days for all
other work including acquisition, screening and
failed tests. No measured rate or probability
benefit follows. The [direct estimate](quadratic_line_deep.md)
remains 252,934–253,125 T4-years at half odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_quartet.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_quartet_check.py
~~~

Seed pretest, initial construction, deep test,
two exponent checks and fresh replay took .07,
.08, .21, .07 and .65 M4 CPU seconds, 1.19
summed wall seconds, peak RSS 30,081,024 bytes.
The independent initial certificate took .21 CPU,
.23 wall and peak 46,350,336 bytes. It covers
the period, seeds, traces, CRT and initial price.
The independent follow-up including fresh depth
\(k\) used .31 CPU, .32 wall and peak 46,514,176
bytes. Other fresh depths use the main implementation.
No target powers, accelerator, cloud or training.
Any new descent must explain the parity of the
discarded siblings at every level. The endpoint
counterexamples give large exact controls for
testing such a proposal.
