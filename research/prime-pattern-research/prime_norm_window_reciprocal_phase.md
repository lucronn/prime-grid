# Six shifts suffice for a dense reciprocal square

## Result · December 20, 2026

A 256-bin histogram selects one of six binary shifts before
an **18M linear square**. The largest certified energy is
0.998539863 times the product of the 31- and 61-bit fields.
Every balanced input qualifies. For any five fixed shifts
there is an input whose energy exceeds that product under
all five, even allowing arbitrary signed representations.
This last statement concerns the energy certificate alone.

The [leading line](prime_norm_window_queueprice.md) has
\[
 r=166096404,\quad L=2^r,\quad N=L^2+uL+1,\qquad
 u=3+6(o+2^{2048}i),\quad o<2^{2048},\quad i<2^{27}.
\]
Both indices are nonnegative. Retain the entire line, including
all 2,078-bit multipliers. The [local obstruction](prime_norm_window_wheel_unithalo.md)
applies when a short transform has already collapsed the four
raw columns. Here the transform returns all four. The
[replay](prime_norm_window_reciprocal_phase.py) tests the
coefficient recovery and two carries on reduced instances.

The spectral count falls 10% against a padded 20M linear
reference. Under the earlier linear spectral price, the
matched .50 calendar falls by 9.928% to about **273,504
years**. The published 137,845-year model assumes an entire
reciprocal modular square for the price of a historical 9M
Mersenne step. Both reciprocal throughputs are unmeasured.

## A guard for every square

Set \(B=2^{36}\), \(m=r/36=4613789\), \(n=2m+1=9227579\)
and \(Q=(2^{31}-1)(2^{61}-1)\). Store an integer \(X\)
representing \(xL\bmod N\) in \(2m\) centered digits
\(-B/2\le d_i<B/2\) and a trit at \(B^{2m}=L^2\).
The carries below give
\(|X|<.501L^2\). On the initial row \(X=aL\), with base
\(a=3\) or \(6\). Given digits \(z_j\) of \(2^sX\),
the linear square coefficient \(w_k=\sum_{i+j=k}z_i z_j\)
satisfies
\[
 |w_k|\le E=\sum_j z_j^2,\qquad
 w_k\bmod2=
 \begin{cases}z_{k/2}\bmod2 & k\ \text{even},\\0 & k\ \text{odd}.\end{cases}
\]
The bound follows by Cauchy–Schwarz, and all off-diagonal
terms occur twice. If \(E<Q\), take the CRT representative
in \([0,Q)\), subtracting \(Q\) exactly when its parity
disagrees. This determines the coefficient uniquely in
\((-Q,Q)\). At zero shift a row of negative half-radices
can cost \(2m(B/2)^2>2.20Q\).

### The original 36-shift argument

Let \(\delta_t\) be the distance from \(X/2^t\) to the
nearest integer. With \(T(d)=\min(2d,1-2d)\) we have
\(\delta_{t-1}=T(\delta_t)\). For \(V(d)=4d/9-d^2/3\),
\[
 d^2+V(Td)-V(d)=\min(4d,1)/9 .
\]
Sum over \(1\le t\le36n\), using \(V(0)=0\) and
\(V(d)\le5/36\). For each \(0\le s<36\), round the
prefixes \(q_i=\lfloor 2^sX/B^i+1/2\rfloor\). The digits
\(z_i=q_i-Bq_{i+1}\) represent the shifted integer exactly
since \(q_0=2^sX\) and \(q_n=0\). Each obeys
\[
 |z_i|\le B\delta_{36(i+1)-s}+1/2 .
\]
The pairs \((i,s)\) cover every \(t\) once. Averaging energy
over shifts gives at most
\[
 B^2(n/9+5/1296)+n(B/2+1/4)<.977790Q .
\]
This proof needs no randomness in the digits or trajectory.

### Six local recodings and one histogram

An independent review supplied the six-shift inequality and
the reflected histogram. For incoming digits \(d_i\), let
\[
 h_i=\lfloor 2^s d_i/B+1/2\rfloor,\qquad
 z_i=2^s d_i-Bh_i+h_{i-1},\quad 0\le s\le5 .
\]
Use \(h_{-1}=0\). The trit gives \(h_{2m}=0\).
The terms telescope, including at negative ties. Each digit
needs only its predecessor. Since \(|h_i|\le16\),
\[
 z_i^2\le B^2(T^s(|d_i|/B))^2+16B+256 .
\]
For \(w=(32,24,8,4,2,1)\) and every \(0\le d\le1/2\),
\[
 \sum_{s=0}^5 w_s (T^s d)^2\le8 .
\]
On each interval between successive multiples of \(1/64\)
the left side is convex. The integer endpoint check covers
all 33 points, with equality at indices 16 through 32.
The weights sum to 71, yielding \(E\le.991561140Q\) for
some shift if the exact distances are available.

To avoid computing six sums of full-width squares, reflect
\(d\) to \(1/4+|d-1/4|\). This can only increase the
zero-shift bound, and preserves every later iterate. Use
bin \(j=256+\min(255,\lfloor||d_i|-B/4|/2^{26}\rfloor)\).
Its endpoints are \(j/1024,(j+1)/1024\), including the
upper endpoint \(1/2\) in the last bin. Form six table
entries \(a_{js}\) by taking the larger squared value of
\(1024 T^s\) at the two endpoints. There is no interior
corner. With counts \(b_j\), select the smallest score
\(S_s=\sum b_j a_{js}\). These integer sums fit in 42 bits.
All 256 occupied bin indices fit in one byte after subtracting
256. The exact maximum of \(\sum_s w_s a_{js}\) is
8,447,648 at \(j=336\). Hence
\[
 E\le (B/1024)^2\min_s S_s+n(16B+256)
 \le n\left[(B/1024)^2\,8447648/71+16B+256\right]
 <.998540Q.
\]
The same bound at nine bits reaches \(1.005677451Q\).
This rejects that coarser bound with these weights.

### Why a fixed menu of five cannot guarantee the same test

For shifts zero through four, repeat 35 centered digits
\((B/32)j\) with \(j=8,10,11,12,14\) at multiplicities
\(3,10,16,4,2\). At each shift their mean squared tent
distance is \(4/35\). Even allowing a loss of \(16B\) per
digit for the incoming carries and discarding the incomplete
block gives \(1.005725859Q\).

The following inverse construction from independent review
covers **any** five fixed binary shifts. Mark the five
residues \(-s\bmod36\) in the increasing \(t\) direction.
Include extra residues if needed. Choose a gap of length at
least eight. Begin just after its preceding mark, using a
low zero pad of \(0\le b<36\) bits to align the origin.
Build \(K=\lfloor(2m-1)/16\rfloor=576723\) words in parallel.
Each word has 16 periods, or 576 bits. Their combined length
including the pad is below \(2r-1\).

Start all distances at zero. At the next bit the two
preimages of \(y\) under \(T\) are \(y/2,(1-y)/2\).
Take the lower one on unmarked steps. At each mark choose
the lower ones first, then change one word at a time to its
upper preimage until the empirical mean square reaches
\(c=.114\). The excess is at most \(\epsilon=1/(4K)\).

Here is why every mark is feasible. Lower preimages have
square at most \(1/16\). At the first mark after the gap
the entering \(y\) is at most \(1/256\). Both inverse
choices \(z\) satisfy \(z^2-z/2=(y^2-y)/4\), so the new mean
is at most \(2(c+\epsilon)+1/512\). Between successive
marks halving only decreases \(y-y^2\). If the preceding
marked mean is \(a\), the next mean is at most
\(3c/2+2\epsilon+a/2\). Before the fifth mark the bound
is .327995767 or less, below \((1-3c)/2=.329\). Thus all
upper choices give mean square at least
\((1-2a+c)/4>c\), even before the benefit of skipped
halvings. Each period starts with another long gap.

For each path the integer \(A=2^{576}\delta_{576}\) reproduces
all of its distances by the forward tent map. Concatenate
the \(K\) integers into \(X=\sum_{j=0}^{K-1}A_j2^{576j+b}\).
At bit \(t\) within a word, lower words perturb the distance
by at most \(2^{-t}\). Higher words contribute only integers.
Squaring is 1-Lipschitz on \([0,1/2]\). Each marked phase
has first occurrence at bit eight or later, so the mean
square loss is at most \(1/(16\cdot256(1-2^{-36}))\).

For **any** signed expansion \(\sum z_i B^i=2^sX\),
\[
 B\delta_{36(i+1)-s}\le\sum_{j=0}^i |z_{i-j}|B^{-j}.
\]
The triangle inequality in Euclidean norm bounds the
right-hand sequence norm by \(\|z\|_2/(1-1/B)\). Restrict
the left side to the \(16K\) marked observations for this
shift. The energy at each of the five shifts is at least
\[
 (B-1)^2\,16K\left(c-\frac1{16\cdot256(1-2^{-36})}\right)
 >1.001062324Q.
\]
The constructed \(X\) is a legal small representative.
This proves minimality for fixed menus with the stated
energy threshold. A different coefficient certificate or
a restriction to states reached in the Euler chain can
change the conclusion.

## Exact linear product and reciprocal reduction

There are \(4m+1=18455157\) raw coefficients. Pad to
\(P=18\cdot2^{20}=9\cdot2^{21}\), leaving 419,211 zeros
at the end of the linear result. For each prime \(p\)
use \(\mathbb F_p[\mathrm i]\) with \(\mathrm i^2=-1\).
The replay checks \(z^P=1\) and \(z^{P/2},z^{P/3}\ne1\)
on these roots.

| Field | Root coordinates |
|---|---|
| \(2^{31}-1\) | 1210084396, 820694633 |
| \(2^{61}-1\) | 1374978851182444901, 1864296754083059237 |

Real coefficients pair frequency \(k\) with \(pk\bmod P\)
by conjugation. Full toy transforms use that pairing on
input and a direct inverse. Recover the raw coefficients
\(w_i\) by parity and CRT. Set \(D=2^{2s}\mid B\). Since
\(D\mid(2^sX)^2\), necessarily \(D\mid w_0\). Undo the
shift locally, taking the next coefficient as zero at the end.
\[
 v_i=\lfloor w_i/D\rfloor +(w_{i+1}\bmod D)B/D .
\]
The second term is the entire remainder from the next
position, with Euclidean division also on negative inputs.
Then \(\sum v_iB^i=X^2\) and \(|v_i|<Q+B\).
The top \(\tau=v_{4m}=\lfloor z_{2m}^2/D\rfloor\) lies
in \(\{0,1,2\}\), since \(|h_{2m-1}|\le2^{s-1}\) for
\(s>0\). Treating it as the original trit squared after
changing phase would be incorrect.

Form \(C_j=\sum_{i=0}^{m-1}v_{jm+i}B^i\) for \(0\le j<4\).
Use \(L^{-1}=-u-L,\ L^2=-1-uL,\ L^3=u+(u^2-1)L\bmod N\).
Then \(X^2/L\) is represented by \(A+FL\) with
\[
 A=C_1-C_3-uC_0+\tau u,\qquad
 F=C_2-C_0-uC_3+\tau(u^2-1).
\]
For each coefficient use two Euclidean base-\(B\) splits
and retain the signed high limb. Sum the three contributions
at each position, allowing two spill positions per block.
The resulting \(m+2\) digits have magnitude below \(3B\).
Multiply the two outer rows by the 58 limbs of \(u\).
Precompute the at most 116 limbs of \(u^2-1\). For proof
step factor \(f=1,3,6\), even at the overlap of the two
folded rows, the absolute coefficient is below
\(12(3\cdot58B^2+8B)<2^{84}\). The carry update fits
signed 96 bits, for instance with incoming bound \(2^{50}\).

Center the first \(2m\) digits of \(f(A+FL)\) by rounding
each quotient up on half ties. Retain all spill limbs of
the outgoing integer \(k\). Since
\(|C_j|<(Q+B)L/(B-1)<2^{57}L\) and \(u<2^{2078}\),
\(|k|<2^{2142}\). Subtract \(k(1+uL)\) from the centered
integer, using at most 60 by 58 short limb products.
The resulting magnitude is below
\(L^2/(2(1-1/B))+2^{2142}(1+uL)<.501L^2\).
One further centered pass therefore leaves just a trit.
The invariant is restored and the unique final representative
for a passing Euler test is \(-L\). The earlier
[certificate argument](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
applies to both bases.

## Arithmetic and data movement

The two short convolutions cost at most
\(2(m+2)58=535199756\) signed products per square, with
at most 3,480 more for the outgoing correction. A literal
four-limb decomposition into 32-bit products would use
2,140,799,024 partial products on the main two rows.
The histogram uses one increment per input digit. Its
final 256 counts give six 256-term integer scores. Staging
the two fields, twiddles, register usage and amortizing
carry scans still require an implementation.

The following counts are logical transfers for one explicit
layout. Assume four full spectral read/write equivalents
at 12 bytes per position, comprising the entrance write,
middle in, square tail, middle out and inverse read. This
borrows the [PRPLL stage order](<../experiments/short-transform-332268407/race/checked-prpll/src/Gpu.cpp#L2773>).
Use a 4,096-site tile, \(G=2253\) groups for the centered
row and \(J=1127\) tiles for each folded row of length
\(m+59\). Put the two output blocks on the same tiles.

| Stream | Bytes per square |
|---|---:|
| Four spectral read/write equivalents | 1,811,939,328 |
| 256 four-byte counters per group, written and read | 4,614,144 |
| Packed input parity, written and read | 2,306,896 |
| 16-byte raw CRT values, one write and tiled reads | 592,835,104 |
| Two 12-byte folded rows, written and read | 221,464,704 |
| Centered 64-bit digits, five streams and left neighbors | 369,121,160 |
| Shift, multiplier tables and outgoing carry | 538,804 |
| Total | 3,002,820,140 |

The raw kernel emits only the \(4m+1\) active positions.
For a folded tile \([a,b)\) read raw positions from
\(a-59\) for each outer row or \(a-2\) for each inner
row through \(b\) inclusive. Clip to \([0,m]\) per row.
The last position supplies a neighbor for the unshift.
Include one extra top read for \(\tau\), giving 18,597,037
raw reads. The five centered streams are histogram input,
recoding input plus \(G-1\) predecessors, first-pass output,
second-pass input and final output. The middle two omit
the trit. Charge a four-byte shift written once and read
by each group and tile, 58 eight-byte multiplier digits
per tile, two such lengths for the squared constant, one
for the correction and a write/read of 60 carry digits.
This assumes local reuse within each tile and no additional
buffer for parallel scan state. Device cache, twiddles,
bank conflicts, spills, checks, synchronization and extra
scan passes can change the actual traffic.

At 320 GB/s the transfer times for this layout and hypothetical
removals of one and two full spectral traversals are 9.384,
7.968 and 6.553 ms. A 6.6899224 ms budget allows 2,140,775,168
bytes at that bandwidth. Removing one full traversal leaves
too much traffic. Removing two would leave 43,924,692 bytes
of headroom. These are throughput sensitivities. No such
two-pass fusion has been demonstrated.

## Matched price and checks

Use the [8 ns, 8 MiB calendar](prime_norm_window_queueprice.md)
on one M4 thread concurrent with one T4. Retain all 2,219
publication times, the heuristic final probability about
one in 2,763,159, nested early losses, survivor moments,
execution debit .002002, one second per handoff and 75
reserve days. Each base-3 primary uses \(2r-1=332192807\)
squares plus at most \(2\cdot2078\) linear additions.
One independent base-6 replay takes as many squares and
at most \(3\cdot2078\) additions.

The [9M timing](LEDGER.md:56) was two checked 2,048-step
segments at M337223773. Scale its 6.6899224 ms by padded
length, rounding up to .1 ns. Require that price to cover
the transform, shifts, folds, carries and checks. Charge
an independent 20M linear replay on both new arms. A
uniform 32-bit linear reference including a top digit fits
20M with worst energy below \(Q/2\). It needs regrouping
at the nonaligned \(r\)-bit boundary. Its full reduction
time is also assumed. The original 9M row retains its own
historical proxy for replay.

| Price | Primaries | .50 days at 0 / 1 ms per linear addition | .50 years |
|---|---:|---:|---:|
| Historical 9M proxy | 1,957,419 | 50,348,054 / 50,348,148 | 137,845.46–137,845.72 |
| 18M at 13.3798448 ms | 1,941,891 | 99,897,176 / 99,897,269 | 273,503.56–273,503.82 |
| 20M at 14.8664943 ms | 1,940,338 | 110,908,074 / 110,908,167 | 303,649.76–303,650.01 |

The net conditional score on the zero-linear 18M crossing
goes from .499999934918 to .500000051082. Slower powers
allow more launches at deep sieve cutoffs. The new comparison
saves 9.928% (1.11022×), with at most 1.48665 ms of added
18M overhead per square before losing its nominal advantage.
Against the 9M proxy this costs 98.41% more time. Even if
arithmetic became free, keeping the existing minimum spacing
of 2,200,000 seconds per launch and the 20M replay gives
49,849,888 days or 136,481.56 years, only .98944% below
the historical zero-linear estimate. A faster publication
and handoff schedule would need its own pacing proof.

The [integer controls](prime_norm_window_reciprocal_phase.py)
checked 61,440 selected prefixes in three reduced inverse
constructions. All 36 full-prefix shifts and all six local
shifts were exercised on signed corners, half ties, both
nonzero trits and random rows at four widths. Eight rows
exceeded the scaled zero-phase budget. All 25,032 raw
coefficients, 36 toy field transforms and 504 scaled folds
agreed. Simple coefficient-wise division lost remainders
in 119 cases. Deliberately violating the low divisibility
condition was rejected. The two toy moduli, at \((m,u)\)
equal to \((3,39)\) and \((4,57)\), passed and failed
respectively on both bases. Every one of 1,004 intermediate
powers agreed with direct modular arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_phase.py
~~~

The completed local replay took 1.02 wall and .97 CPU
seconds, peak RSS 40,976,384 bytes. It built the large
root and energy certificates with scalar arithmetic.
The convolution and power checks used miniature sizes.
