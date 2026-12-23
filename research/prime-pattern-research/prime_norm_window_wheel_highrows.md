# Encoding the raw rank in the high bits of a norm

## Protocol · December 20, 2026

The [interval sweep](prime_norm_window_wheel_cantorpilot.md)
suggests grouping the two monotone coordinate lists by
quotient and residue modulo \(L=J/72\), where \(J\) is the
difference of successive labels. On the [two-offset law](prime_norm_window_wheel_twooffsets.md)
the quotient \(X/J\) alone exceeds \(2^{100}\). Change only
the deterministic parts of the intercept and slope. Target
a complete interval answer with small outer index ranges
and test whether the inner residue work also becomes cheap.

1. Use \(X=2^{2r},\ r=166096404,\ a=110730965,\ D=2^a\),
   the original wheel \(P\), \(R=2^{173058804},\quad
   V=2^{80}R,\ T=R/2^{88}\), and \(\ell=2^{19}\)
   ranks. First add \(2^{173058901}\) to every slope.
   Check the endpoints, price, guard, proof digits, common
   interior, prime supply and second anchor. Bound the
   reduced quotient and compare with the original law.
2. Then set \(M=X/\ell=2^k\), \(d=\operatorname{bits}(P)\)
   and \(m=\lfloor P/2^{d-50}\rfloor\). Add \(V\) to
   every intercept and
   \[
      C=2^{k-a-d-50}
         (\lfloor2^{100}/(18(m+1))\rfloor-1)
   \]
   to every slope. Predict both the high bits of \(N_i\)
   above bit \(k-1\) and the quotient of \(N_i-17\)
   by \(J\) to be exactly \(\ell+i\) for every raw rank.
   Require the dyadic remainder between zero and
   \(M/2^{16}\), no large division in choosing \(C\),
   and the same conditional 50% bounds, with changes
   to cost accounted for. Check extremal inputs, both
   possible wheel bit lengths and a lower-precision rule.
   Challenge removal of the intercept translation.
3. For \(N_i=17+72(f+iL)\), seek an exact sweep by
   quotient rows using adding and removing whole rows
   of residues modulo \(L\). Charge separately the two
   carries, empty rows, first and last windows, and
   recovery. Price this on the [raw and masked calendars](prime_norm_window_wheel_orderedblocks.md).
   Require at most \(2^{20}\) row indices per operand
   and linear outer work per reply. Attempt to falsify a
   compact *literal* residue dictionary using the number
   of private triangular residues in one central window.
   Compare with a worst case in which every residue
   appears only once. An implicit inner product is a
   separate question.
4. Compare with explicit positive counts on two ranges
   of starts, including rows of both carries, zero residues,
   composite steps with many small divisors, odd and even
   lengths, empty bins and a block wholly near the end.
   Use small synthetic wheel words with fixed extrema
   and random seed 20261220 to check the physical scaling
   algebra, including support, proof-window and sieve
   updates. Require negative controls for a missing carry,
   treating equal residues by union and missing an endpoint.
   Keep the study under two CPU seconds on one low-priority
   local M4 thread. No production integers, GPU, cloud,
   fitting or new prime labels.

## Result

The first construction brings the initial quotient below
\(2^{22}\). The second makes it exactly **524,288**, a
reduction by a factor exceeding \(2^{95}\) from the original
geometry. A single sweep of at most **849,487** quotient
rows per operand suffices per query on the primary unsieved
schedule. At least \(2^{166096379}\) distinct residues
survive in every full triangular row even after cancellation
against all the other rows. The reduction in outer indices
therefore gives no direct saving on the physical search.

### Choosing the spacing

Keep the [wheel and class](prime_norm_window_wheel_buchstab.md)
with \(2^{48402916}<P<2^{48402918}\), \(0\le c<P\)
and \(X+D(3+18c)\equiv0\bmod P\). Let \(v',t'\) be the
original wide uniforms with their two offsets added.
All actual and ideal choices satisfy
\(2\le v'\le V+R-1,\ 2\le t'\le R+T-1\). Use
\[
 N_i=X+1+D(3+18(c+P(v'+A+i(C+1+2t')))),\qquad
 J=18DP(C+1+2t').
\]
For \(A=C=0\), \(J<2^{-114}X\). First take \(A=0\) and
\(C=2^{173058901}=2^{17}V\). Since \(V+2^{21}R<C\),
each lift lies between \(iC\) and \((i+1)C\). Hence
\(X<N_i<1.57X\). The ratio \(18DPC/M\) is between
\(18/128\) and \(18/32\), and
\(\lfloor(N_0-17)/J\rfloor<2^{22}\). This uses no bits
of the wheel beyond its size envelope.

For precise alignment use \(A=V\) and the protocol's
50-bit mantissa. Write \(P=(m+\xi)2^{d-50}\) and
\(\eta=\{2^{100}/(18(m+1))\}\). The deficit of the
deterministic step satisfies
\[
 1-18DPC/M=\frac{1-\xi}{m+1}
            +\frac{18(m+\xi)(1+\eta)}{2^{100}} .
\]
The right side lies between \(9/2^{50}\) and \(38/2^{50}\).
The variable part of \(J/M\) is below \(2^{-95}\).
Writing \(\delta=1-J/M,\ \alpha=(N_0-X)/M\) gives
\[
 2^{-48}<\delta<2^{-44},\qquad
 18/2^{24}<\alpha<54/2^{22}.
\]
In particular \(C>2^{173058901}\). For every \(0\le i<\ell\),
\[
 N_i=(\ell+i)M+(\alpha-i\delta)M,\qquad
 2^{-20}<\alpha-i\delta<2^{-16}.
\]
Moreover
\[
 \frac{N_i-17}{J}=\ell+i+
 \frac{\alpha+\ell\delta-17/M}{1-\delta},
\]
with the last term strictly between zero and \(2^{-16}\).
Thus both quotient statements hold, \(X<N_i<2X\) even at
the last rank, and the rank supports are disjoint within
the whole range of draws. All labels have 100 million
digits, are 17 modulo 72 and are 1 modulo \(P\).

### Keeping the probability and proof charges

In the [two-offset proof](prime_norm_window_wheel_twooffsets.md)
a reference rectangle has one free intercept of length
\(R/2\) and one free slope parameter of length \(T/2\).
Translation of rank \(i\) by \(A+iC\) changes neither
the common-interior loss \(2iT/R\le2^{-68}\) nor the
step \(2(j-i)\) when summing the second prime at \(j>i\).
The enlarged second-anchor range stays within the extreme
lifts at \(j\), by monotonicity in the original intercept
and slope separately. Every relevant endpoint stays in
the same prime-count band. The progression moduli, length
bounds and conditioned strike laws persist. The Fourier
comparison uses the same box and kernels on the shifted
input variables, with the deterministic displacement
inside the function. The independent prime-lift supply
per rank and fixed slope under Dirichlet GRH exceeds
\(2^{173058861}\) as before. Panels can still coincide
at a common index.

For fixed offsets, rank and slope the \(V\) consecutive
intercepts retain the [repeat and guard bounds](prime_norm_window_wheel_twobands.md).
For the proof put \(s=\log_2 V,\ d_*=48402918\) for
**both** possible bit lengths of \(P\). With \(y\) the
translated lift, \(Z=1+9(c+Py)<2^{2r-a-1}\) follows
from \(N_i<2X\). The low \(s\) bits are uniform. Across
\(v\) the span of \(Z\) is below \(9PV\). Each \(s\)-bit
word beginning at bit \(d_*\) occurs in at most ten
periods, with at most one preimage per period since
\(9P>2^{d_*}\). This fits the earlier mass bound \(24/V\).
There are at most 40 high bits beyond \(s+d_*\). In the
[overlapping-window estimate](prime_norm_window_wheel_conditional.md)
reduce the excess from 180,000 to 179,965. The union
debit over \(2^{23}\) labels is bounded by
\[
 2^{23}\sqrt{24}\exp(-2\cdot179965^2/(s+3d_*))
       <2^{-268.32}.
\]
This pays the extra 35 bits with the existing cap
\(\lceil(s+d_*)/2\rceil+179965+41=110910907\)
small multiplications per power, 332,192,807 squares,
guarded base 3 and independent base 6. The digit allowance
was \(2^{-259}\). No gain in prime density is assumed.

### One ordered pass by row

For a block starting at rank \(i\) of length \(B\), set
\(f=(N_i-17)/72,\ L=J/72,\ f=QL+z,\ 0\le z<L\).
Here \(Q=\ell+i\), and \(z\) is common to all blocks in
a panel. Write the [compressed coordinates](prime_norm_window_wheel_cantorpilot.md)
as
\[
 x=6j+3,\quad T_j=j(j+1)/2,\qquad
 y\equiv\pm2\bmod18,\quad U_y=(y^2-4)/36
\]
for \(j\ge0,\ y>0\). Clip both energies at \(f+(B-1)L\).
For each coordinate use Euclidean division
\[
 T_j=qL+t,\qquad z-U_y=-bL+t',\qquad 0\le t,t'<L.
\]
Equivalently \(b=\lfloor U_y/L\rfloor+1_{\{U_y\bmod L>z\}}\).
Then \(0\le q,b\le Q+B-1\), and a hit occurs precisely
when \(t=t'\) and \(Q\le q+b<Q+B\). This assigns both
carry cases to one row pairing.

Sweep \(b\) downward from \(Q+B-1\) to zero, inserting
row \(Q+B-1-b\) of triangular residues and removing row
\(Q-1-b\) if nonnegative. Toggle a residue on each
insertion or removal. XOR the inner product of this
active vector with the current vertical row. Each
triangular row enters and leaves at most once and every
vertical row is used once. Empty bins and partial final
rows are allowed. This takes \(Q+B\le\ell+H\) outer
iterations. The [replay](prime_norm_window_wheel_highrows.py)
keeps multiplicities for the union and endpoint controls.

### Literal dictionary cost

Consider all \(T_j<2\ell L\), including every row
throughout recovery. The indices are below \(2^{r-2}-1\)
since the triangular number there exceeds \(2\ell L<X/36\).
Every full row of width \(L>2^{2r-26}\) contains more
than \(L/2^{r-2}-1\) triangular numbers by the spacing
bound. Two entries in this entire list can share a residue
only for
\[
         (j-j')(j+j'+1)=2hL,\qquad 1\le h<2\ell,\ j>j'.
\]
For each \(h\) the [elementary divisor bound](prime_norm_window_bilateral.md)
gives at most \(2^{16+r/2}\) solutions. An independent
sharper count uses \(2^{a-1}\mid 2L\) and the two factors'
opposite parity. The even factor is a multiple of
\(2^{a-1}\) below \(2^{r-1}\), with fewer than \(2^{r-a}\)
choices. Fixing it, its side and \(h\) fixes the pair.
Thus fewer than \(2^{r-a+22}\) indices are involved
globally. Every full row retains more than
**\(2^{r-25}=2^{166096379}\)** private residues. Even the
first full row alone overwhelms a literal sparse dictionary.
This bound allows arbitrary XOR cancellation across rows.
It concerns explicit unfiltered storage of individual keys.

### Pricing and replay

A 101-bit numerator divided by a 55-bit or smaller
denominator gives a multiplier below \(2^{47}\). The
remaining operation is a shift. Budget one second for
obtaining the leading wheel word and computing the shape,
and one per panel for applying the displacement, in addition
to all [existing setup](prime_norm_window_wheel_orderedblocks.md).
If using the mask through \(2^{36}\), the public residue
of \(V\) follows from that of \(R\) by shifting 80 bits.
For \(C\), shift the latter by 52 or 53 bits, reduce and
multiply by the short multiplier before one more reduction.
The simpler power trial uses shifts of 49 and 48 bits
with an intermediate reduction. Share these constants
across all 16 panels, including zero-step handling.

| Early mask | Added µs per prime | Extra s | Outer iterations cap | s/raw | ms/iteration |
|---|---:|---:|---:|---:|---:|
| None | 0 | 17 | 4,780,063,349 | 3.826500425 | 4.166033 |
| 36 bits | 0 | 17 | 4,798,045,395 | 3.696069698 | 4.018536 |
| 36 bits | 1 | 3,471.337 | 4,798,045,395 | 3.695407523 | 4.017817 |
| 36 bits | 2 | 6,925.674 | 4,798,045,395 | 3.694745348 | 4.017097 |

The raw-only cap covers all 5,627 replies on 16 panels
of 325,199 ranks with recovery and a .500000294087
conditional floor. The masked cap covers 5,643 replies
on 325,977 ranks per panel and 225,896 live slots with
floor .500000000837. The added calendar costs at the
first and third quotes are .000054% and .01100% of a
year. The allowances per iteration must cover construction,
updates and the entire inner product, including I/O and
any retries. The shorter row index alone cannot supply
such an implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_highrows.py
~~~

At \(r=207,\ a=95\), use 77- and 78-bit wheel surrogates
coprime to six, preserving the 22-bit relative gap in the
protocol. All 1,280 label checks and 256 modular triples
passed. Removing the intercept bias failed 512 checks
and cutting the leading precision to 30 bits failed 768.
For starts 0 and 4096 in steps of four through the next
16 and strides 1, 2, 7, 15, 36, 97 and 315, all 560
blocks matched 2,240 direct positive counts. Of 298,364
outer iterations, 284,632 had empty vertical rows.
Dropping the carry, using union, and omitting the final
label changed 162, 141 and 166 answers respectively.
One low-priority M4 run used .20 CPU and .22 wall seconds,
peak RSS 22,298,624 bytes. An independent review confirmed
the spacing, fixed proof window and collision bound.
No search samples or production-sized integers. The next
test is whether whole panels can share exact inner
products without expanding a residue vector.
