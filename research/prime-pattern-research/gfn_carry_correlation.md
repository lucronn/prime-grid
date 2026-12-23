# Computing a carry autocorrelation from small residues

## Protocol · December 21, 2026

For the [actual carry parity](gfn_carry_period.md) w,
evaluate \(a(m)=\sum_{x\bmod\langle B\rangle}w(x)w(mx)\)
over all nonzero rotation orbits, modulo two. A
prime-researcher suggested an exact sum of L ordinary
floor sums. A pilot on ten multiples of 16 at each of
L four through 32 computed 12 consecutive powers of
three in each case. Test a reduction to very small
moduli with no physical candidate or rotation words.

* For odd m divisible by three and coprime to B, predict
  that the whole scalar depends only on B modulo \(6m\)
  and L. Replace both powers of B at a rotation by their
  least positive residues. Predict equality at every
  rotation separately in the reciprocal sum, including
  the odd multiplier at rotation zero. At \(m=3^k\)
  fold the indices by the period of B modulo \(3m\)
  with a separate starting point at zero. Test a
  dropped factor three and an omitted endpoint correction.
* Check all even B through 96 at L two, through 28 at
  L four and through four at L eight, coprime to three.
  Compare direct word correlation, ordinary floor sums
  and the proposed reduction on \(3^k\) for k from
  one through six, and 15, 21, 33, 45, 63 when coprime
  to B. Require agreement at prime and composite N,
  using trial division on each input. Compare longer
  lags 1 through 12 by the two floor methods at
  L=16,32,64,128 with B=14,38,52,76,94,130. Check
  negative controls, symmetry and repeated B residues.
* On the physical L determine all response patterns
  for the first few lags on the entire residue grid.
  Compare the rank of their binary differences and
  dependence on the last ternary digit. Estimate the
  maximum period cost. Use no target powers, accelerator
  or label fit. This computes probes. A connection to
  the [trace criterion](gfn_rotation_trace.md) must
  be proved or tested before taking any savings.

### Frozen reduced support check after the table

The physical first five lags give 24 words. Already at
two lags one combination is missing. Check that this is
an identity of the residue grid, retaining all forbidden
patterns. At three lags \(L=32\) and \(L=2^{23}\)
are congruent modulo \(4\cdot27\). Seek both a proved
prime and a proved composite of the reduced shape in
each of the six possible cells. Use \(B=16d\), odd d
from 3,000,001 through 3,099,999 coprime to three,
dropping perfect powers, trial division through 4,095.
Stop at the first verified example per class and word.
Prime labels must have a full predecessor certificate,
composites a failing Euler test. Recompute the three
lags on each saved example by the original uncompressed
floor sums. This tests support only. No rate inference
from stopping after the first occurrence.

## From an entire orbit sum to small residues

Let \(B\) be even and prime to three, \(L\ge2\) dyadic,
\(N=1+B^L\). Let \(b(t)=[1/3<\{t\}<2/3]\).
For nonzero x define
\[
 w(x)=\sum_{i=0}^{L-1}b(B^i x/N)\bmod2,\qquad w(0)=0 .
\]
This is the actual carry parity. Extend the autocorrelation
definition to nonunit m with this zero convention. Each
nonzero B-orbit consists of L pairs related by negation.
The sum of b on one member of each pair equals w and
\(w(mx)\) is constant across the orbit. Thus, counting
the representatives \(x<N/2\) with b equal to one,
\[
 \begin{aligned}
 a(m)&=\sum_{N/3<x<N/2}w(mx)\\
     &=\sum_{i=0}^{L-1} c_N(mB^i)\pmod2,\\
 c_N(a)&=\sum_{N/3<x<N/2}
       \left(\left\lfloor\frac{3ax}{N}\right\rfloor
                     -\left\lfloor\frac{ax}{N}\right\rfloor\right).
 \end{aligned}
\]
This is the prime-researcher's floor-sum formula. It also
gives \(a(m)=a(m^{-1})\) for units, by relabeling orbits
in the original correlation. The zero lag \(a(1)=1\)
is the odd total phase from the [trace calculation](gfn_rotation_trace.md#why-the-phase-removes-mixed-orders).

### A reciprocity and two short periods

Take m odd and divisible by three with \((m,B)=1\).
Set \(D=B^i,\ E=B^{L-i},\ a=mD\). Then
\[
 c_N(a)=G_m(D,E)=
  \sum_{\substack{a<z<3a/2\\3\nmid z}}
         \left\lfloor\frac{z(DE+1)}{3a}\right\rfloor
       \pmod2.
\]
To see this, count the intervals where the fractional
part of \(ax/N\) lies in the middle third. The variable
\(ax/N\) starts at \(a/3\), an integer. Each crossing
of a boundary at \(z/3\) contributes the indicated floor
with alternating signs, equal modulo two. No boundary
is integral in x since three divides neither z nor N.
When a is odd the last interval ends at the cutoff
\(N/2\), adding \(\lfloor N/2\rfloor\), which is even
since \(N=1\bmod4\). After reducing D and E one must
retain this original zero correction.

Clearly \(G_m(D,E+6m)=G_m(D,E)\). For even D and
even E coprime to \(3m\), we also have
\[
                    G_m(D+6m,E)=G_m(D,E).
\]
Write \(\delta=-zE\bmod3m\) in the range one through
\(3m-1\). Each floor splits as
\[
 \left\lfloor zE/(3m)\right\rfloor+[z\ge\delta D].
\]
The map from the classes of z coprime to three to
the corresponding \(\delta\) classes is a permutation.
Increasing D by \(6m\) adds \(6m^2\) and \(9m^2\) to
the two endpoints. The floor term has even additive
increment E across a full block of \(3m\) consecutive
z. Thus its sum changes by m full block sums modulo two.
Each block sum is odd. At the first block it equals
\(m(E-1)\), by pairing z with \(3m-z\) or by subtracting
the multiples of three from the ordinary floor sum.

For the indicator, each of the \(2m/3\) classes with
\(\delta\le m\) gains m points. Each of the \(m/3\)
classes with \(m<\delta<3m/2\) gains \(3m-2\delta\)
points, since its lower bound now moves by \(6m\delta\).
The other classes gain none. The indicator sum therefore
also changes by an odd number, proving cancellation.
The case \(i=0\) always uses \(D=1\), requiring only
the period in E.

Consequently one may replace both D and E by positive
residues modulo \(6m\) in every summand. If \(m=3^k\),
\(k\ge1\), the period T of B modulo \(3m\) divides
\(2m\). The positive powers of B have this same period
modulo \(6m\) by parity. For a fixed L, the terms from
\(i=1\) through \(L-1\) repeat with period T. Two
whole blocks cancel. A change of L by \(4m\) also
preserves the term at zero and all existing residue
pairs, adding an even number of full blocks. Thus the
answer uses just **\(B\bmod6m\) and \(L\bmod4m\)**.
This formulation uses \(N=1\bmod4\), so the change
in length is asserted between eligible inputs.

A single lag needs at most \(1+\min(L-1,2m)\) small
reciprocal sums once the period is available. Each uses
two Euclidean floor sums on arguments with \(O(\log m)\)
bits since both reduced powers are below \(6m\). The
[driver](gfn_carry_correlation.py) computes periods by
stepping and uses ordinary integer modular powers for
the residues. This cost grows exponentially in k until
the L cap, and the operand width still grows with k.
It does not price the much larger strides \(P/(Ae)\)
of the proof as cheap lags.

## Which small-lag words are possible?

At \(L=2^{23}\) enumerate all even classes of B coprime
to three modulo \(6\cdot3^k\), keeping the responses to
\(3,3^2,\ldots,3^k\) in that order. These are counts
over the entire congruence grid. The physical inventory
occupies a subset.

| k | Classes | Distinct words | Minimum count | Maximum count | Binary affine rank | Previous classes split by new bit |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 6 | 2 | 2 | 4 | 1 | 2 of 2 |
| 2 | 18 | 3 | 4 | 8 | 2 | 4 of 6 |
| 3 | 54 | 6 | 4 | 14 | 3 | 16 of 18 |
| 4 | 162 | 12 | 6 | 26 | 4 | 38 of 54 |
| 5 | 486 | 24 | 6 | 56 | 5 | 132 of 162 |

The missing two-bit prefix is **10**. Modulo 54, classes
2,16,20,34,38,52 give 11 and 10,14,40,44 give 01.
The other eight give 00. Every continuation through five
bits of each allowed prefix occurs. These 99,316 reciprocal
terms cover all five grids. The forbidden prefix holds
for composites too. The first five responses are completely
determined by an ordinary residue of B modulo 1,458.

The reduced length 32 agrees with the physical length
modulo 108. Each of the possible three-bit words occurs
with a proved prime and a verified composite at this
length. The table gives the odd d in \(B=16d\).

| Word | d giving prime N | d giving composite N |
| --- | ---: | ---: |
| 000 | 3000535 | 3000019 |
| 001 | 3001747 | 3000037 |
| 010 | 3002107 | 3000067 |
| 011 | 3000587 | 3000047 |
| 110 | 3000889 | 3000079 |
| 111 | 3000187 | 3000025 |

The scan screened 287 inputs in still-open cells and
tested 132 survivors. It used the [predecessor certificate](gfn_base_twists.py)
on each prime and failure of the base-three Euler
condition on composites. The original floor formula
reproduced all 36 saved bits. No member of this family
of three-bit decisions can reject a realized cell while
preserving every prime in the reduced control. A
probabilistic ranking based on these words would have
to beat a model with access to the same base residues.

## Checks and cost

On 18 prime and 26 composite parameter rows the literal
word mask agreed in 452 comparisons. Inversion agreed
on all 426 unit cases. The separate larger panel added
288 cases. All 18,518 rotation terms matched direct
floor sums, unreduced reciprocal sums and the small
residue reductions. Reducing modulo \(2m\) instead
failed 7,610 times. Reintroducing the upper cutoff
term using the reduced numerator would corrupt 265
rotation-zero answers. A prime-researcher independently
checked the two-period proof and simplified the block sum.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_correlation.py
~~~

Two pilots and two runs on one low-priority Apple M4
thread used 6.01 CPU / 6.15 wall seconds, peak RSS
73,744,384 bytes. No GPU, cloud or physical power.
The compressed scalar calculation earns **0%** additional
discovery savings, **1.0000×**. Keep the [pooled model](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 T4-years at roughly 50%, including all
screening, retries, proof, independent replay and audits.
The remaining question is whether a direct combination
of correlations recovers the deciding trace coefficient.
For a large stride, products of the Fourier components
of w and its reversal can cancel across different cycles.
The individual-period proof alone cannot determine the
rank of that aggregate.
