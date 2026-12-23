# Can GFN powers share a changing dictionary of cyclotomic states?

## Scope and falsification criteria · December 21, 2026

A [common exponent](gfn_common_multiple.md) prices a single
binary chain across several bases. Try sharing intermediate
residues of the **individual** chains instead. A single
cyclotomic integer can represent different residues at different
bases. Allow each candidate to choose any entry independently at
every step. The assignments, entries, and number of entries can
depend on the entire computation.

* Use the [doubled grid](gfn_doubled_order.md) after its 32-bit
  common screen. Permit any integral power-basis coefficients of
  absolute value below \(2^{40}\). Keep exact modular arithmetic,
  with either a plain square or a square times three on each
  lane. Seek a bound valid under arbitrary regrouping, including
  between two different dictionaries at every transition.
* Test the capacity of a single exceptional transition on real
  screened inputs. Check the energy inequality by integer folded
  squares, the longest possible exact run starting away from a
  rotation, and every seven-bit word starting on a rotation.
  A single violation of an asserted bound rejects it.
* As an exploratory check on the exceptions, align two small
  grids by distance from the last odd exponent bit. Count signed
  rotations and shared canonical digit vectors before the final
  rotation window. Compare every endpoint with direct powering
  and an independent primality test. Record any earlier exception.
  These examples use the ordinary Euler power, with the same
  binary transitions as the shortened physical power.
* For the current nominal quota give the number of entries
  allowed by one year at a proposed price, or equivalently the
  break-even price per entry. Distinguish the unconditional
  count in terms of active lanes from the sensitivity assuming
  full activity. Require a measurement of the actual representation
  before crediting a saving.

## Two lanes per exceptional transition

Write \(L=2^{23}\), \(K=\mathbb Q(\zeta)\) for a primitive
\(2L\)-th root of unity, \(B=256D\), and \(N_D=B^L+1\).
Evaluation at B gives
\[
 \mathcal O_K=\mathbb Z[\zeta],\qquad
 \mathcal O_K/I_D=\mathbb Z/N_D,\qquad I_D=(B-\zeta).
\]
Indeed the defining polynomial is \(X^L+1\). If two ideals for
distinct D shared a prime ideal over p, then p would divide
\(256(D-D')\) and both moduli. Every prime divisor of either
modulus is odd and the base has order \(2L\) there. Thus the
common screen has removed every possibility below \(2^{32}\),
whereas \(0<|D-D'|<2^{29}\). The ideals are pairwise coprime.
This argument allows the rational moduli to have common factors
at different prime ideals.

For an entry \(\alpha=\sum_{i=0}^{L-1}a_i\zeta^i\) in the
coefficient box put
\[
 T(\alpha)=\frac1L\sum_{\sigma:K\hookrightarrow\mathbb C}
             |\sigma\alpha|^2
           =\sum_i a_i^2<2^{103}.
\]
The middle equality follows from orthogonality on the odd powers
of \(\zeta\). In particular this energy is integral. For an
ordered pair of entries and \(b\in\{0,1\}\), consider the defect
\[
 \delta=\beta-3^b\alpha^2 .
\]
A lane using this transition requires \(\delta\in I_D\). Call
the transition exact when \(\delta=0\) in K. Otherwise the
arithmetic mean bound on the geometric mean and Cauchy–Schwarz
give
\[
 0<|\operatorname{Norm}_{K/\mathbb Q}\delta|^{1/L}
 \le\sqrt{T(\beta)}+3^b T(\alpha)<2^{105}.
\]
If three distinct lanes used this defect, the product of
their three ideals would divide \((\delta)\), forcing the
left side above \(2^{117}\) since every \(B>2^{39}\).
Thus **at most two distinct candidates** can use one nonzero
defect. The count holds even if they use it at different times.
Versions of the norm argument for a single shared rational
function appear in the [quartic progression calculation](quadratic_line_share.md).
Here the transition itself can change separately on each lane.

The two-candidate count is sharp for local congruences.
The pairs \((63631,53026),(63637,53021)\) give distinct
\(D=3374097406,3374097377\). Both odd cores are primitive
and both pass all 24 progression primes below \(2^{32}\).
Their bases are \(863768932224\pm3712\). Take
\[
 \alpha=863768932224-\zeta,\qquad
 \beta=3^b\cdot13778944.
\]
The reduced inputs are opposite units and their squares agree
since \(3712^2=13778944\). The defect has a nonzero quadratic
coefficient. This construction tests the local inequality
without claiming that both Euler chains visit the inputs.

## Counting arbitrary changes of assignment

For an exact transition, Cauchy–Schwarz gives
\(T(\beta)\ge 3^{2b}T(\alpha)^2\). All actual states are units
modulo the candidate since \(3\nmid N_D\). Energy one is exactly
a signed monomial \(\pm\zeta^i\), called a rotation. Starting at
energy at least two, seven exact steps would give energy at
least \(2^{128}\), outside the box. Six steps can fit.
For \(1+\zeta^{L/2}=1+i\), the 64th power is \(2^{32}\) and
all intermediate squares are inside the box.

If seven exact steps start at a rotation, the final entry is
a rotation times \(3^w\), where w is the integer encoded by
the seven multiplier bits in execution order. It fits only
for \(w\le25\). This is sharp because all earlier prefix
exponents are at most w.

For a block of eight successive states let M count the distinct
lanes present for all seven transitions whose initial residue
lies outside \(\{\pm B^j:0\le j<L\}\) **or** whose word exceeds
25. Either condition forces a nonzero defect somewhere in
the block. A rotation residue could have some other representative
of higher energy. Ignoring such extra constraints only weakens
the count. Let \(g_i\) be the number of distinct entries used
at state i, and G the number used anywhere in the block.
Put \(c=4\) for individually chosen bits, or \(c=2\) if all
seven transitions are plain squares. Assign each counted lane
to any one of its nonzero defects. Then
\[
 M\le c\sum_{i=0}^{6}g_i g_{i+1}
 \le c\left(\sum_{i\ {\rm even}}g_i\right)
       \left(\sum_{i\ {\rm odd}}g_i\right)
 \le \frac c4\left(\sum_{i=0}^7g_i\right)^2,\qquad
 M\le c G^2.
\]
The second bound uses the capacity of each ordered pair over
the whole block. The first counts entry occurrences at separate
states, including repeated use of an entry. Neither requires
a persistent partition or uniqueness of the representation.
At full activity for 1,654,351 jobs this gives

| Transition bits | Minimum sum of eight sizes | Minimum distinct entries in the block |
| --- | ---: | ---: |
| Individual | 1,287 | 644 |
| All zero | 1,819 | 910 |

Rotations are a real exception. A lane starting at one and
using zero bits can stay at energy one indefinitely. On the
plain suffix of the [physical certificate](gfn_doubled_order.md)
a rotation with at least 24 squares left gives terminal
\(H=1\), which fails \(H^W=-1\). An algorithm detecting this
pattern could stop that lane early. The proof makes no lower
assumption on the number of lanes avoiding such an exit.

## Finite checks

The [driver](gfn_state_dictionary.py) used 80 nonzero
degree-below-four coefficient vectors over \(\{-1,0,1\}\),
with both multipliers. All 160 energy checks passed, as did
the six-step witness and all 128 words starting on a rotation.

For \(B=2^s D,\ N=B^{2^j}+1\), take the odd D coprime to
three in each displayed half-open interval. Remove every
strike at progression primes up to 255. Starting at the
exponent \(\lfloor D^{2^j}/2^{64}\rfloor\), process the last
64 bits of the odd exponent and then \(s2^j-1\) plain
squares. Record residues as ordinary unsigned base-B digits
of length \(2^j\), with \(-1\) used for the remaining residue
\(B^{2^j}\). Test rotations by direct membership in the signed
orbit, independently of this choice of digits.

| \(j,s\) | D range | Raw | Live | Prime | States before final \(j+1\) | Earlier rotations | Earlier duplicate slots |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3,11 | [1025,1281) | 86 | 37 | 5 | 5,476 | 0 | 0 |
| 4,12 | [2049,2305) | 85 | 60 | 4 | 15,060 | 0 | 0 |

Every modular endpoint agreed with direct powering and its
minus-one decision agreed with FLINT primality. Here \(D<2^s\)
gives the sufficient Proth order bound, and three is a nonsquare
at prime N since \(N=5\bmod12\). Each of the last \(j+1\)
states had respectively five and four rotation occurrences.
The counts describe these small grids and canonical representations.
The activity of full-size trajectories remains unmeasured.

## Follow-up on arbitrary representatives

After observing no duplicate canonical vectors, test a stronger
claim on the same trajectories. Ask whether **any** entry in
the box can represent two aligned states. Before testing the
pairs, derive a necessary low-digit filter and a complete
carry test. Check completeness by an independent enumeration
of a small box. Reuse of these trajectories makes this a
follow-up on the same data.

Let the bases be \(B,B'\), the canonical vectors \(C,D'\)
with coefficients \(c_j,d_j\), and the coefficient limit Q,
exclusive. Take \(Q=2^{40}\) on the physical grid and
\(Q=2^{2s}\) on the two small grids. Write g for their common
stride, 256 or \(2^s\). In all cases \(g\ge7\), both bases
exceed \(Q/2+1\), and \(3|B-B'|<B'\). A common entry satisfies
\[
 \alpha=C+(B-\zeta)U=D'+(B'-\zeta)V
\]
for integral U and V. At a largest absolute coefficient of U,
\[
 (B-1)\|U\|_\infty\le Q+B-2<3(B-1).
\]
Thus the magnitude is at most two. Since \(c_j\ge-1\),
a coefficient \(u_j=2\) would give an output at least
\(2B-3\ge Q\) for the bases used here. The same proof for V
bounds both carries in \(\{-2,-1,0,1\}\).

Set \(e_0=u_{L-1}-v_{L-1}\) and
\(e_{j+1}=v_j-u_j\). The change of sign at wrap follows
from \(\zeta^L=-1\). Equality requires
\[
 d_j-c_j=B u_j-B'v_j+e_j .
\]
Every difference must therefore lie in \([-3,3]\) modulo g.
This is the simple prefix filter. For the complete test the
first difference fixes \(e_0\) uniquely modulo g within that
interval. At digit j reduce the equation modulo \(B'\).
The four possible values of \((B-B')u_j\) are distinct modulo
\(B'\), so there is at most one choice of \(u_j\). Solve for
\(v_j\) over the integers and check its range. Finally require
\(e_L=-e_0\) and verify the coefficient limit on the reconstructed
entry. These conditions are sufficient by the displayed identity,
including on the exceptional canonical residue \(-1\).

At \(L=2,B=24,B'=32,g=8,Q=32\), enumerating the entire
coefficient box found 3,969 distinct pairs. The carry test
agreed on all 591,425 possible pairs of residues. On the
earlier aligned states the direct checks gave

| Grid | Pairs | Low residues compatible through 1, 2, 3, 4 digits | Consistent first carry step | Common entry |
| --- | ---: | --- | ---: | ---: |
| 3,11 | 98,568 | 361, 1, 0, 0 | 0 | 0 |
| 4,12 | 444,270 | 757, 1, 0, 0 | 1 | 0 |

An independent replay using direct modular powers reproduced
the rotation and low-residue counts. On these early states
there is no sharing across aligned lanes even with arbitrary
coefficients in the specified boxes.

### How concentrated would physical prefixes need to be?

Fix the first state. For k ordinary low digits of the other
state there are at most \(7\cdot4^k\) compatible prefixes.
Choose \(e_0\), then choose \(u_j\) at each digit. This forces
\(d_j\) as the residue in \([0,B')\), hence \(v_j\) and the
next difference. Allow one separate label for the exceptional
\(-1\) state. This support bound holds for actual trajectories.

For a sensitivity take \(M=6413294\) distinct bases and
at most \(T=333192839\) states per lane. Suppose that for
each cross-lane comparison in a specified set, conditional on
the first state, any particular four-digit prefix of the
second, including its separate exceptional label, has mass
at most p. The union bound gives
\[
 \Pr(\text{any common entry})\le
 {M\choose2}\,T^2(7\cdot4^4+1)p.
\]
Aligned comparisons can replace \(T^2\) by T. At \(p=2^{-122}\)
the first bound is below .001. For independently uniform
residues one can use \(p=(256\cdot3256033567)^{-4}\), since
each ordinary prefix occurs \((B')^{L-4}\) times. This gives
upper bounds \(2^{-46}\) over arbitrary pairs of times and
\(2^{-75}\) over aligned times. Independence between comparisons
is unnecessary. The conditional mass assumption has no
validation on physical powers. Shared initial states and
predetermined endpoints are obvious exceptions. The estimates
apply only to comparisons satisfying that assumption.

## Conditional price threshold

Use the [nominal paired plan](gfn_dither_budget.md) with
1,654,351 jobs and at least 332,192,650 binary steps per job.
Align by the number r of steps remaining, take states
\(0\le r<332192650\), and omit \(r<24\). The last \(8L-1\)
steps are plain on every lane. Partition \(24\le r\le8L-1\)
and \(8L\le r<332192650\) separately into disjoint eight-state
blocks, dropping leftovers and ignoring transitions between
blocks. This yields 8,388,605 plain and 33,135,473 other blocks.

**If every block has the full quota active**, the sum of the
local dictionary sizes is at least 15,258,872,495 entry
occurrences in the plain part and 42,645,353,751 in the rest.
With 31,557,600 seconds and all other costs free the permitted
average is at most **544.997 microseconds per occurrence**,
or 2,068.148 microseconds if pricing just the plain part.
Transferring the lower displayed paired phase price of
5.348248477 ms to each occurrence would give 9.813363 T4-years
or 2.586009 on the plain part alone. This is a price sensitivity.
Shared entries could be cached, constructed implicitly or
reused at another time with different costs.

A dense 41-bit record takes 42,991,616 bytes. At most 399 fit
in the [16 GiB scenario](fused.md), below even the smaller
full-block inventory. Streaming and regeneration can reduce
simultaneous storage. One full write per counted occurrence
at 320 GB/s would take 0.246513 T4-years. Five equivalent
transfers already exceed one year at full activity.

The count permits substantial compression over separate lanes
in principle. It supplies no implementation attaining that
compression. The [100,684.30 T4-year projection](gfn_dither_budget.md)
at zero additional conversion cost still includes screening,
retry, proof and independent replay allowances. This calculation
earns no discount. The next decisive test is to give an explicit
construction with noncanonical entries, count its active lanes
and distinct assignments at successive steps, and charge both
state generation and lane routing against the threshold.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_state_dictionary.py
~~~

The final low-priority M4 replay took 1.06 CPU and 1.08 wall
seconds, peak RSS 80,740,352 bytes. The first complete carry
check used 1.06 CPU and 1.12 wall seconds, peak RSS 80,855,040
bytes. The initial canonical checks and the preliminary
small-grid calculation used .70 CPU and .74 wall seconds
combined. No accelerator or target-size Euler powers were used.
