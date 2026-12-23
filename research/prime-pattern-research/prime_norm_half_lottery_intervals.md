# Full inverse intervals for the guarded packet

## Protocol · 2026-12-20

Continue the [block calculation](prime_norm_half_lottery_blocks.md)
on the [same guarded packet](prime_norm_half_lottery_euler.md).
Try a full-precision inverse before reporting any pair. Seek a
way to skip almost all of the first coordinates for free, including
on branches where the full inverse misses the real cut. Count work
even on empty nodes. No physical search, fitted ranking or new
prime sample. Use the existing one-thread low-priority setup.

* Split the signed first parameter as \(u=2v+e\). Compare an
  independent direct signed product with the inverse of the second
  quadratic, a row expansion of degree two through modulus \(F\)
  and a row secant through \(16B^2\) followed by exact substitution.
  Compare the hit **lists**, including repeated representations,
  both signed ends, empty turns and out-of-range turns. Check the
  last affine bit, the second-order correction, all rejected
  coordinates, and an incorrect tangent or omitted lower endpoint.
  Count floor sums including bisections. Require at most two full
  hits per first coordinate under the large-modulus condition on
  the row Vandermonde. Test triples on the other side of that
  condition. Cross-check affine hit and repeated-hit means by
  exhaustive enumeration of small uniform offsets and odd steps.
* Use \(B=2^j,\ j=3,4,5,6\), \(F=2^{3j+5}\), two or four rows,
  slopes \(B,3B,5B\), origins \(F+z,\ z=0,7,29\), clipped
  through \(3F\). Compare all integer turns by looking up actual
  degrees. Test a separate guarded cut with a single core column,
  the excess positive turn protected by 5, a step divisible by 25,
  and independently counted positive norms. Exercise both zero
  and nonzero spurious turns without guards. Reject an exact rule
  on any disagreement. The small grids need only reproduce the
  algebra, not the physical density or guard count.
* Test the best possible signed min/max rejection on consecutive
  intervals and dyadic progressions. Give the tree the exact extrema
  free. Accept a whole node when every value fits. Also test an
  adaptive tree which can choose a different bit at each node.
  Compare the canonical signed cut with a cut translated to begin
  at zero. Count leaves, internal nodes, raw input inspections
  and true hits separately. For \(2^s\) first arguments starting
  at zero, \(s=4,6,8\), use both branches and three origins
  \(0,1,2^{2s-1}+7\) modulo \(2^{2s+3}\). Check the adaptive
  optimum by dynamic programming. For longer grids
  \(s=10,12,14\) compare the two fixed orders only. Include
  a negative control with a perfectly ordered modular permutation.
* Test a two-point estimate for inverse values at distance \(h\).
  The goal is at least .49 of consecutive edges with opposite
  sides of the signed cut, uniformly at physical size. Aim for the
  same result on edges flipping each individual bit even after
  restricting the lower vertex to that bit being clear. Derive a
  lower bound for the adaptive tree from its average depth.
  Check the first several Taylor valuations, shifted differences,
  the case of cancellation between two harmonic weights and the
  high-bit filter under a translated cut. Use starts
  \(-7,0,5\), targets \(0,1,17,73\), both branches and shifts
  \(1,3,-5,2,16,2^{15},2^{31}\). Verify phase truncation
  and its linear differences against the direct inverse.
  Include a case in which relying only on the cubic order fails.
  Small-grid frequencies serve as diagnostics. A physical bound
  requires proof independent of the observed frequencies.
* Use only exponent arithmetic for the real widths. Charge
  extraction against both the four-word and eight-packet budgets,
  including the earlier proof, independent replay, guard costs
  and reserve. Report any savings as operation counts until
  independently timed. Reject explicit enumeration above budget
  even at one bit per item and 320 decimal GB/s. Preserve the
  direct estimate unless an affordable method passes.

### Endpoint correction before the tree replay

The row and multiplicity checks passed. The first tree assertion
caught a factor of two in my endpoint formula. For \(g(t)\le F\)
divide \(-3\pm\sqrt{9+32F}\) by **16** and round inward.
Keep the independent four endpoint inequalities. Increase the
mixed-difference test modulus from 112 to 160 bits so that the
last jump also works in the 24 small-precision cases outside
the valuation test. Keep all previous inputs.

## Result

The full inverse lets us screen a whole packet at each first
coordinate, with two floor sums when the first strip is empty.
A signed min/max tree cannot skip most of that initial work.
On even one branch and one row, every choice of guards, slope
and anchor gives almost exactly **half the edges** changing
sides of the cut, for consecutive inputs and for flipping any
one input bit. Even adaptive bit choices need more than
\(2^{83048197}\) leaves in this model. Moving the cut to the
lower endpoint eliminates this particular obstruction. It
requires a way of computing a minimum or threshold count
without first listing the inputs.

### Shared inverse and the last affine bit

Retain \(H=332192840,\ k=H/2,\ m=H-59,\ F=2^m\),
\(b=110730997,\ B=2^b\), \(n=32767,\ R=1024\).
Take \(E_r=E+\Delta r,\ \Delta=BG\lambda\) on the
[guarded law](prime_norm_half_lottery_euler.md). Clip both
degrees individually through \(I=(401408+n-1)F+F/4-1\).
For \(u=2v+e,\ e=0,1\), write
\[
 a(v)=6v^2+(6e-1)v+e,\quad g(t)=8t^2+3t .
\]
Use the actual signed cut \([l,h]\) for \(g(t)\le I\).
It contains zero and has length below \(2^k<F/2\).
Both maps are permutations at every dyadic precision by
their odd difference quotients. Define
\(T(v)=g^{-1}(E-a(v))\) in the 2-adic integers and
\(y=16T(v)+3\). Then the inverse on row \(r\) is
\[
 T_r(v)=T(v)+\Delta y^{-1}r-8\Delta^2y^{-3}r^2\bmod F.
                                                               \tag{1}
\]
Substitution cancels both low orders and \(3b>m\).
Center the result at zero and test the cut. On a hit return
\(i=(a(v)+g(t)-E_r)/F\). The rectangle and the 835,582
inert guards exclude all turns outside \(0\le i<n\), even
in a subinterval. The parity and address word XORs
\((1,\beta^{nr+i})\) for every returned pair. There is
no need to enumerate separate turns.

Put \(Q=16B^2,\ W=16B\). Since \(r^2=r\bmod2\), replace
the last \(r^2\) in (1) by \(r\) modulo \(Q\). At \(2Q\)
the second difference has valuation exactly \(2b+4\),
so this is the final precision for an affine rule on
three or more successive rows. An economical equivalent
uses \(t_*=T(v)\bmod B,\ t=t_*+Bw\):
\[
 w=(16t_*+3+8B)^{-1}
       ((E-a(v)-g(t_*))/B+G\lambda r)\pmod W .                \tag{2}
\]
Here \(8Bw^2=8Bw\bmod W\). Thus the first root lift
requires only \(b\) bits. After computing the divided
offset, use two [floor sums](pell.py) on the row index
for the number inside the clipped interval. On a positive
count bisect the index interval, reusing each known
endpoint count. For \(j\) survivors this costs at most
\(2+2j\log_2 R\) floor sums per first input, then \(j\)
exact integer substitutions. The replay checks the secant
version directly. Counting the \(Q\) residues before the
last substitution is insufficient.

In fact **at most two** rows give full hits for any
one first input. Any three hits have determinant in
the \((r,t)\) plane divisible by \(Q\) by (2) and
of magnitude at most \((R-1)(h-l)<Q\), by maximizing
over rectangle corners. So it is zero. However (1) gives
that determinant modulo \(F\) as
\[
 -8\Delta^2y^{-3}(r_2-r_1)(r_3-r_1)(r_3-r_2).
\]
Its valuation is at most \(2b+3+27<m\), impossible.
This is an upper bound on the output per input, with
no loss of true hits. The script also tests smaller
moduli where collinear triples do occur.

### How much survives the row filter?

Take \(s=k-24=166096396,\ N=2^s\). The subintervals
\(0\le v,t<N\) lie inside the actual cut on either
branch. At \(p=b+2\) the [uniform second-lift
theorem](prime_norm_half_uniform.md) applies with
\(Q=2^{2p}\). Multiply the equation by three and use
\(-3v\) or \(3v+1\) on the first coordinate. In the
subrectangle on every row there are
\[
 N^2/Q=2^{110730794}
 \quad\text{matches up to relative error }<2^{-864750}.
\]
This includes matches later failing at full precision.
There is at most one \(t\) per \(v\) on a given row.

For the mean over the two uniform words, fix the first
input in this range. In (2) the starting residue is
uniform modulo \(W\) and the step is independently
uniform on the odd residues. The anchor and slope
lengths cover the required powers since \(G,P\) are
odd. For rows zero and one with the second coordinate
in this subinterval there are \(L=N/B\) successive
allowed \(w\)'s, \(L\) even. The probability of two
affine hits is exactly \((L/W)^2\), because the second
value runs over the opposite parity. Thus the expected
number of first inputs with both hits is
\[
                 N(L/W)^2=2^{55365192}.
\]
For gap of valuation \(j\), the conditional second
residue is uniform in the class shifted by \(2^j\)
modulo \(2^{j+1}\). The same probability holds when
\(2^{j+1}\mid L\), as it does here. This calculation,
suggested by a prime-researcher, is a mean. It does
not presume concentration or independence across
first inputs. The full hits on the entire packet have
mean below \(.955Rn\) by the earlier signed divisor
bound. No pairs are dropped on probabilistic grounds.

### Two inverse values at once

Here is a deterministic estimate for the signed tree.
Freeze any row, branch and target in \(T\). Let \(v\)
be uniform in \([0,N)\), \(0<|h_0|<N\). Write
\(X=T(v)/F,\ Y=T(v+h_0)/F\) on the unit circle, using
residues modulo \(F\). For arbitrary circular intervals
\(A,D\), we obtain
\[
 \left|\Pr[X\in A,Y\in D]-|A|\,|D|\right|<2^{-131056}.       \tag{3}
\]
The same holds after keeping exactly those \(v\)
with a specified bit among the \(s\) low bits clear.
In (3) the bars on intervals denote normalized lengths.
There is no random-phase hypothesis.

**Local coefficients.** Write \(T(v+z)-T(v)=\sum_{j\ge1}c_j(v)z^j\)
and \(\nu=\nu_2\), allowing infinity at zero. Put
\(A_0=12v+6e-1,\ y=16T(v)+3\). The series is
\[
 \frac y{16}\left(\sqrt{1-32(A_0z+6z^2)/y^2}-1\right).
\]
The root is one modulo 16. At degree \(j\) the
binomial summand with index \(i\) has valuation
\(j+3i-4-\nu((j-i)!)-\nu((2i-j)!)\).
As in the [Newton argument](prime_norm_half_curve.md),
increasing \(i\) by \(l>0\) from \(\lceil j/2\rceil\)
raises the valuation by at least
\(3l-\nu((2l+(j\bmod2))!)>0\). Consequently
\[
 \nu(c_j)=2j-4+\operatorname{popcount}(j)+(j\bmod2).
\]
The series converges at all integral arguments.
Writing \(t=\nu(h_0)\), all coefficient changes
under the shift are divisible by \(2^t\). In
\(c_3(v+h_0)-c_3(v)\) the leading change
\(4c_4h_0\) has valuation \(7+t\), strictly smaller
than all subsequent terms. For the fourth coefficient
\(5c_5h_0\) gives exactly \(9+t\).

**Harmonic cancellation.** For integer weights \(a_1,a_2\)
of magnitude at most \(2^{524288}\), not both zero, put
\[
 L(v)=a_1T(v)+a_2T(v+h_0),\quad
 i=\nu(a_1+a_2),\quad j=t+\nu(a_2),\quad w=\min(i,j).
\]
Every nonconstant coefficient is divisible by \(2^w\).
After subtracting a constant and dividing by \(2^w\)
use modulus \(2^M,\ M=m-w\ge m-k-524288\).
If \(i\ne j+2\) take degree \(d=3\). Its coefficient
has valuation \(\min(i+5,j+7)-w\le7\).
If \(i=j+2\) take \(d=4\). The two valuations before
normalization are \(i+5,j+9\), hence the coefficient
has valuation seven. In either case the normalized
coefficient multiplied by \(d!\) has valuation
\(c\le10\) independent of the expansion point.

A prime-researcher supplied the following smoothing
argument. Allow any extra real linear phase. For
\(r=d-1,\ z=\lfloor M/d\rfloor\), replace \(v\)
by \(v+2^z(u_1+\cdots+u_r)\), averaging over
independent \(0\le u_i<2^{10000000}\).
Endpoint variation changes the normalized exponential
sum by less than \(2^{-10000000}\), since
\(z\le110730927\) and \(s=166096396\).
For the smoothed mean apply Cauchy–Schwarz successively
to all variables except \(u_i\) at step \(i\), then
expand the square in that variable. Its absolute
value to power \(2^r\) is bounded by the mean
over paired jumps of the absolute base average of
the \(r\)-fold differenced phase. The arbitrary
linear term has disappeared.

Equal jump pairs cost at most \(3\cdot 2^{-10000000}\).
For the rest set \(\delta_i=2^z(u_i-u'_i)\) and
\(P_0=M-c-\sum_i\nu(\delta_i)\). Then
\[
             11390000<P_0\le110730930<s .
\]
In every complete block of length \(2^{P_0}\) pair
the two halves. The additional jump \(2^{P_0-1}\)
makes a mixed difference of order \(d\). Its first
term has valuation \(M-1\) by the definition of \(c\).
Each higher term is divisible by the product of all
jumps times another jump factor, by expanding the
monomial after differencing. Each jump has valuation
greater than \(c\). Thus these terms vanish modulo
\(2^M\). The paired exponentials cancel exactly and
there is no incomplete block. Taking the \(2^r\)-th
root and allowing the smoothing error gives bias
below \(2^{-1249998}\).

The mask for bit \(a\) clear is the first half of a
period \(2^{a+1}\). Its normalized Fourier coefficients
have sum of absolute values below \(2+\log(2^{a+1})\)
by the geometric sum bound and harmonic summation.
Its mean is one half, so conditioning costs less
than \(2^{30}\) including normalization. Its Fourier
frequencies are allowed by the extra linear phase.

**Arcs and endpoints.** Enlarge or shrink each arc by
\(\eta=2^{-131072}\) at both ends and convolve its
indicator with the uniform kernel on \([-\eta,\eta]\).
Use the empty or full circle at a collapsed or saturated
endpoint. These bound even half-open indicators on both
sides and change the integrals by at most \(2\eta\).
Fourier coefficients are bounded by one and, off zero,
by \(1/(\eta j^2)\) in magnitude. Truncation at
\(2^{524288}\) costs at most \(2^{-393215}\) in
supremum norm per factor. The product contains fewer
than \(2^{1048580}\) harmonic pairs, so the preceding
bias bound including the mask proves (3).

### Cost of the interval strategies

Give a node the signed minimum and maximum of its
inverse values at no charge. A successful rejection
requires either all below \(l\) or all above \(h\).
Also allow accepting a whole node inside the cut.
The Boolean indicator for being strictly above \(h\)
is constant on every terminal node. Its circular arc
is \([(h+1)/F,1/2)\), of length within \(2^k/F\)
of one half. Applying (3) to the two opposite choices
of side shows disagreement probability within
\(2^{-131052}\) of one half. For consecutive inputs
discard the last edge outside the interval, costing
at most \(1/N\). For edges flipping bit \(j\), take
\(h_0=2^j\) and condition on that bit being clear.

* A partition into consecutive terminal intervals
  needs more than \((1/2-2^{-131050})N\) pieces
  since each change requires a boundary. For a fixed
  order of bit splits each disagreeing pair along
  the last bit forces two singleton leaves. This
  gives the same lower bound including low bits first.
* Allow any choice of the next bit at each node.
  If flipping a bit changes the indicator at a
  particular input, its path must read that bit.
  The expected depth therefore exceeds
  \(s(1/2-2^{-131050})\). Under a uniform input
  each nonredundant path of depth \(d\) has probability
  \(2^{-d}\). The leaf entropy equals the expected
  depth and is at most the logarithm of the leaf count.
  Hence more than \(2^{83048197}\) leaves are needed.
  This also applies to rectangular trees that split
  row or branch bits, by restricting to one fixed
  row and branch.
* Translate by the actual lower endpoint. Now the
  test is \((T(v)-l)\bmod F<h-l+1\). The true minimum
  on any node suffices to reject it. An exact minimum
  oracle can enumerate \(j\) hits with at most
  \(1+2sj\) binary node visits. But merely retaining
  inputs with the first 100,000 high bits of this
  translated residue zero leaves over
  \(2^{s-100001}\) inputs by (3) with the second arc
  full. Every hit lies among them. This bounds listing
  those inputs. It leaves open a direct computation of
  the minimum or count. The signed tree lower bound
  uses its stated terminal rule. An aggregate formula
  need not compute the signs or visit such a tree.

### Measurements, costs and interpretation

Replay [the integer checks](prime_norm_half_lottery_intervals.py)
on the existing M4 with one low-priority thread:

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_intervals.py
~~~

* On the 72 ordinary grids all three lists agreed on 899
  hits including 204 negative and 564 positive turns.
  There were 241 row and turn combinations with repeated
  representations. The direct row check used 673,596
  inverse values. The strip method started at 224,532
  first inputs, rejected 182,134 immediately, used
  592,128 floor sums and visited 367,596 nodes including
  250,427 rejects. It checked 45,637 affine survivors.
  The tangent lost or added 44,804 strip memberships.
  Dropping the quadratic term changed 1,114 full tests,
  and omitting the lower endpoint lost 11 hits.
* All 75 one-turn grids agreed with independently
  enumerated positive norms for the core. The three
  guarded origins had no aliases. An unprotected turn
  contributed at 24 other origins. The 72 affine mean
  checks and 720 determinants passed, with 92 collinear
  triples on smaller grids. All 168 shifted coefficient
  tests and 1,008 mixed differences passed, including
  240 cubic cancellations.
* The six trees at each size used the exact extrema
  implicit in the materialized signs. Visits include
  internal nodes and every rejected leaf. Obtaining
  the signs first required the full input column.

| Bits | Inputs | Full hits | Consecutive changes | High bit first | Low bit first | Adaptive | Translated high first |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 96 | 2 | 40 | 138 | 114 | 98 | 22 |
| 6 | 384 | 4 | 188 | 534 | 526 | 342 | 50 |
| 8 | 1,536 | 2 | 746 | 2,188 | 2,150 | 1,320 | 38 |
| 10 | 6,144 | 3 | 3,052 | 8,768 | 8,762 | — | 66 |
| 12 | 24,576 | 2 | 12,235 | 35,348 | 34,984 | — | 54 |
| 14 | 98,304 | 3 | 48,863 | 140,988 | 140,220 | — | 88 |

At 14 bits, 70,494 high-first and 70,110 low-first signed
leaves rejected. With the translated cut there were 44
rejected high-first leaves. The ordered two-color control
used three visits at every size. The two timed local runs
including the endpoint correction used 8.36 CPU seconds,
8.55 summed wall seconds, 79,413,248 bytes peak RSS.
No GPU, cloud or physical candidates were used.

One bit per explicit item at 320 decimal GB/s allows
less than \(2^{67}\) items per year. The initial scan,
listing affine survivors and the signed tree each
exceed that separately. Retain zero prior exclusions
and the [packet prices](prime_norm_half_lottery_euler.md).
At every fixed slope and slot the supply exceeds
\(2^{178011489}\) eligible prime anchors under Dirichlet
GRH. Four 26-bit answers would give a .50888450
conditional floor with 15,375,460–17,368,890 seconds
left. The eight-packet alternative allows up to 800
million reports at a hypothetical .005 seconds each,
leaving 11,106,690–13,100,394 seconds with a .51685424
floor including overflow. Both budgets already charge
setup, input, position and output fees, 75 reserve days,
the trace-four proof and independent signed replay at
553,654,609 squares and 996,578,221 linear operations
each. The work still to price includes guards, CRT,
labels, search, decoding, retries and verification
overhead. Neither strategy supplies an affordable search.
The [direct projection](prime_near_precision.md) stays
at 139,017–159,354 years for 50% on one M4 thread and
one T4 at pilot prices under independent final survivors.



