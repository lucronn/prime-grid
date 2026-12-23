# Pairing the signed targets in a common coordinate

## Protocol · 2026-12-20

Use the [projected coefficient](prime_norm_window_adjoint.md)
with both [signed schedules](prime_norm_window_bilateral.md).
Keep the original sampling, accepted uncertainty and
proof costs. Focus on a single requested scalar.
Use exact arithmetic on one low-priority M4 thread,
small cyclic controls and the physical short rank
words. No GPU, cloud runs, physical prime labels or
predictive holdouts.

1. Test the prime-researcher's translated partial
   Boolean sum. Center at a chosen rank and leave the
   lowest word of the mask free. Compare complete
   intervals of width \(S\) and \(2S\) using the
   actual endpoints. Require the parity including the
   omitted endpoint, both signed tags and every rank
   on short panels. Test ignoring the missing point.
2. Allow one common odd dilation of the cyclic
   coordinate before grouping. Seek a minimum number
   of low times high probes giving the desired
   multiplier as an identity on arbitrary raw tables.
   Give each probe its own translation and either
   sign. Allow proper dyadic residue sums for free.
   Compare the original normalization, arbitrary
   common odd units and independent units for each
   probe. Treat the single physical input separately.
3. Try to pair all possible ranks by reflecting
   around rank sums 65,535 and 65,527. Change the
   common dilation to center the quadratic there.
   Map each pair to complementary 16-bit labels,
   then to one free binary bit. Test every physical
   rank, tag and singleton, including a false
   orientation. Test the lower bound by showing
   that all pairs with close high coordinates have
   the same sum even modulo half the whole period.
   Check the translation argument in the quotient
   by free periodic probes. Verify a short exhaustive
   model and challenge the spacing assumption with a
   smaller word. Distinguish parity queries from
   field-valued linear identities.
4. Recalculate the block and proof budgets and price
   this result as a query count. A two-value sum
   needs a separately costed implementation before
   counting any calendar improvement.

### Refinements before measurement

Extend the endpoint test through \(4S\), using
the agent's reflection on the complete period of
the second unary series and the single missing
residue. For one-bit queries returning a whole
tag, keep the output components as another matrix
index. Try the sharp counts 65,535 and 65,524.
Check collisions between equal tags and separated
tags, and challenge the model by allowing unrelated
units for two-point probes. Use the scaled seven-
and eight-rank controls \(H=512,\ L=2H^2\cdot512\)
and an intentionally short panel. Enumerate every
odd unit that could give a close pair by solving
for its small signed difference. Cross-check the
generator by direct enumeration on the short panel.

### One more bit after the pairing replay

The prime-researcher obtained a short-interval
formula at \(8S\) with \((2^r-10)/18\) terms. Check
every residue six modulo eight at \(r=6,12\), in
both schedules. Compare the direct folded product
of the actual clips with a second evaluation by
cyclic bit rotations on only the proposed residuals.
Test removal of the single boundary term and the
extra toggle. Check distinctness and price the
residual list. Also test the tuned dilation directly
on selected endpoints using the full physical wheel
with the unused power of two reduced for the replay.

### Share the rank sum on a fixed endpoint

The inverse of \(2x^2+x\) varies affinely with
reversed rank modulo \(4S,8S\). Test all ranks
together with the [Euclidean word](inverse_lift.py)
recurrence lifted to dual numbers over both physical
fields. Include parity, both floor boundaries, negative
intercepts, a residual at \(8S\) and the two single
endpoint terms. Compare to direct tag accumulation
on the complete 65,535- and 65,528-entry codebooks
with a 3,000-bit surrogate exponent for \(H\).
Check selected inverses separately and break the
linearized derivative deliberately.

### Reduce the remaining interval

The weighted replay passed. Replace the
prime-researcher's residual period \(H/4\)
by \(\lambda=2^{\lceil(\log_2 S)/2\rceil}\).
Since \(S\mid\lambda^2\), the displacement is
affine on every class modulo \(\lambda\).
Pair the two classes mapping to each low residue.
Require one inverse and at most two ordinary
floor sums per rank and class. Verify every class
on the \(r=12\) panel. Try to annihilate a whole
class by merging all signed ranks. Multiply the
geometric rank polynomial by its binomial
denominator to test whether the short interval
is invariant under a nonzero shift. Check an
aligned counterexample when the order divides
the rank count. Charge the number of classes even
if the per-class cost were only one bit.

## Result

An odd change of the common coordinate pairs the
ranks. One free binary bit then selects a pair.
For the precise probe model below this is optimal
even with independently chosen origins, either sign
and all lower-period sums given for free.

| Word | Original chart, parity | Best common chart, parity or weighted linear sum | One-bit replies to recover tag |
| --- | ---: | ---: | ---: |
| 16 | 65,535 | 32,768 | 65,535 |
| 13 | 65,528 | 32,764 | 65,524 |

The middle column counts one query for a two-value
weighted sum. It could cost as much as two separate
reads. No full primality tests or years are saved
by this accounting alone.

There is a cheap exact sum of a selected subcube of
\(4S\) nonzero mask weights, including the actual
rank tag. One more bit gives a residual evaluation
with \(2^{83048201}\) classes in both schedules.
Every class survives exact merging of the rank shifts
on equal arguments. Computing just the remaining
scalar without visiting these classes is open.

## Probe model

Keep the [adjoint notation](prime_norm_window_adjoint.md)
\(S=2^{r-w}\), \(L=(128S)^2,\ H=S/2^{1427}\),
\(r=166096404,\ w=0,1\), and the actual odd wheel
\(W\). Reverse the rank by \(l=j_+-j\) with
\(j_+=\lfloor(n-1)/2\rfloor,\ 0\le l<n\) and
\(n=65535,65528\). The requested scalar is
\[
     \sum_l\omega_l E(A_l),\qquad
     A_l=Hl-6WH^2l^2\bmod L,\qquad
     \omega_l=1\ \text{or}\ \gamma^{j_++w-l}.
\]
Here \(E\) is the raw parity histogram of
\(s=(F-\nu_{\rm base})/[W(1+2m)]\bmod L\),
\(F=f(x)+g(v)\), \(f(x)=2x^2+x,\ g(v)=9v^2-2v\),
\(|x|<61S,\ |v|<29S\). The actual labels are
\(72\nu_l+17\) in reversed order with
\(\nu_l=\nu_{\rm base}+\Delta_l\).

Test identities as **functions of a raw input table**.
Choose one odd unit \(e\). A probe against the table
has a multiplier
\[
     a(z\bmod B)\,b(\lfloor z/B\rfloor),\qquad
     z=\pm e s+\delta\bmod L,\qquad B=2^{16}H .
\]
Each probe can use its own sign, translation and
functions. Include for free every multiplier of
period dividing \(L/2\). This includes every proper
dyadic residue class. Raw coordinates, Boolean
subcubes and bitwise Pascal transforms within each
side of the split fit the model. The lower bound is
on the number of scalar replies for arbitrary raw
tables. A formula exploiting a special property of
the one physical input can escape it.

### Close high rows form a matching

Use the common coordinate \(e s\bmod L\). The low
columns of the \(n\) selected positions are all
distinct because their pairwise difference has
valuation \(\log_2 H+\nu_2(i-j)<\log_2 B\).
Fold the high rows by adding rows half a cycle
apart. This kills every free multiplier. Call a
pair close if the folded high rows have circular
distance at most \(n\). For a close pair there is
a signed representative \(d_{ij}\) of \(e(A_i-A_j)\)
modulo \(L/2\) with \(|d_{ij}|<(n+1)B\).

For any two close pairs, the combination
\[
 (k-l)d_{ij}-(i-j)d_{kl}
   =-6eWH^2(i-j)(k-l)(i+j-k-l)\pmod{L/2}
\]
has absolute value below \(2(n-1)(n+1)B<2H^2\).
It is divisible by \(2H^2\), hence zero. After
division the remaining modulus is \(2^{2866}\).
The odd factors are units, and the product of the
three small differences has magnitude below \(2^{49}\).
Thus \(i+j=k+l\). All close edges have a single
reflection sum and no shared endpoints. Choose one
vertex per edge and every isolate. At least
\(\lceil n/2\rceil\) rows remain at mutual distances
greater than \(n\). With \(e=1\) there are no close
pairs since the span is below \(L/4\) and the
minimum gap is \(6WH^2-H\).

### The carry from an independent origin

Write \(T\) for one cyclic translation of a folded
high vector. For a given translated probe all high
slices lie in the span of \(b_i,Tb_i\), after
absorbing a constant shift and any reflection into
the choice of \(b_i\). Indeed the low word contributes
at most two consecutive carries. Folding commutes
with translation. Let \(V\) be the span of the
\(q\) vectors \(b_i\). Every target column must lie
in \(V+TV\) for linear reconstruction. Translating
all these columns by \(0,\ldots,n-1\) puts them in
\(\sum_{j=0}^{n}T^j V\), of dimension at most
\((n+1)q\). The selected distant rows give
\(n\lceil n/2\rceil\) distinct unit vectors up to
nonzero scales. Integrality forces
\(q\ge\lceil n/2\rceil\). With no close pairs it
forces \(q\ge n\). In particular changing the origin
of each mask independently fails to save a factor
of two in the original chart.

This argument applies over either field for linear
identities. For binary parity queries it also allows
adaptive queries and nonlinear decoding. Follow the
all-zero transcript including any free measurements.
Every raw table in the joint kernel gives the same
answers. The target linear function must therefore
factor through the replies by a linear map. This
allows the same proof on that transcript. The same
reasoning over the binary field works for a field
reply with one binary side, since an output-linear
map of the field over the binary field can be pushed
onto the other side. With two unrestricted field
sides and nonlinear decoding of binary inputs we
have only established the field-linear version.

### Attainment with one common multiplier

Take \((s_*,t)=(65535,0)\) or \((65527,4)\).
Set \(e=(1-6WHs_*)^{-1}\bmod L\). In this chart
\[
 eA_l+Ht=H(l+t)+6WH^2l(s_*-l)\pmod L .
\]
The identity follows by multiplication since \(L\)
divides \(H^3\). Equivalently divide the physical
difference by \(W(1+2m-Ps_*)\) with \(P=6WH\),
then add \(Ht\). The high term is identical on a
pair \(l,s_*-l\). Both low labels \(l+t\) are in
the 16-bit interval and sum to 65,535. In the first
schedule \(l=0\) is a singleton. All other ranks
are paired. XOR each of the 15 lower label bits
with the top bit. The two images differ in just
that top bit. A mask may leave it free and assign
the two field weights there. This gives the claimed
32,768 and 32,764 probes.

For binary inputs a weighted pair reply also
determines parity. A singleton mark gives one of
the two nonzero weights, and two marks give their
sum, distinct from both. This remains true when
the weights are equal. If only a single **binary**
reply is allowed per probe, append the output tag
bits to the high vector space instead. Each selected
column is a unit high vector times its nonzero tag.
Over the binary field distinct nonzero tag vectors
within a pair are independent, even when translated
to the same high row. Distinct components of the
matching have disjoint translated supports. The
preceding dimension proof therefore needs to discard
only one endpoint per equal-tag pair.

All 16-bit weights are distinct. At 13 bits, equality
on a close pair with common sum \(s'\) requires
\(2l=s'\bmod8191\). Only eight ranks occupy that
residue class, giving at most four equal-tag pairs.
At \(s'=65527\) all eight pair up. Use a binary
parity query on each such pair and individual reads
elsewhere. This attains 65,535 and 65,524 respectively.

Independent odd dilations per query fall outside the
shift proof. For instance, any two distinct positions
can be translated and scaled to \(0,2^v\), where
\(v\) is their difference valuation. For disjoint
partitions into ordinary bit subcubes there is still
a simple obstruction. The \(A_l\) have unique unordered
pair sums. Equality forces equal rank sums by reducing
modulo \(H^2\), then equal sums of rank squares by
division by \(2H^2\). Both are small enough for integer
equality. A coordinate subcube of dimension at least
two contains an additive parallelogram, which remains
one after any affine unit change. Thus a whole such
cube cannot lie inside this target set. This last
argument does not cover cancelling overlaps.

## A direct sum on a particular subcube

The probe bounds do not measure simplifications
specific to \(F\). In the centered identity use
\(Y=1+Z\bmod Z^L\). For one selected rank \(i\),
translate every \(A_l,s\) by \(-1-A_i\) together.
The product of the two powers \(Y^{-1-s}Y^{A_l}\)
is preserved. For \(M\mid L,\ M\le8S\), the rank
factor at every centered order \(L-M,\ldots,L-1\)
is now \(\omega_i\). Only rank \(i\) can have the
required high bits by the gap bound above. Summing
that subcube against the complementary orders gives
\[
             \omega_i\, [F=\nu_i\bmod M]_{x,v},
\]
where the bracket sums parity on the actual box.
Indeed summing the low masks leaves just the all-one
low residue of the shifted \(s\).

For the **whole rank sum** instead reassociate the
same product as
\[
          Y^{-1}\sum_{x,v,l}\omega_l Y^{A_l-s}.
\]
All coefficients of the first factor equal one.
Summing its last \(M\) centered orders now tests
\(F=\nu_l\bmod M\) simultaneously for all ranks,
since \(\sum_{j<M}\binom{A_l-s}{j}\) equals one
modulo two exactly when its low exponent is zero.
This step uses the new placement of the factors.
It does not identify the same partial sum in the
untranslated expansion.

### Through four times the scale

Use \(B_m(y)\) for the bit that the centered inverse
of \(f(x)=2x^2+x\bmod m\) lies in \((-S,S)\).
It exists uniquely by the odd difference quotient.
For the raw parity histogram \(R_m(y)\) the
actual endpoints give
\[
 R_S(y)=[y=0],\qquad
 R_{2S}(y)=[y\ne S],\qquad
 R_{4S}(y)=B_{4S}(y-2S).
\]
At \(S\) each interval is an even number of periods
minus zero. At \(2S\) the \(x\) residues occur with
odd multiplicity except at \(S\). For \(v\), a full
\(2S\) period cancels because \(g\) has period \(S\)
there, leaving just the omitted \(v=S\), of value
zero. At \(4S\) the \(x\) residues have parity one
in \((-S,S)\). The \(v\) interval contains 29
periods of length \(2S\) minus the residue \(S\).
A full period cancels by \(v\mapsto2/9-v\bmod 2S\).
Its two fixed residues differ by \(S\) and have
equal values modulo \(4S\). Now \(g(S)=2S\bmod4S\).
Physical \(\nu_l\) are six modulo eight. In particular
the first two replies per rank are zero and one.

### One more bit

Let \(T=2^r,\ \alpha=(T-1)/9\), an odd integer.
For every \(y=6\bmod8\) the next histogram is
\[
 R_{8S}(y)=B_{8S}(y+2S)+
       \sum_{t=(\alpha+1)/2}^{\alpha-1}B_{4S}(y-g(-2t)).
                                                        \tag{1}
\]
All sums here are binary. To see this, at \(8S\)
the \(x\) histogram is \(1+B_{8S}(y-4S)\).
The \(v\) interval reduces to \((-S,S)\) after
14 whole periods of length \(4S\). The odd \(v\)
give zero. They have period \(2S\) on this branch,
and the two fixed points of the reflection above
again give equal values. Complete the even \(v\)
to \([-S,S)\) by adding the missing term
\(1+B_{8S}(y+2S)\).

Pair the completed even residues by
\(v'=-2\alpha-v+2Sk\) in that interval. There are
no fixed even residues. Here \(k=1\) precisely for
\(v>S-2\alpha\), and \(k=0\) otherwise. The difference
\(g(v')-g(v)\) is \(4S\bmod8S\) precisely when
\(k-2^w\) is odd. Such pairs give \(B_{4S}(y-g(v))\).
Over **all** pairs their \(g\) values run once
through the multiples of eight modulo \(4S\).
Indeed the two even branches \(v=4q,4q+2\) give
\(g/8=18q^2-q,\ 18q^2+17q+4\), both permutations.
The total \(B_{4S}\) parity over those values is
\(S/4\bmod2=0\), by the \(x\) class six modulo eight.
Thus in both schedules use only the fringe \(k=1\).
Choose \(v=S-2t\) in the stated half interval.
Replacing it by \(-2t\) shifts \(g\) by \(2S\bmod4S\)
and flips the bit. Neither inverse endpoint is
possible modulo eight. There are \((T-10)/18\)
terms, an odd number, cancelling the extra one from
the missing endpoint. This proves (1).

### Summing ranks without a full-width inverse per rank

For either modulus \(m_0=4S,8S\) and any fixed
offset in (1), write \(X=f^{-1}(y_0)\bmod m_0\)
at the base. Since \(\Delta_l=WHl\bmod m_0\)
and \(H^2=0\bmod m_0\), all inverses are
\[
 X_l=X+H\kappa l\bmod m_0,\qquad
 \kappa=W/(4X+1)\bmod (m_0/H).
\]
Neither endpoint is possible. The bit is the
difference modulo two of
\(\lfloor(X+H\kappa l\pm S)/m_0\rfloor\).
Divide by \(H\), flooring the intercept first.
The reduced moduli are \(2^{1429}\) and \(2^{1430}\).

Use the [Euclidean floor word](inverse_lift.py)
over the dual numbers \(\epsilon^2=0\) in the
selected binary field. Let a horizontal step have
multiplier \(1\) or \(\gamma^{-1}\) and emit one
at its current prefix, and a vertical step have
multiplier \(1+\epsilon\) and emit zero. The
\(\epsilon\) coefficient of the prefix sum is
the required weighted floor parity before the
constant rank factor. To build the word, remove
whole slope and intercept multiples by repetitions.
For reduced slope \(a\), start \(b\) and modulus
\(m'\), the rises occur at
\(\lceil(jm'-b)/a\rceil,\ 1\le j\le
\lfloor(an+b)/m'\rfloor\). Exchange the two axes
between the first and last rises and recurse with
modulus \(a\). Include the initial, final and zero
height cases. Binary powering suffices for repetitions.
This gives one full inverse plus small word operations
at \(4S\), and one such calculation per term in (1)
if evaluated literally.

### Group the longer residual into classes

Put \(\lambda=2^{\lceil(\log_2 S)/2\rceil}\)
and \(M=S/\lambda\). Define \(G(t)=g(-2t)\).
The full preimage of the residuals in (1) modulo
\(S\) is \(1\le t<\alpha\). Indeed
\[
 G(t)-G(u)=4(t-u)(9(t+u)+1).
\]
Exactly one factor after four is odd. Equality
modulo \(4S\) means \(u=t\) or \(u=\alpha-t\bmod S\).
The same argument modulo \(4\lambda\) pairs classes
\(a,\alpha-a\bmod\lambda\) without fixed points.
Take one class per pair. Within it let \(t=t_0+\lambda q\)
run through the actual interval. Then
\[
 G(t)=G(t_0)+4\lambda(18t_0+1)q\bmod 4S
\]
since \(S\mid\lambda^2\). At \(8S\) the extra
carry merely exchanges the two lifts of a \(4S\)
test. With \(X=f^{-1}(\nu_{\rm base}-G(t_0))\bmod4S\)
the entire class has inverses
\[
 X+4\lambda
      \frac{WHl/(4\lambda)-(18t_0+1)q}{4X+1}\bmod4S .
\]
For each rank, two ordinary [floor sums](pell.py)
over consecutive \(q\) suffice after dividing by
\(4\lambda\). These sums now have about 83 million
modulus bits. The row count is \(\lambda/2\).

**All these classes survive merging equal arguments.**
Lift each \(B_{4S}\) to the sum of its two \(B_{8S}\)
lifts separated by \(4S\). In one low class measure
offsets in units of \(4\lambda\), modulo \(2M\).
Before the rank sum the support projects modulo
\(M\) to a nonempty proper interval in an odd
coordinate, with two copies in the larger cycle.
Let \(D(z)\) denote the lifted polynomial including
the boundary term if present. With \(d=WH/(4\lambda)\)
and \(\rho=1\) or \(\gamma^{-1}\), multiply the merged
rank sum by \(1+\rho z^d\). It gives
\[
                 (1+z^{dn})D(z)
\]
up to the common nonzero tag, since \(\rho^n=1\).
The shift \(dn\) is nonzero modulo \(M\) since
\(M/\gcd(d,M)=2^{1429}\). No nonzero shift
stabilizes the short interval on that cycle.
In the zero class the extra \(2S\) endpoint instead
makes the lifted support odd in size. A nonzero
translation of a dyadic cycle has even orbit size,
so this class also survives. Thus every one of
the \(2^{83048201}\) low classes retains a nonzero
formal multiplier in both signed schedules.

This conclusion charges a method that constructs
the separate class results. It allows cancellations
between different arguments evaluated on the actual
inverse function. Also, the \(8S\) partial scalar is
only one possible stage of a complete calculation.

## Checks and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_pairing.py
~~~

The [replay](prime_norm_window_pairing.py) checked
868 endpoint classes, 900 translated subcubes and
52,080 live masks. All 6,240 classes six modulo eight
matched at \(8S\), with 460 distinct residuals in the
four fixtures. Omitting the boundary changed 1,560
answers and the missing toggle changed all 6,240.
The 64 residual classes at \(r=12\) passed 480
rank checks, with 454 distinct offsets. Thirty
inverse controls and 12 full weighted or parity
runs passed 786,378 rank contributions. Omitting
the derivative broke 24 of the inverse controls.

The two larger close-graph panels each cover 131,072
odd units, solving for just the 1,116 and 1,652
having any potentially close edges. All 3,360 edges
obeyed the matching rule. On the deliberately short
panels all 256 graphs violated it. All 192 translation
checks passed, 154 needing the additional shift.
The dilation identity passed 27 toy positions and
12 lifted full-wheel positions. A reversed sign
broke 25 toy cases. All 131,063 actual rank labels
and weights were checked in the pair decoder.
The wrong pair orientation changed both recovered
words in the deterministic binary input tests.

Independent prime-researcher checks included 260
dilation and translation cases, 288 next-bit reads
and 1,024 projections on 512 residual classes,
including the extra boundary terms. Four low-priority
M4 runs used 11.91 CPU seconds, 12.52 summed wall
seconds and 76,922,880 bytes peak RSS. Moving an
invariant large integer division out of the replay's
control loop reduced measured CPU from 9.10 seconds
to 1.06 for the final run including the class tests.
Agent controls included .009 timed CPU seconds and
short local checks. No GPU, cloud, production labels
or predictive holdouts.

On the [signed plan](prime_norm_window_bilateral.md)
charge up to 255 separate block parities plus one
weighted selection word. The paired identity uses
at most 8,388,608 or 8,387,584 probes at this
accounting. The allowance per probe including all
unpriced work is 2.265 or .271 seconds. The identity
still needs access to the two represented-norm
parities inside each pair. No costed implementation
makes those reads cheap.

The wheel through 1,024, no prior exclusions, 256
independent blocks and over \(2^{166096547}\) prime
choices per position under Dirichlet GRH apply.
The ordinary conditional floors .500543965115 and
.500516202520 require all remaining work to fit
18,997,023 or 2,276,072 seconds. The earlier budget
includes the sampled inputs, slot charges, one or
eight primaries at about 2,388,706 seconds each,
independent verification at 2,471,887 seconds and
75 reserve days. The [direct independent estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years on a T4 with a concurrent
M4 thread. No discovery or change to the December 20
[EFF listing](https://www.eff.org/awards/coop)
and [proof and publication rules](https://www.eff.org/awards/coop/rules).

Next test the involution \(x\mapsto4-x\) on the
actual inverse tests in (1). It preserves the
residue six modulo eight and the centered interval
except near its two ends. Transport it through
\(G(t)\), retaining both lifts and rank shifts.
Measure how many contributions it can pair inside
the interval and how much it costs to find the
ones crossing the boundary.







