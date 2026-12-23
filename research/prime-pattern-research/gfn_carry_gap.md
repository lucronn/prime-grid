# A constant disagreement bound for physical tripling carries

## Protocol · December 21, 2026

The [period proof](gfn_carry_period.md) gave disagreement
above \(1/(3B)\) for every nonrotation on large prime
cosets. The [reverse study](gfn_carry_reverse.md) found
that aggregation modulo two can lose a real trace stride
even when the carry changes. Instead of summing all
positions modulo two, ask whether a small random sample
contains a position that witnesses the change.

Predict disagreement **above one fifth**, uniformly in every
nonrotation unit on the physical grid, including composites.
Amplify a small additive displacement by an integer, then
treat multipliers with small signed base coefficients by
averaging independent digit variables. Audit the rounding
and probability bounds by integer inequalities. Check
the change of variables, the two branches of the shift
argument, and the predicted threshold on all nonrotation
units at L two through B=64 and L four through B=8, even
B coprime to three. Report failures of the physical threshold
outside its assumptions. Check explicit multipliers with
one, two and several terms, including overlapping shifted
supports and negative coefficients. Count the required
point probes for one shift and all nine odd axes, and
distinguish random witnesses from a guaranteed exclusion.
One low-priority thread, no physical candidate or accelerator
work. Charge obtaining the multiplier separately.

### Stronger threshold before replay

Independent review replaced the first amplification case
by a fixed multiplier three and suggested a margin of
\(43/200\). Check that threshold too, with a signed
coefficient sum cutoff of 105, interval radius \(1/(16n)\)
and the same small panel. Include the prime coset transfer
error in each margin. Measure the sample counts for a miss
budget \(2^{-64}\).

## A uniform bound

For the physical \(L=2^{23}\), \(2^{39}<B<2^{40}\),
even B coprime to three, let \(N=1+B^L\) and
\[
 b(t)=[1/3<\{t\}<2/3],\quad f(t)=1-2b(t),\qquad
 w(x)=\sum_{i=0}^{L-1} b(B^ix/N)\pmod2 .
\]
For **every** unit \(u\notin\langle B\rangle\),
\[
               \epsilon(u)=\Pr_x[w(ux)\ne w(x)]>43/200
\]
on uniform residues. This also holds on every multiplicative
coset of index at most \(2^{333+4L}\) at a prime, by the
[transfer bound](gfn_carry_period.md#passing-to-each-large-coset-at-a-prime).
All margins below allow for its error \(2^{-60}\).

### Amplifying an additive shift

Let \(D(a)=\Pr_x[w(x+a)\ne w(x)]\). Adjusting the two
endpoints in this comparison and using the unit permutation
gives
\[
   |D(ku)-D(k)|\le 2\epsilon(u),\qquad D(k)\le 2k/(B-1)
\]
for every positive integer k. The second inequality follows
by translating a middle-third interval by \(kB^i\) grid
positions and summing its two endpoint losses.

For shift u use the centered fractions \(y_i\) of
\(B^iu/N\), \(p_i=2\min(|y_i|,1/3)\), \(S=\sum_i p_i\).
The [independent digit comparison](gfn_carry_period.md#separating-rotations-by-additive-shifts)
gives
\[
 \left| D(u)-\tfrac12\left(1-\prod_i(1-2p_i)\right)\right|
 \le E=4L/B+1/N .
\]
This holds for any shift. If some \(p_i\ge1/2\) the product
is at most \(1/9\). Indeed, either it is nonpositive or
at least two factors have magnitude at most \(1/3\).
Consequently \(D(u)\ge4/9-E\), sufficient with \(k=1\).

Now all \(p_i=2|y_i|<1/2\). If \(S\ge1/3\), choose
\(k=3\). Otherwise use \(k=\lceil7/(6S)\rceil\), so
\(7/6\le kS<3/2\). In both cases every \(kp_i<3/2\).
Thus any \(kp_i\ge1/2\) places \(ky_i\) at distance at
least \(1/4\) from an integer, giving \(D(ku)\ge4/9-E\).
If there is no such coordinate, all new probabilities
are exactly \(kp_i\), hence
\[
                     D(ku)\ge(1-e^{-2kS})/2-E .
\]
At \(k=3,\ S\ge1/3\), this gives
\(D(ku)-D(k)>.43227\).

In the other case let
\[
 n_i=By_i-y_{i+1}\in\mathbb Z,\quad y_L=-y_0,\qquad
 n=\sum_i |n_i|\le(B+1)S/2 .
\]
Here \(D(ku)\ge4/9-E\) since \(e^{-7/3}<1/9\).
If \(n\ge106\), then
\[
 D(ku)-D(k)\ \ge\
 \frac49-E-\frac{3(B+1)}{212(B-1)}>.43023 .
\]
It remains to handle small n, which can arise when u
has a short signed expression in the radix.

### Integrating selected digits

Put \(a_j=n_{L-1-j}\). By telescoping,
\(\sum_j a_j B^j=Ny_0\equiv u\bmod N\).
Index an L-vector z by extending \(z_{i+L}=-z_i\), and
write \((Uz)_i=\sum_j a_jz_{i+j}\). On the circle the
coordinate vector of ux is exactly U applied to that of x.

For x uniform on nonzero residues, each \(B^i x/N\bmod1\)
has a leading digit coming from a distinct digit of the
uniform length-L word \(x-1\). Replace each fraction by an
independent uniform point \(z_i\) inside its leading digit
interval. The resulting coordinates are independent uniform
on the circle, and each changes by at most \(1/B\). Each
output of U changes by at most \(n/B\) in circle distance.
Every output is marginally uniform since its row has a
nonzero integer coefficient. Charging neighborhoods of
the two boundaries for all input and output coordinates
shows
\[
 \left|\epsilon(u)-
 \frac{1-\mathbb E\prod_i f(z_i) f((Uz)_i)}{2}\right|
 \le 4(n+1)L/B+1/N .
\]

For a single nonzero coefficient its absolute value a
is at least two, since unit rotations are excluded.
The integral of \(f(t)f(at)\) is \(-1/3+4Q\), where
Q is the measure of the middle third mapped back into
itself. At most \(\lfloor a/3\rfloor\) complete periods
and one partial period give
\(0\le Q\le(\lfloor a/3\rfloor+1)/(3a)\le2/9\).
The absolute expectation is at most \((5/9)^L\), by
independence and evenness of f.

For support of size \(s\ge2\), greedily choose at least
\(m\ge L/s^2\) input coordinates with disjoint sets of
affected output rows. Each chosen coordinate excludes
at most \(s^2\) choices through collisions. Fix the other
coordinates. The product separates over these m variables.
For one chosen variable t its factors are \(f(t)\) and
\(f(a_j t+b_j)\) from the affected rows, allowing a
change of sign on \(a_j\). Each intercept \(b_j\) is
marginally uniform **before** conditioning, since it
contains at least one other nonzero input outside the
chosen set. They need not be independent.

Take \(\delta=1/(16n)\). A coordinate is good when no
affected output crosses a boundary within \(\delta\)
of \(t=1/3\). Its failure probability in the outer
average is at most \(4\delta\sum_j|a_j|=1/4\). For a
good coordinate the two adjacent intervals cancel in
the integral because only \(f(t)\) changes sign there.
The absolute conditional factor is at most
\(q=1-2\delta\). If g coordinates are good then
\(\mathbb E g\ge3m/4\). The convex chord over \([0,m]\)
yields
\[
 \left|\mathbb E\prod_i f(z_i)f((Uz)_i)\right|
 \le \mathbb E q^g\le \tfrac14+\tfrac34 q^m,\qquad
 q^m\le e^{-L/(8n^3)}<.405 .
\]
For \(n\le105\) the discrepancy from jitter is below
.00648. This gives \(\epsilon(u)>.2166\), completing
the proof. No distributional model of the powers of
three or of primality is needed.

## Effect on the trace probes

For a fixed nonrotation, independent uniform starts with
replacement miss every change with probability at most
\((157/200)^t\) after t probes. The expected count up to
the first difference is below 4.652. At a miss budget of
\(2^{-64}\), 184 probes suffice for one shift, and 193
for up to ten fixed shifts by a union bound. The shifts
can use the same starts. A change is a witness. A run
without a change is inconclusive.

This also improves the [large-stride period argument](gfn_carry_period.md#periods-and-required-linear-state)
on the original all-component event. For any prime power
\(r^\alpha\) dividing a decimated period h exactly, the
multiplier corresponding to \(h/r\) steps is a nonrotation.
On **each original cycle** more than 21.5% of starts
retain that prime power in the decimated bit period.
For the largest odd prime-power component this many
starts require ordinary binary recurrence rank above
\(2^{18019912}\). This statement is per component.
It supplies neither a common set of good starts for
all components nor a bound on the rank after summing
their responses.

### Checks and decision

The [replay](gfn_carry_gap.py) used rational lower bounds
from 12 terms of the exponential series, with transfer
allowed. The four lower bounds on disagreement round
down to .21613, .21511, .21694 and .33920 for the fixed
amplification, large signed sum, several terms and one
term respectively. Signed convolution matched 1,200
coordinates. Of 32,336 nonrotation units, 25,100 had
a large coordinate, 5,736 used the fixed multiplier
and 1,500 the variable multiplier. None fell below
either target. The smallest observed fraction was
\(16/65\) at \(B=8,L=2,u=14\). The physical proof
uses the large B and L margins independently of these
small checks. A prime-researcher independently audited
the coupling and the conditional product and supplied
the stronger amplification constants.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_gap.py
~~~

One low-priority Apple M4 run took .53 CPU / .58 wall
seconds and 37,568,512 bytes peak RSS. No GPU, cloud or
target power. The sample bound assumes the multiplier is
available. Direct probes need the large modular power,
random positions, multiplication and digit conversion.
Once the multiplier is explicit, comparing it directly
to a rotation is already possible. No initial jobs or
retries are removed. Credit **0%** additional time savings,
**1.0000×**. Retain the [pooled estimate](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 projected T4-years for about 50%, including
the screening, recovery, proof and replay allowances.
A useful next test is whether partial information on the
multiplier can certify a changed bit before the full
modular power is available.
