# Joint addresses on a family of thin ellipses

## Protocol · 2026-12-20

Use the [linear draw](prime_norm_window_strips.md)
and [two-prefix identity](prime_norm_window_zero.md).
Keep \(n=32768\), all 56 independent quartets and
the exact 17-bit terminal decoder. Keep the same
wheel, guard squares and zero prior exclusions.
Use theory first, then small one-thread controls
without GPU, cloud, production tests or holdouts.

1. Remove the odd change of variable from the prefix
   counts. Compare every divisor of a miniature rank
   step and both displacements. Quantify cancellation
   at a common set of sites. Test whether any choice
   of divisor through \(2^{55000000}WJ\) allows
   separate evaluation by a short sum of products
   of unary weights. Use a common interior annulus
   and trim both axes under the free-word law.
   Require a rank bound after all bands in the first
   decision are added, before the final difference.
2. Combine both copies first. On a short segment of
   either free coordinate, linearize the true quadratic
   using a single tangent across all ranks. Try a
   joint three-variable integer strip with squared
   error of order the segment length squared.
   Measure the expected total number of possible
   triples by a geometric count, allowing nonunit
   labels for nearby levels. Compare with separate
   [tangent traversals](prime_norm_window_arcs.md).
3. Try a more selective result for a supplied address.
   On the actual draw, bound the probability that
   **any** segment containing a true equality has
   another possible triple. Count the difference
   strip across physical sites, using low dyadic
   congruences along primitive lines. Target an
   address at least 55 million bits shorter than
   a full coordinate, one feasible point per true
   segment and loss below \(2^{-60}\) across the
   whole draw. Charge wheel and guard conditioning
   even if dropping them in the upper count.
4. Replay miniature instances by complete enumeration.
   Verify near misses, both orientations, all ranks,
   the real boundary, signed coordinates and empty
   and multiple-hit segments. Omit the curvature
   allowance, accept the first approximate point
   without checking it, shift by the wrong amount
   and omit the last rank. Require failures on the
   broken controls. Count the singular dyadic
   intersections as well as ordinary roots.

Report the price of finding occupied addresses in
addition to decoding one. Require an end-to-end
cost before changing the projected discovery time.

### Refinement before replay

Use \(|4x+1|\ge T/4\) to choose the normal coordinate.
Take dyadic segment lengths \(2^{55365455}\) for
the full scan and \(2^{55288000}\) for the sparse
address. Put a box around the signed root at the
largest rank and the segment's lower endpoint with
normal half-width \(20L\). Use \(4096L^2\) for the
affine tolerance. Calculate a short dual direction
and test slab coverage on toy cases. For the address
union drop the odd filter after charging the exact
size of the accepted starts. Check the squared
discriminant count on all lines in a small box.

Recompute the mean number of actual sites using the
complete congruence modulo \(K\). Enclose the product
over split and inert primes by integer sums. Compare
56 through 64 independent quartets with the same
six-decision depth and projected proof, reserve and
input charges. Maximize seconds per recovered site
after a Markov overflow debit leaving .50001 net.
Count all candidate acquisition against that price.

### Refinement after the joint strip replay

The 64-quartet parity-tree control allowed .07612
seconds per site at its Markov cap. A complete
site list actually supplies each label parity.
Test stopping at the first quartet containing any
odd label, charging all false marks, positions,
setups and proof work. Compare a fixed list and
a list stopped after the first successful quartet
at 32,768 and 65,535 ranks. Check counts through
256 quartets, the least count reaching .50 before
a list cap, and the best time per site at .50001.
Use independence only between quartets. Verify
the stopped-cost bound against small exact laws
with strong within-quartet success and cost dependence.
Apply the same comparison to rank blocks of
16,384 through 65,535 in steps of 1,024, including
both endpoints. The best grid point is a projection.

## Result

A supplied address of **110,808,412 bits** suffices
on the 56- and 64-quartet schedules. One search for
a lattice point in a three-dimensional box can
recover the rank and both coordinates. On the full
draw the probability that **any true site** has
another possible triple at its address is below
\(2^{-168}\). This uses the actual wheel-filtered
law without a prime hypothesis. The small examples
also show why the decoder must check the equation
and why a uniqueness loss must be priced.

For a complete scan, sharing the curved strip
across every rank improves the leading block count
by \(n^{2/3}=1024\) at 32,768 ranks compared with
separate equal-constant tangent scans. The new
count is still exponential. For a hypothetical
generator that goes directly to occupied addresses,
a stopped list allows **.93929 seconds per site**
on the best tested grid point, including the cost
of finding it. No generator has met that price.

## Draw and two displaced prefixes

Use \(r=166096404,\ T=2^r,\ X=T^2,\ P=X/2^{18}\),
\(a=110730965,\ A=2^{a-2}\) and \(K=AWJ=AM_0\).
The [guarded wheel](prime_norm_window_translates.md)
has \(W=\prod_{5\le p\le2^{25}}p\) over primes,
7,284 inert guards with 116,055-bit product \(J\)
and \(C=W/J\). Keep zero prior exclusions. With
the accepted low residue \(y_0<C\), let
\[
 \begin{aligned}
 Y&=2^{221229713-\operatorname{bits}(C)},\qquad
 y=y_0+Cv_0,\quad 0\le v_0<Y,\\
 u&=c+J^2y,\quad
 t=(X+1+4A(3+18u)-17)/72+dP,\quad 0\le d<4,\\
 F&=f(x)+b(v)=2x^2+x+9v^2-2v,\quad
 t_i=t+iK,\quad 0\le i<n .
 \end{aligned}
\]
The \(v_0\) word is independent and uniform. Each
quartet draws a fresh start. For an actual site
\(F=t_i\) the corresponding label satisfies
\(X\le N=72F+17=9(4x+1)^2+8(9v-1)^2<2X\).
Its parity mark includes every prime, with false
marks charged by the [earlier proof](prime_norm_window_translates.md).

For the even schedule \(n=32768\) and **any**
\(B\mid K\), use the parity of
\[
     0\le s=F-t-\sigma B<nK,\qquad
     B\mid s,\qquad \lfloor s/K\rfloor\ \text{even},
     \qquad \sigma=0,1 .
\]
XOR the two counts. On the \(B\)-grid the prefix
toggles exactly at the \(n\) required ranks. For
any zero-total weights replace the last test by
the [prefix XOR](prime_norm_window_zero.md).
At \(B=1\) this is an ordinary alternating annulus
count. In particular with \(D(s)=\max(0,1+\lfloor
s/K\rfloor)\) the prefix is \(D(s)-D(s-nK)\)
modulo two. For \(B=M_0\) this is the undilated
form of the earlier cyclic prefix. Multiplication
back by \(M_0\) puts every prefix remainder below
\(nK+M_0\ll P\). It preserves all guard squares,
so no further translates can occur.

### A common identity submatrix before the two counts cancel

Set \(M=2^{55000000}M_0\). In the first of the
96 bands in the 24-quartet decision take the core
\[
              K/4\le F-t<3K/4,\qquad M\mid F-t .
\]
Every core point belongs to either copy for every
\(B\mid M\), even if the displacement is any
multiple of \(B\) of magnitude at most \(K/4\).
The following proof allows these choices after
seeing the draw.

Use the [annulus mean square](prime_norm_window_strips.md)
with lower squared-radius jitter in \([K/3,K/2)\)
and radial thickness \(h=K/(2MT)\) in the scaled
coordinates. With the same square smoothing the
inward and outward energy changes are at most
\(K/24\) and \(5K/24+2(K/T)^2\). The support is
strictly inside the core. Jitter in one sixth of
each rank step increases the density on the full
radius interval to at most twelve times uniform.
The shell calculation still applies since
\(K/(2M)<M,\ T/\mathcal L\le2^{25}M\) and the
dyadic transition index is below \(r\). The RMS
is below \(2^{54900002}\), while the main term
exceeds \(K/(200M)>2^{55730955}\). A core with
fewer than \(2^{55730954}\) points fails for every
jitter, with probability bounded by
\(2^{2(54900002-55730954)}\).

Trim the points with either \(|4x+1|\) or
\(|9v-1|\) below \(G_0=100nK\). At fixed \(y_0\)
their possible coordinates lie in two rectangles
covered by at most \(2G_0 T/M^2\) complete
\(M\)-squares. There are fewer than \(11M\)
permitted pairs per square. Each pair belongs to
the core at most once as \(v_0\) varies. Thus the
expected trim is at most
\[
  22G_0T/(MY)<2^{37}(nK/T)\,K/M
\]
since \(YK>T^2/2^{25}\). Markov at \(K/(1024M)\)
leaves over \(2^{55730953}\) points except with
probability below \(2^{-6200000}\).

The band envelopes \([t-K/4,t+nK+K/4]\) are
disjoint except with probability at most
\(\binom{24}2(2n+3)/Y\), by the independent high
words and the separation of the four translate
bins. On the trimmed axes, each envelope is a
matching between \(x\) and \(v\). Distinct values
of the relevant square differ by more than the
envelope width and only one sign is possible in
each residue class. Thus degrees in the entire
union are at most 96. Keep a core edge and remove
every other core edge with an off-diagonal crossing
to it in this union. At most 191 edges are consumed
per choice. The retained rows and columns give the
**same identity minor of order above \(2^{55730945}\)**
for every permitted prefix, after summing all bands,
except on probability below \(2^{-1650000}\).
This bounds the number of separated unary products
for each prefix over any field. XOR of the two
prefixes erases this whole minor.

## Combine the prefixes first

Consider the exact equalities directly, for any
\(16384\le n\le65535\). Use the
[two orientations](prime_norm_window_strips.md).
If \(|4x+1|\ge T/4\), let \(v\) be the free
coordinate and \(x\) the normal coordinate.
Otherwise use free \(x\) and normal \(v\), when
\(|9v-1|>T/5\). Denote the respective quadratics
by \(g(j)\) and \(b_0(w)=\alpha w^2+\beta w\).
Keep the sign of \(2\alpha w+\beta\). Each free
coordinate lies in \([-T/8,T/8)\).

Divide the free interval into dyadic segments
\([j_0,j_0+L)\). On each one put
\[
 \Delta=\beta^2+4\alpha(t_{n-1}-g(j_0)),\qquad
 G_1=\left\lfloor\frac{\pm\lfloor\sqrt\Delta\rfloor-\beta}
                             {2\alpha}\right\rfloor .
\]
Skip \(\Delta<T^2/64\). At a true site the normal
derivative has magnitude at least \(T/4\) and the
free derivative at most \(T\). The change from its
normal square argument to \(\Delta\) is at most
\(4\alpha(TL+9L^2+nK)<8\alpha TL\).
Thus no true site is skipped. Taking the same
root sign, the normal displacement to the real
root is at most \(16L\) by difference of squares,
and integer rounding costs at most two. For every
kept segment \(|e|=|2\alpha G_1+\beta|\ge T/9\)
at the physical size.

Write \(u'=j-j_0,\ z=w-G_1,\ d_1=g'(j_0)\),
\(c_1=t-g(j_0)-b_0(G_1)\), and \(R_0=4096L^2\).
Enumerate the integer triples
\[
 0\le u'<L,\quad 0\le i<n,\quad |z|\le20L,\qquad
 0\le c_1+iK-d_1u'-ez\le R_0.                       \tag{1}
\]
The affine slack at a true site is exactly the
sum of two nonnegative quadratic remainders, at
most \(9(1+400)L^2\). Conversely the absolute
error in the true equality for every triple is
at most \(R_0\). Check that equality, the chart
and the sign on every output. There is no prior
individual search over the ranks.

### One plane and a polygon

For a full scan use \(L=2^{55365455}\). Normalize
the free offset, rank and slack by \(L,n,R_0\).
The translated lattice in this unit cube has
determinant \(D_*=|e|/(LnR_0)>216\) even at
65,535 ranks since \(2^{r-16-3\log_2 L}>216\cdot9
\cdot4096\). An integer basis for the dual scaled
by \(e\) is
\[
             (eL,0,0),\quad(0,en,0),\quad
             (-d_1 L,Kn,-R_0).
\]
The shortest dual vector has length at most
\(\sqrt3 D_*^{-1/3}\) by the symmetric cube
bound. Three-dimensional LLL with parameter
\(3/4\) costs at most a factor two in length.
The width along that dual vector is at most
\(6D_*^{-1/3}<1\). Hence at most one integer
plane can meet the cube, accounting for the
slack offset. This bound also holds on shorter
segments. One may use exact LLL and recheck
the width by integer arithmetic.

Complete the primitive integer plane equation
to a unimodular coordinate system with the
extended Euclidean algorithm. In its remaining
two integer coordinates the inequalities give a
polygon of bounded complexity. Project to one
coordinate and split the interval at crossings
of lower and upper affine bounds. On a piece
sum \(\lfloor U\rfloor+\lfloor-L_0\rfloor+1\)
for upper and lower bounds \(U,L_0\) by the
[Euclidean floor sum](pell.py). Bisect only
nonempty ranges. This gives polynomial bit cost
per segment and per output. Counting up to two
points can stop early for the address test below.

### Expected number of triples in a full scan

At fixed \(y_0,i,d\) and residual \(c'\) with
\(|c'|\le R_0\), the equation \(F=t_i+c'\)
runs through one progression of step \(K\) and
length \(Y\). For each admissible residue pair
modulo \(K\), tile the plane with centered squares
of side \(K\). The elliptic radius moves by less
than \(2K\) in a cell and both bounding radii are
less than \(T/5\). The enlarged shell area is
bounded by
\(\pi(KY+8KT/5)/\sqrt{18}<KY\) since \(Y>16T\).
Thus each such pair occurs at most \(Y/K\) times.
Every occurrence fixes a unique high word.

There are exactly \(A\) two-part solutions by
the permutation \(f\) modulo \(A\), even when the
shift makes the label nonunit at odd primes.
The number of odd residue pairs as \(c'\) runs
through a whole period \(M_0\) sums to \(M_0^2\).
Bounding the last partial period by a full one
gives at most \(2R_0+1+M_0\) expected sites per
rank in this widened shell. A site can occur in
at most four chart/sign copies. Consequently
the expected work in segments and triples per
translate, up to polynomial bit costs, is
\[
 O(T/L+nL^2)=O(T^{2/3}n^{1/3})
\]
when \(L\) is within a constant factor of
\((T/n)^{1/3}\), since \(M_0\ll L^2\).
Against the same construction run separately
at each rank this saves a factor \(n^{2/3}\)
in the leading count. At 32,768 ranks the power
\(T^{2/3}n^{1/3}=2^{110730941}\). With the
chosen safety factor, the free-interval partitions
over both charts and signs have \(T/L=2^{110730949}\)
segments per translate before skips. The full scan
is outside the calendar even with free rank decoding.

## A supplied short address

Now set \(L=2^{55288000}\). Supply the quartet
index, translate, chart, normal sign and segment
number. With at most 64 quartets this takes
\(6+2+1+1+r-2-\log_2L=110808412\) bits.
Allow two further bits through 256 quartets.
Test (1) for a unique point and check it directly.
Classify empty and ambiguous segments as no output,
debiting all lost sites below. A count greater
than one carries no claim about primality.

Suppose a true triple and a different feasible
triple share the address. For their differences
\(h_x,h_v,\Delta i\) we have
\(\max(|h_x|,|h_v|)\le40L\). If both coordinate
differences vanish, \(K>R_0\) forces equal ranks.
Otherwise the false triple lies within \(R_0\)
of its rank, giving
\[
       |4h_x x+18h_v v-c_2|\le R_0 ,
 \quad c_2=K\Delta i-2h_x^2-h_x-9h_v^2+2h_v .
\]
Write \((4h_x,18h_v)=g_0(a_1,b_1)\) with positive
gcd \(g_0\), and \(m=\max(|a_1|,|b_1|)\).
Fix the two ranks, band and displacement. At
most \(W_1\le8193L^2/g_0\) consecutive lines
\(a_1x+b_1v=l\) arise, as \(g_0\le720L\).
A true site must have \(F=t_i\bmod A\), fixed
over the entire accepted draw.

### Counting roots on primitive lines

Along the direction \((b_1,-a_1)\), an odd
\(b_1\) gives odd derivative, hence at most two
roots modulo \(A\). Otherwise \(a_1\) is odd.
Set
\[
 \begin{aligned}
 D_1&=9a_1^2+2b_1^2,\quad u_l=36l+9a_1-4b_1,\\
 Z&=(3b_1/2)(4x+1)-3a_1(9v-1).
 \end{aligned}
\]
Then \(D_1(72F+17)-u_l^2=8Z^2\), and \(Z\)
steps by \(3D_1\), odd. The congruence is exactly
\[
 Z^2=c_l=\big(D_1(72t_i+17)-u_l^2\big)/8\bmod A .
\]
Moreover \(c_l-c_j=-(9/2)(l-j)(u_l+u_j)\)
has valuation \(\nu_2(l-j)\) because
\(u_l+u_j=2\bmod4\). Thus \(4^k\mid c_l\)
selects one class modulo \(4^k\). With
\(h=\log_2 A\) a square has at most
\(4\cdot2^{\lfloor\min(\nu_2(c_l),h)/2\rfloor}\)
roots, including zero. Sum by layers using
\(2^j=1+\sum_{k=1}^j2^{k-1}\).
Across the lines the total is at most
\[
 4W_1+4\sum_{k=1}^{\lfloor h/2\rfloor}
          2^{k-1}(W_1/4^k+1)
        \le6W_1+4\sqrt A .
\]
Use the looser \(64(W_1+\sqrt A)\) for either
parity of \(b_1\).

### Union over all addresses at once

In \(|x|,|v|\le T\) each line parameter class
contributes at most \(4T/(mA)\) points, since
\(m\le720L\ll T/A\). For fixed \(g_0,m\)
there are at most \(8m\) primitive directions.
Each determines at most one displacement.
Summing over all displacements costs at most
\[
 \begin{aligned}
 &\sum_{g_0\le720L}\sum_{m\le720L/g_0}
   8m\,\frac{4T}{mA}\,64(8193 L^2/g_0+\sqrt A)\\
 &\hspace{25mm}< 2^{37}(T/A)L^3 .
 \end{aligned}
\]
Use \(\sum g_0^{-2}<2,\ \sum g_0^{-1}<2^{26}\)
and \(2^{26}\sqrt A<L^2\). There is no additional
factor for segment count. The entire physical
box was used, covering both charts and signs.

Each true pair fixes at most one \(y\) for the
given rank and translate. Ignoring the odd
conditions in the numerator, divide by the
[actual number of accepted words](prime_norm_window_translates.md)
above \(2^{221229684}\). Through 64 quartets and
\(n=32768\) the union costs at most \(2^{23+15}\)
rank pairs, with exponent
\[
 37+(r-a+2)+3\cdot55288000+23+15-221229684=-168 .
\]
Through 256 quartets and 65,535 ranks the corresponding
exponent is \(-164\). These are probability bounds
on the entire accepted sampler. They require no
independence between ranks or prime assumption.
The argument gives a compressed local decoder.
Finding the occupied segment numbers is still open.

## How many addresses would a generator have to return?

For exact equality the congruence modulo \(K\)
has precisely
\[
     K\,\Gamma,\qquad
 \Gamma=\prod_{5\le p\le 2^{25}}\left(1-\frac{\chi_p(-2)}p\right)
\]
solution classes of pairs, where the product is
over primes. This is the [unit conic calculation](prime_norm_window_strips.md)
including the lifts at guard squares. At fixed
passing \(y_0\) the exact shell area per rank
over the high word is \(\pi KY/\sqrt{18}\).
Sandwiching by the same centered cells changes
the mean by at most \(16\Gamma T/Y<10^{-30}\).
For every position the unconditional mean number
of sites \(m_1\), including composite labels, obeys
\[
              .9999847023904<m_1<.9999847024338 .
\]

The replay counts 2,063,687 wheel primes and uses
the signed factors directly through 256. For larger
primes use five terms of the logarithm, enclosing
each \(p^{-j}\) by repeated integer division of
\(2^{58}\). Total absolute error is less than
\(3\cdot2063687/2^{58}+1/(5\cdot256^5)+10^{-40}\)
including the integral tail and scalar rounding.
This mean gives no independence between the number
of sites and success in the same quartet.

### First price the existing tree

Use the [six-decision selector](prime_norm_window_strips.md)
with the exact [17-bit terminal code](prime_norm_window_zero.md).
If one were to generate every site first, Markov
at the indicated cap leaves .50001 conditional
net including the address loss. The nominal net
column precedes that list debit.

| Quartets | Nominal net | Site cap | Seconds per site |
| ---: | ---: | ---: | ---: |
| 56 | .50002741 | 421,699,811,030 | .00004510 |
| 57 | .50468345 | 1,598,604,033 | .01188498 |
| 60 | .51789198 | 439,783,397 | .04307254 |
| 64 | .53385805 | 247,827,579 | .07612900 |

This comparison motivated a different selector
for an output-sensitive implementation.

### Stop on the first quartet containing any odd label

A full list for one quartet gives the parity of
**each** label with a bitset. Visit quartets in
order. At the first quartet with any odd label,
take the first such label and attempt one proof.
Even two or more distinct primes in the same
quartet are useful. On draws with no false marks
the first odd label is a prime. Debit the full
false union and all possible guard skips.

Use the [prime-first sieve](prime_norm_window_translates.md)
under Dirichlet GRH with the linear gaps. For
\(16384\le n\le65535\) the second factorial
coefficient is below
\(12.05153+7.382/n<12.052\), since at most one
second rank per translate can match an off-wheel
prime. With \(p=1/(.03240017066179(2r+1)\log 2)\)
put
\[
 \mu=4np,\qquad
 t_*=\mu(1-10^{-6})-12.052\mu^2/2,\qquad
 P_g=1-(1-t_*)^g .
\]
The indicator of at least one prime dominates
\(j-j(j-1)/2\) at every prime count \(j\).
Thus the per-quartet chance is at least \(t_*\).
Use independence only across the \(g\) quartets.

Let \(S\) be the total number of sites generated
through the first prime-containing quartet, or
until exhaustion. This ideal stopping rule is
used for accounting. Off the debited exceptional
events the real procedure has exactly this cost.
Reaching a quartet depends only on earlier ones,
so
\[
       \mathbb E S\le4nm_1\sum_{j=0}^{g-1}(1-t_*)^j
                        =4nm_1 P_g/t_* .
\]
This includes every site in the successful quartet
without conditioning its cost on success. Generating
all quartets instead gives \(4ngm_1\).
With \(U_g=P_g-.002002-g\,2^{-23}\mu-2^{-60}\),
use a cap equal to the ceiling of the applicable
expectation bound divided by \(U_g-.50001\).
Even if all overflows would have succeeded, Markov
leaves at least .50001 modeled net **conditional on
timely generation**. Abort early at the cap if a
further site is needed. All setup and per-position
costs below use the full allowed draw even when
the list stops early.

| Ranks | First \(g\) clearing .50 before cap | Best fixed \(g\) | Fixed s/site | Best stopped \(g\) | Stopped s/site |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16,384 | 84 | 181 | .38990 | 256 | .83423 |
| 32,768 | 45 | 100 | .40611 | 179 | .93342 |
| 65,535 | 25 | 58 | .37672 | 120 | .90253 |

The best stopped point on the declared grid has
**39,936 ranks and 159 quartets**, 25,399,296
slots and at most 4,396,942,275 input bytes.
Its net before list overflow is .947873286634.
The cap is **18,166,655 sites**. No claim of an
optimal continuous or unrestricted schedule is needed.

For each slot there are over \(2^{221229661}\)
prime choices under the same hypothesis. Use the
[remainder guard and independent powers](prime_norm_window_quartets.md).
The [linear digit calculation](prime_norm_window_strips.md)
extended to 256 quartets gives digit risk below
\(2^{-258}\), and the guard plus seed risk below
\(2^{-75}\). Together with address ambiguity they
fit the \(2^{-60}\) debit. The projected T4 primary
at base 3 and independent replay at base 6 cost
2,444,125.938668 and 2,555,016.357668 seconds.
Charge one CPU second, 75 reserve days, .0010003
seconds per slot and 4,700 per real start. Of
365.25 days, 17,063,849.7878752 seconds remain.
Their ratio to the cap is .93929508695 seconds.
That allowance must cover finding and decoding all
sites, certifying completion of empty regions,
transfer, records and other unpriced work. The
short-address result gives no bound close to this
for acquisition.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_annuli.py
~~~

The [parent replay](prime_norm_window_annuli.py)
checked 180,003 prefix evaluations with 31,668
wrong-step failures, and all 1,600 entries in
the shifted miniature minors. The first miniature
started its expanded envelope below the sweep's
lower limit. Moving the start inward one stride
fixed that control. In 100,422 segments there
were 56 true sites and 1,480,237 false triples.
Dropping curvature lost 20 sites, omitting the
last rank lost 20 and accepting the first candidate
without checking it gave 22,285 spurious first
answers. Twelve true sites had unique triples
and 44 lay in ambiguous miniature segments. The
physical uniqueness proof is a scale-dependent
bound. The parent used integer dual reductions
and an independent interval enumeration inside
each small segment. It checked 32,256 line classes,
including 576 singular counts above four, and
12,276 draws with correlated group cost and success.

Independent prime-researchers derived the common
minor, checked 192,177 prefix identities and
12,720 signed line classes, and tested another
joint lattice chart on the absolute coordinates
\(|3(4x+1)|,|2(9v-1)|\). Dual slicing with polygon
floor sums matched 2,856 triples and all 195 sites
over 82,116 blocks. Enlarging the segments eightfold
outside the one-plane guarantee matched 162,512
triples, including a block with four dual levels.
These checks concern exact arithmetic. The calendar
uses projections. Four low-priority single-thread
M4 parent runs including the stopped control took
6.04 CPU seconds, 6.18 summed wall seconds and
83,951,616 bytes peak RSS. No GPU, Colab, target
tests, model fitting or predictive holdouts.

The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for 50% on one T4 with
a concurrent M4 thread. The [December 20 award
listing](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules)
still require a specific qualifying prime, UTC
priority at deterministic proof, reproducible
evidence with the complete screening and computing
record, unrestricted independent verification and
EFF-approved refereed publication. No qualifying
discovery. Next test whether a hierarchy of
shorter address prefixes can certify empty regions
without traversing all segments. Compare the
centered unary sections after arbitrary allocation
of the origin between the two factors, including
any cancellation in the actual requested coefficient.
