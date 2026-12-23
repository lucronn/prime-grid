# Physical section counts and choosing a dyadic offset

## Protocol · 2026-12-20

Keep the [guarded quartets](prime_norm_window_translates.md),
the [first parity bit](prime_norm_window_zero.md)
and the [origin model](prime_norm_window_origins.md).
Use bit identities and exact short enumerations.
No predictive holdouts, production labels, GPU or cloud.

1. Eliminate the formal high product orders from a
   single contracted section. Test a physical thin
   annulus with the full odd congruence and independent
   dyadic conditions on the two unaries. Use both
   endpoints and signed displacements. Verify the
   clipped guard argument even for negative shifts.
   Try dropping the congruence, changing one endpoint
   and reversing the shift. Check the direct cyclic
   coefficient against the physical calculation on
   small instances. Include folds on arbitrary sets
   of bit positions and all origins at small depth.
2. Count raw accepted pairs before XOR. Condition on
   any passing wheel coordinate. Seek a relative
   error uniform in the origin, mask and projection
   on the conditional **mean**. Check the area
   prediction by summing over complete miniature
   high-word ranges. Separate this from an assertion
   about simultaneous observed counts or parity.
3. Minimize the maximum expected raw section count
   by choosing the offset. At dyadic depth \(k\),
   put \(A=2^k,\ s=\kappa+5w^2\bmod A\) for uniform
   \(w\). Test
   \(2^{\operatorname{popcount}(j)}\Pr(j\subseteq s)\le1\)
   for **every** \(j\) at \(\kappa=-4/3\bmod A\).
   Distinguish this peak from the optimum number of
   possible sections and the optimum sum of the
   rates. Compare \(-4/15\), zero and a forced
   singularity. Use an exact downward transform of
   the direct residue counts and independent valuation
   recursion. Check the aggregate against
   \(\mathbb E[3^{\operatorname{popcount}(s)}]\).
4. Seek a constructive way to fold many positions
   before listing sites. Price the selected assignments,
   omitted terms, preparation, and exact acquisition
   against the parity and list calendars. Reject a
   plan that requires a known explicit dimension over
   \(2^{67}\) or uses the expected site count as a
   time bound without a decoder. Retain any advantages
   that hold only for a supplied site list.

### Refinement before parent replay

Each pair enters the Boolean interval between two
low words. A folded query fixes the positions in a
mask and sums freely over the rest. Count both all
incidences and distinct pairs across the entire fold,
including overlaps of two leaves. Test the predicted
normalized optima at \(-4/3\) for all incidences
and \(-4/5\) for distinct pairs at target depth.
Check every origin through ten bits, every pair
of origin and nonconsecutive mask through six bits,
and every one of the 64 transitions in each proposed
uniform cost certificate. Also test a shift placing
the singular square at the all-one word. Price a
possible hybrid with few independent masked queries
and a separable evaluation of each remaining block.

Further test the chance that multiple sites cancel
inside one full \((\delta,\beta)\) cell before the
origin is chosen. Count pairs with the same dyadic
residues by a line estimate, with a separate treatment
when the first coordinates agree. Check the small
square-fibre second moment, the line equations
and the effect of the cancellation on useful
intervals. Use only a mean bound on a fixed
origin unless an actual tail estimate is available.

For incidence counts after the cell XOR, additionally
truncate to \(\nu_2(9v-1)<256\) and
\(\operatorname{popcount}(\delta)\le.54k\).
Test whether the retained layers alone give the
same leading minimum \(9/40\) after the collision
charge. Price each lost cell by its actual subcube
size, and count the upper bits of the layer by a
binomial tail. Use the separate unweighted bound
for the distinct-cell objective.

## Results

A folded section is an exact conic strip with a
bit condition on each coordinate and equality on
the unselected bits. Its raw expected count is
independent of which other zero positions are
selected. At \(\kappa=-4/3\bmod A\) every section
has at most the original mean site count up to the
same boundary tolerance. This origin uniquely
minimizes all raw incidences at full depth. Counting
distinct sites instead changes the optimum to
\(\kappa=-4/5\bmod A\) at the physical depth.
The earlier [support optimum](prime_norm_window_origins.md)
was \(-4/15\bmod A\).

Even the minimum expected number of distinct active
cells **after** cancelling identical cells exceeds
\(2^{64773481}\) in the first query at a fixed origin.
This is a count before adding overlapping intervals
at individual sections. It gives no lower bound of
that size on the number of odd final sections.
Allowing the low 55 million origin bits to be
chosen from the data still gives a large average
over the remaining bits with high probability.

## From a section to a physical strip

Write \(r=166096404,\ T=2^r,\ P=T^2/2^{18}\),
\(k=110730963,\ A=2^k,\ M_0=WJ,\ K=AM_0\),
\(U=M_0^{-1}\bmod P\). Use the same [wheel and
guard draw](prime_norm_window_translates.md),
\(n=32768\) and the first 24 quartets. For a
translate \(d=0,1,2,3\), set \(t=t_0+dP\).
For integers \(x,v\) let
\[
 \begin{aligned}
 f(x)&=2x^2+x,\qquad b(v)=9v^2-2v,\qquad F=f(x)+b(v),\\
 w&=\sigma+U(f(x)-t)\bmod A,\qquad
 s=\sigma-U b(v)\bmod A,\qquad
 \delta=(s-w)\bmod A .
 \end{aligned}
\]
All inclusions are bitwise. The high-order contraction
in the [OR identity](prime_norm_window_origins.md)
selects \(U(F-t)+\delta=iA\bmod P\) with
\(0\le i<n\), by Lucas at order \(P-1-(n-1)A\).
The physical condition becomes
\[
 F=t+iK-\delta M_0,\quad\text{or equivalently}\quad
 -K<F-t\le(n-1)K,\quad F=t\bmod M_0 .                   \tag{1}
\]
The equivalence uses the prescribed \(\delta\) and
the unique integer representative of the quotient
in this interval. For \(s=j\mathbin{\mathrm{OR}}\delta\)
one must have \(\delta\subseteq s\), so \(s-\delta=w\)
without a borrow. Conversely, \(w\subseteq j\subseteq s\)
gives exactly this identity. Thus the raw site adds
to every section in the Boolean interval \([w,s]\),
which is empty if \(w\not\subseteq s\).

The guard argument still holds. The center before
translation lies strictly in \(3640P,3641P\), with
a margin exceeding \(P/32\) at both ends. All
displacements have magnitude below \(nK\ll P/32\)
and vanish modulo every guard square and wheel
prime. Thus only the four physical translate bins
can contribute. Their nonnegative sums are below
\(3644P\), so both unary clips retain all their
sites. This also keeps the strict lower endpoint
in (1). A shift can place the label below \(T^2\)
without compromising the unit or guard arguments.

### Arbitrary partial sums

For a mask \(D<A\), select \(j\subseteq D\) and
XOR all sections whose intersection with \(D\)
equals \(j\). A site in (1) remains precisely when
\[
 w\ \&\ \bar D=s\ \&\ \bar D,\qquad
 w\ \&\ D\subseteq j\subseteq s\ \&\ D,                 \tag{2}
\]
where \(\&\) denotes bitwise AND. Indeed an interval
free at any unselected place cancels. At \(D=0\)
only \(w=s\) remains, recovering the exact physical
ranks. At \(D=A-1\) the two low predicates separate.

For fixed \(v\bmod A\), (2) gives exactly
\(2^{|j|}\) choices of \(x\bmod A\) if \(j\subseteq s\),
none otherwise. Here \(|j|\) counts set bits.
Outside \(D\) the bits of \(w\) are forced, inside
they are any submask of \(j\), and \(f\) permutes
the residues since its difference quotient is odd.
For a union over all \(j\), the corresponding number
of choices is \(2^{|D\ \&\ s|}\). Within a fixed
\(D\), the intersection of the \(i,j\) lists has
\(2^{|i\ \&\ j|}\) choices if \(i\cup j\subseteq s\).

## Raw means on the actual sampler

Condition on any passing \(y_0\). The independent
high word ranges from zero through \(Y-1\), with
\(Y=2^{221229713-\operatorname{bits}(W/J)}\), moving
\(t\) by \(K\) each step. The masks above are fixed
throughout this range. Fix one dyadic pair, one rank
and one translate. The odd residue condition admits
exactly \(M_0\Gamma\) pairs by the [unit count](prime_norm_window_annuli.md),
where
\[
 \Gamma=\prod_{5\le p\le2^{25}}\left(1-\frac{\chi_p(-2)}p\right),
 \qquad m_0=\pi\Gamma/\sqrt{18}.
\]
The product is over primes. Combine each odd pair
with the dyadic pair by CRT. For each resulting
class modulo \(K\) the union over high words is
one shell of area \(\pi KY/\sqrt{18}\), with one
high word per point. Centered cells of side \(K\)
give \(\pi Y/(K\sqrt{18})\pm16T/K\) points, by
the same inner and outer ellipses as the earlier
mean. The resulting multiplicative error is at
most \(\epsilon=(16\sqrt{18}/\pi)T/Y<2^{-6000000}\).
The bound holds for any subset of low pairs
selected independently of the high word. Empty
sums are exact.

For \(v\) uniform modulo \(A\), \(s\) has the law
of \(\kappa+5u^2\bmod A\) for uniform \(u\), since
\(9b(v)+1=(9v-1)^2\), \(\alpha=-U/9=5\bmod8\)
and \(\kappa=\sigma-\alpha\). Divide expected
counts by \(L=24\cdot4n m_0\), with
\(.9999847023904<m_0<.9999847024338\).
Up to the preceding relative tolerance, the rates
are
\[
 \begin{aligned}
 \rho_j&=2^{|j|}\Pr(j\subseteq s),\\
 \rho_{i,j}&=2^{-|i\mathbin{\mathrm{XOR}}j|}\rho_{i\cup j},\\
 \text{all incidences}&=\sum_{j\subseteq D}\rho_j
                         =\mathbb E\,3^{|D\ \&\ s|},\\
 \text{distinct sites}&=\mathbb E\,2^{|D\ \&\ s|}.
 \end{aligned}
\]
These count physical sites in their bands, with
the same site reused when it enters multiple lists.
In particular changing the other selected positions
has no effect on the nominal rate at a fixed \(j\).
No independence between lists or ranks was used.

## Three choices of offset

### Peak

In the dyadic integers set \(X=-4/3+5u^2,\ Z=X+1\).
For odd \(u\), \(X,Z\) are 1 and 2 modulo eight
respectively with uniform upper words. For even
\(u\) they have the distributions \(4Z'\) and
\(1+4Z'\), with \(Z'\) on the smaller precision.
Write \(j=4q+c,\ e=[q\text{ even}]\) and let
\(h=\rho^Z_q\) at depth \(k-2\). In order \(c=0,1,2,3\)
the two rate vectors are
\[
 \rho^X=((e+h)/2,e,0,0),\qquad
 \rho^Z=((e+h)/2,h,e,0).
\]
The first two depths are immediate. Induction gives
\(\rho_j\le1\) for every \(j\), even if the selected
bits are nonconsecutive. Equality at zero is
unavoidable. In contrast, placing the singular
square at \(A-1\) gives peak at least
\(2^{\lfloor k/2\rfloor}\) by taking \(j=A-1\).

### Minimum total with and without reuse

Put \(z=3\) for all incidences, \(z=2\) for distinct
sites, \(h=(1+z)/2\), and
\(t_k(\kappa)=\mathbb E z^{|s|}/h^k\).
Write \(c=\kappa\bmod4,\ a=\lfloor\kappa/4\rfloor\)
and \(B=2/(1+z)^2,\ C=4/(1+z)^3\). For \(k\ge3\)
the even and odd square branches give
\[
 t_k(\kappa)=B z^{|c|}t_{k-2}(a)+C z^{|(\kappa+5)\bmod8|}.
\]
Denote the minimum over even, odd \(\kappa\) by
\(E_k,O_k\). Both start at 1 at depth one and
\((E_2,O_2)=(2/(1+z),4z/(1+z)^2)\).
With unprimed values at depth \(k-2\), the next
values are
\[
      E'=BO+Cz,\qquad
      O'=\min(BzO+Cz,\ Bz^2E+C).
\]
Indeed \(c=2\) costs \(z\) times \(c=0\) at the
same high parity, and \(c=3\) with odd \(a\)
loses to \(c=1\) there. For \(c=0,1\) even \(a\)
loses by \(O-E<2(z-1)/(1+z)\), true at the bases
and preserved by \(O'-E'\le B(z-1)O\) with
\(O\le1\).

For \(z=3\) the first odd branch wins, since
\(3E-O>1/3\) at both bases and it becomes
\(3/8\) thereafter. The even minimum is strictly
smaller than the odd one from depth two. The
unique optimum is \(\kappa=-4/3\bmod A\), and
at the target
\[
       E_k=9/40+(7/80)(3/8)^{(k-3)/2}.
\]
For \(z=2\) the first odd branch wins when
\(2E-O>1/3\), at the first two updates only.
The difference then equals \(8/27\) and updates
by \(d\mapsto4(1-d)/9\) on the invariant interval
\([8/27,76/243]\). Again \(E'<O'\), since in
the second branch \(4E-O=2E+d>2/3\).
At depths 3 through 6 the even optimizers are
4, 4, 20, 20. Thereafter the unique minimizer
updates as \(\kappa_k=12+16\kappa_{k-4}\).
At \(k=4m+3,\ m=27682740\), it is
\((24\cdot16^m-4)/5=-4/5\bmod A\), with
\[
      E_k=16/39+(14/27-16/39)(16/81)^m .
\]
These minimize the main terms. The relative shell
error suffices for the cost bounds, without assuming
it preserves every near tie of integer means.

### Nonconsecutive folds

For arbitrary \(D\) replace \(t_k\) by
\(\mathbb E z^{|D\ \&\ s|}/h^{|D|}\). There are
sharp universal lower bounds
\[
          t_D\ge80/207\quad(z=2),\qquad
          t_D\ge23/116\quad(z=3).
\]
Use four states in order \((\kappa\bmod2,D\bmod2)
=00,01,10,11\). The respective certificates are
\((80,84,102,102)/207\) and \((23,26,34,34)/116\).
For \(l=D\bmod4,\ e=\lfloor D/4\rfloor\bmod2\)
and \(u=(\kappa+5)\bmod8\), every state value
is at most
\[
 \frac{z^{|u\ \&\ (l+4e)|}}{2h^{|l|+e}}
 +\frac{z^{|c\ \&\ l|}}{2h^{|l|}}V_{a\bmod2,e}.
\]
The [exact replay](prime_norm_window_load.py) checks
all 64 transitions for each objective. This is the
same recursion with a smaller mask. Induct from
the empty mask with value one, lifting the integers
to higher precision as needed. The equality choices
of \((\kappa\bmod8,D\bmod8)\) are \((4,6),(4,7),
(3,6),(3,5)\) respectively. Starting in 00 then
alternating 11 and 01 follows \(\kappa=-4/5\)
and the successive set bits of \(D=-22/15\) in
the dyadic integers. Each two-step cycle contracts
the terminal error by \(4/27\) or \(3/32\)
respectively. Thus the constants are sharp as
the number of selected bits grows.

## Cancelling identical cells before choosing the origin

The full \((\delta,\beta)\) cell uses
\(\beta=-U b(v)\bmod A\). Two sites in it have
the same interval at every origin. XOR all their
occurrences across the 24 quartets. The following
bound charges cancellations **inside** cells, before
adding overlaps between different intervals.

### Ordered collision count

The mean number of ordered pairs of distinct sites
in the same cell is below \(2^{49116220}\). To see
this first fix a quartet, its passing wheel word
and two positions \((i,d),(i',d')\).
Write \(p=4x+1,\ q=9v-1\), so
\(9p^2+8q^2=72F+17\), and \(|p|,|q|<T\).
The cell congruences give \(x'=x\bmod A\) by the
dyadic permutation and \(q'^2=q^2\bmod A\).
Set \(D_0=2^{\lfloor k/2\rfloor},\ H=A/D_0\).
For one sign we have
\[
                p'-p=Aa,\qquad \pm q'-q=D_0 b .
\]
Subtract the two norm equations and divide by
\(D_0\). The resulting line has coefficients
\(18Ha,16b\) and right side independent of the
high word and \(\delta\). For any \(p,q\) the
first position fixes at most one high word and
one \(\delta\), since \(0\le\delta<A\) and the
high step is \(AM_0\).

If \(a\ne0\), put \(j=H|a|,\ B=2T/D_0,\ X=2T/A\).
The line has at most
\(1+36T\gcd(j,b)/\max(j,|b|)\) integral points
by its primitive step. For each \(a\) the sum
of the gcd ratios over \(|b|\le B\) is at most
\(1+2\tau(j)(1+\log B)\), using the divisor sum
for nonzero \(b\). Also
\(\sum_{a=1}^{X}\tau(Ha)\le\tau(H)X(1+\log X)\).
Both logarithmic factors are below \(2^{27}\)
and \(\tau(H)<2^{26}\). Including both signs of
\(a\) and \(q'\) costs below \(2^{100}T^2/A\)
points per position pair. Divide by \(Y\) and
use \(T^2/(AY)<2^{25}M_0\).

For \(a=0\), the difference \(q'^2-q^2\) is fixed.
Zero would force identical sites since \(q\)
and \(q'\) are both \(-1\bmod9\), and the rank
and translate would agree. A nonzero integer
difference \(\Delta\) has at most
\(2\tau(|\Delta|)\) signed product decompositions.
Here \(\tau(|\Delta|)<2^{37000000}\): primes at
least 512 cost at most \(|\Delta|^{1/9}\), and
each smaller prime costs fewer than 29 bits for
its exponent choices. Use \(|\Delta|<2^{2r+3}\),
at most \(3T\) choices for \(p\), and divide by \(Y\).

For different quartets take independent conditional
means. At a fixed position and \(\delta\), each
\(\beta\) has mean at most twice its uniform
square-fibre probability \(p_\beta\). Now
\(\sum p_\beta^2\le(k+2)/A\): the map
\((u,v)\mapsto(u-v,u+v)\) has fibres of size at
most two and \((k+2)A/2\) output pairs have product
zero modulo \(A\), by counting valuations.
Thus the cross-quartet charge after all positions
is below \(2^{80}\). The same-quartet leading
charge has log at most
\(100+25+49116055+\log_2(24)+34<49116218.59\).
Together these give the claim. The number removed
by cell XOR is at most the ordered collision count,
including cells of high multiplicity. Except on
probability \(2^{-780}\) it is below \(2^{49117000}\)
for the entire input, simultaneously at all origins.

### Fixed-origin means after the cell XOR

At full depth the expected number of surviving active
cells is at least
\[
  (1-\epsilon)L(16/39)(3/2)^k-2^{49116220}
                                  >2^{64773481}.
\]
This holds for every origin fixed before the high
words. Here \(k\log_2(3/2)=64773461.02374\ldots\).
It does not follow that the least realized count
over origins exceeds this bound in probability.

For all incidences a single collision can be more
expensive. Retain just \(\nu_2(9v-1)<256\). The
minimum normalized incidence mass of these layers
exceeds \(9/40-2^{-300}\). To reproduce this,
start the even and odd values at zero and apply
the eight-branch recurrence 256 times, keeping
both parity minima by exact rationals. The recursion
stops before terminal square-zero cases. The
[replay](prime_norm_window_load.py) checks the first
four such truncations by direct enumeration.

In each retained layer the upper \(k-513\) bits
of \(s\) are uniform. The raw incidence weight
sums \(2^{|\delta|}\) over \(\delta\subseteq s\).
At each of those upper bits the two values of
\(\delta\) have equal total weight after averaging
over \(s\). Hence their weighted population is
binomial with parameter \(1/2\). Dropping all
\(|\delta|>.54k\) costs a fraction at most
\(\exp(-2(.039)^2(k-513))<2^{-400000}\)
of the nominal retained mass by Hoeffding. For the
rest each collision can cost at most \(2^{.54k}\)
incidences. Since \(49116220+.54k<k-1800000\),
the normalized fixed-origin mean after XOR, in
units of \(LA\), is at least \(9/40-2^{-299}\).
The upper bound by the uncontracted mean at
\(-4/3\) is within the same tolerance of \(9/40\).
This brackets the optimum without presuming that
the exact minimizing offset survives all cancellations.

### What is uniform over adaptively selected low bits?

Put \(a=55000000,\ h=k-a\). Retain only shifts
\(\delta=0\bmod 2^a\). The annulus (1) at one
translate with this extra congruence is exactly
the [thin strip](prime_norm_window_strips.md) with
modulus \(2^aM_0\) and length \(nK\) translated down
one high step. The earlier lower bound uses an
interior smoothed annulus, so either endpoint convention
works. Translating the uniform high word costs at
most \(1/Y\) by coupling. Except on probability
\(2^{-1650000}+1/Y\) there are over \(2^{55730969}\)
raw sites in this band.

The fraction of these shift **indices** with
\(|\delta|>.51h\) is at most \(\exp(-.0002h)\).
Their mean site count is at most
\(4n\,2^h\exp(-.0002h)\) by the earlier per-row
mean. By Markov they consume fewer than
\(2^{55730968}\) sites except on probability
below \(2^{-16000}\). Debit all cell cancellations,
even those due to other bands. More than
\(2^{55730967}\) surviving cells remain.

For **every** choice of the low \(a\) origin bits
the highs of \(s\) traverse all words as the
origin is completed. Each retained cell therefore
contributes to a fraction \(2^{-|\delta|}\) of
completions, and to \(2^{|\delta|}\) sections when
active. With failure below \(2^{-779}\), simultaneously
for all low choices, the average over completions
exceeds \(2^{27308170}\) active cells and
\(2^{55730967}\) incidences. This concerns a
suffix average. It permits exceptional individual
completions and cancellation between overlapping
intervals.

## Pricing a hybrid

For the entire first query, a partial fold selecting
48 bits already has over \(2^{67}\) expected raw
incidences, by the \(23/116\) bound. With all site
reuse, 80 selected bits suffice for over \(2^{67}\)
expected distinct sites. These are means, so a
deadline policy cannot be rejected by the means
alone. At low depths a different difficulty applies
to the [formal separable oracle](prime_norm_window_origins.md).
The \(j=0\) partial mask requires \(w\ \&\ D=0\)
and equality of both words elsewhere. Its matrix
has rank equal to the number of distinct projections
\(s\ \&\ \bar D\) attained. The columns are unit
vectors with just these labels. The full odd-square
class gives rank at least \(2^{k-|D|-3}\).

The same high-channel construction applies. In its
separated formal product each low pair has coefficient
given by one entry of an arbitrary matrix after the
high contraction. The required folded form has the
matrix above, while each query has rank at most one.
Thus a direct hybrid with \(d\) selected bits and an
exact formal separable implementation of each block
has either a huge first block or a huge explicit
list. This is a restriction of that access model.
The physical strip is an alternative way of evaluating
a block if an efficient generator can be found.
The \(D=0\) case already has the original site count
and requires that generator.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_load.py
~~~

The [replay](prime_norm_window_load.py) counted
1,398,100 section rates, 10,920 nonconsecutive
costs, 4,080 recursive totals and 128 exact
transition inequalities. Small guarded clips used
\(A=4,8,16,\ P=512A,\ M_0=75,\ n=4\), with one
real band and a guard at 5 on the sole extra lift.
There were 1,344 direct Pascal comparisons, 6,192
folds and 398 same-cell ordered pairs. The wrong
guard admitted 58 wraps. Dropping the odd test
admitted 24,462 extras. Changing endpoint inclusion
affected 22 pairs, and reversing the offset failed
1,032 checks.

A separate sum over 4,096 consecutive high words
at \(A=16,M_0=5\) counted 58,275 sites and checked
1,296 loads, 10,000 overlaps and 256 unions. The
largest relative difference on a nonempty predicted
overlap was .02078 rounded up. The analytic cell
tolerance applies at the physical scale. The first
recursive control read depth \(k-1\) for a two-bit
reduction. Indexing the stored levels by \(k-2\)
fixed it. Three low-priority M4 runs including this
stop cost 2.55 CPU seconds and 2.92 wall seconds,
peak 67,190,784 bytes. Independent prime-researchers
tested 575,488 mask identities, 3,576 square and
shift checks, 504 branch means, 8,190 total rates,
349,524 individual rates and 7,664 offsets across
eight weights. Separate reported CPU times on the
last two sets were .3314 and .0491 seconds. Other
small controls were untimed. No GPU, Colab, production
labels or predictive holdouts.

Use no historical exclusions. The wheel through
\(2^{25}\) and the 7,284 guard primes offer over
\(2^{221229661}\) prime starts per position under
Dirichlet GRH. The [56-quartet tree](prime_norm_window_zero.md)
has 7,340,032 positions, up to 1,548,608,600 input
bytes and .500027405556 conditional modeled net.
Retain the full execution, seed, false, digit and
guard charges. The base-3 primary and independent
base-6 replay cost 2,444,125.94 and 2,555,016.36
projected T4 seconds. After 75 reserve days, setup
at 4,700 seconds per real start, .0010003 per
position and one CPU second, 19,018,314 seconds
remain for the entire acquisition and other costs.
The [stopped list](prime_norm_window_annuli.md)
still allows .93929 seconds per site at cap,
including all empty regions. No method here
acquires the needed results on either calendar.

The [direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for a 50% chance on
one T4 with a concurrent M4 thread. No discovery
under the December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).
The $150,000 tier requires the first qualifying
distinct prime, verifiable UTC proof priority,
deterministic certificate, screening and computing
records, unrestricted independent reproduction
and EFF-approved refereed publication.

Next test whether the dimension of a surviving interval
can force many **odd** sections after all interval
overlaps, or whether the unaries admit a pairing
that cancels whole families of overlapping intervals.
Price a physical generator using the separated
coordinate masks at fixed low dimension. The
nonlinear rounded-root update from the prior
protocol remains open.
