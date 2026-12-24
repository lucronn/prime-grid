# How much can a cache of old prime-test fields replace?

## Plan · December 24, 2026

The [original plane argument](gfn_family_plane_reuse.md) fixes a
single old observation and forces full linear rank through five
fields. This time count collisions for **arbitrary nonlinear
decoders**, allowing the choice of fields to depend on the input.
Work with the current 11 fields, $N=2^{21}$, both multipliers,
the complete old plane residues, the old parity plane, fixed
draws, and the same subset of next planes. An invertible
transform can be applied to either image.

* Use the exact equality of the represented prime-test values
  across the carry. Count different inputs with the same two
  observations by adding continuous uniform noise to a residue
  class, then use a Euclidean ball bound. Test a cube packing
  argument independently. Seek a negligible collision fraction
  for any three to five fields, and a second-moment bound for
  two. Require valid results for composite as well as prime
  candidate values. Include a noninvertible finite multiplication
  in the toy checks.
* Count the admitted fraction of the raw signed box under the
  existing guard. Treat fixed-draw redrawing separately. Bound
  required new bits per digit at both d = 484 and 538 and across
  the parameter strip. Price a constructive side message via the
  hidden quotient of each old digit. Include the work of actually
  decoding new planes. Check signed seams, parity, endpoint
  recovery and both multipliers on short rings. A side information
  bound alone earns zero time savings.
* Use one low-priority CPU thread. Keep later observations sealed,
  no full primality tests, devices or cloud. Maintain the current
  [proof and recovery price](gfn_family_intervals.md#recount-of-the-existing-schedule)
  absent independently verified timing.

### Extension before the count

Also group two-plane differences by image size on the residue
classes. A small vector and its signed shifts give a packing
bound, while the large indices must be rare. Use the width
of the actual output interval for a fixed draw, including the
projection error. Sum these costs over pairs of eleven separate
workers. Test whether sending one 32-bit word per field and
position suffices in a model of point-to-point communication.
Include adaptive interactions with charged routing. This test
does not price communication via shared memory.

### Refinement after the first replay

Ordinary rounding of the side-message alphabet left 461 of
462 five-field choices undecided on both benchmark plans.
Condition each digit on the residue classes attaining maximum
size. Recheck the mean, second moment and guard of this product
distribution, then compare its mass to the unconditional collision
bound. Test whether this removes the integer-bit gap for all
fixed choices of three, four or five fields.

### Extension to different output fields

Before the next calculation, let k old fields predict **any**
6−k new fields, with arbitrary overlap. Test whether the input
quotient message stays optimal for k from 1 to 5. For one old
field the zero output difference needs a sharper count. Bound
the covering radius by independently rounding coordinates in a
short lattice basis, and split the possible image indices at
prime size $2^{37}$. For the five S fields test retaining only
40% of one new plane under any fixed linear projection of that
rank. Independently exhaust smaller rings with different input
and output fields and incomplete linear observations.

## Results

At **five cached S fields**, predicting any fixed rank
$\lceil 2N/5\rceil$ linear observation of just **one** next
field costs exactly as many extra bits in the worst case as
encoding the entire input given its cached residues and parity.
This includes taking that many coordinates after any invertible
linear transform. The quantifier fixes the projection before the
input. The previous [single-field argument](gfn_discovery_field_reuse.md)
forced 3,323,886 bits on its examples.

| Product cached | d | Full signed box, bits | Fixed redraw box, bits |
| --- | ---: | ---: | ---: |
| S | 484 | 18,704,212 | 16,607,060 |
| S | 538 | 19,024,236 | 16,927,084 |

More generally, on **both** benchmark plans, give the decoder
any fixed k old fields and ask for any fixed $6-k$ new fields
with $1\le k\le5$. The two sets may overlap in any way.
For old field product Q and input width $\ell C$, the exact
additional fixed-length message size is

$$
 \left\lceil N \log_2\left\lceil \frac{\ell C}{2Q}
                         \right\rceil \right\rceil .
$$

The same price applies to requesting still more outputs.
Decoding may be nonlinear and arbitrarily expensive. The upper
bound fixes a deterministic square and carry, so every digit
determines its input encoding canonically. Additional hidden state,
free side channels in redundant representations, and access to
earlier steps would change the question. The lower bound works
for any legal emission. It applies to the complete guarded input
domains below. Actual witness trajectories may be much smaller.

## Input measure and collision identity

Use the [physical parameters](gfn_family_five.md) and the
[carry bounds](gfn_discovery_parity_check.py). Write
$N=2^{21}$, $J^N=-1$, $C=dS$, $P=C^N+1$, $ST\ge5450C^2$,
$2^{158}<C<2^{159}$, $458\le d\le638$, $d$ even,
$3\nmid C$, $S>2^{149}$. For numerical rates use the tighter
[radix bounds](gfn_aligned_supply.py)
$(256\cdot3256033567)^4\le C\le(256\cdot3536515888)^4$
and $810000000<q<1104000000$. The five variable fields have
product S and the six fixed fields product T. Let $U$ denote
the product of the requested output fields. Every field is a
unit modulo P. Each variable prime divides C, and in the fixed
fields the order $2N$ does not divide the group size. Also
$4ad$ is a unit for either multiplier $a=1,3$.

For $\ell=2$ each input digit is in $[-C,C)$, for $\ell=1$
in the length-C interval starting at $-\lfloor32764C/65536\rfloor$.
At legal draw 32764 this second interval redraws exactly to
itself by the [checkpoint rule](gfn_discovery_parity_bridge.py).
The draw table for the next carry is fixed. Each residue under
evaluation at C has at most $\ell^N$ representatives, by cutting
the box into translates of the radix-C cube.

Retain inputs with every negacyclic square coefficient smaller
in absolute value than $.995\cdot5450 C^2$. For independent
uniform digits divide by C. The absolute mean is at most
$4/65536+1/(2C)$, the second moment at most $1/3+10^{-10}$.
Each coefficient has at most two diagonal terms and at most
$N/2$ independent signed doubled products of disjoint pairs.
The diagonals and absolute sum of pair means together cost
less than 3. A centered term has magnitude below 3 and the
total variance is at most $2N(1/3+10^{-10})^2$. Bernstein with
gap $.995\cdot5450-3$ gives exponent 31.15226455. The union
bound over both tails and N coefficients is below $2^{-22}$.

The old cache contains the field residues, any functions of them
including their squares, and the digit parity. The next digits
satisfy $Z(C)=adX(C)^2\bmod P$. Two distinct inputs sharing
both observations obey
$$
 X'-X=2QV,\quad Z'-Z=UW,\qquad
 W=\frac{4adQ}{U} V(X+QV)\pmod{J-C}.
$$
The quotient by $J-C$ is the cyclic additive group modulo P.
Write $B=C/Q$, $E=C/U$. Then $0<\|V\|_\infty\le\ell B/2$.
Always $\|W\|_\infty\le2E$. For fixed draws, each output
digit divided by C lies in an interval of width at most
$1+8/65536+2(10800829)/C$ by the projection and preceding carry.
Consequently $\|W\|_\infty<\alpha E$ with $\alpha=1.001$.

## Counting collisions by volume

In the real vector space of coefficients, let $D=J-C$ denote
the matrix of multiplication. Its lattice has covolume P.
Multiplication by nonzero V is nonsingular because $x^N+1$
is irreducible over the rationals. V commutes with D and
therefore induces a surjective map of the continuous torus,
preserving uniform measure. The map on the finite residues
can still have a kernel.

Fix V. As X ranges over the P classes, the factor
$(4adQ/U)(X+QV)$ ranges uniformly over the same classes.
Add independent uniform half-unit cube jitter $\delta$ to
integer representatives. This tiles the continuous torus.
The expected squared length of $V\delta$ is at most
$N^2 B^2/12$ by summing the row variances. For at least half
of the jitter the length is at most $NB/\sqrt6$. Thus every
class capable of reaching W spends at least half its mass
in the image of a ball of radius $2\sqrt N E+NB/\sqrt6$.
The projected volume is at most the full ball volume. For $U=Q$
at most $2(2500B)^N$ classes qualify, using
$\sqrt{2\pi e}(2+\sqrt{N/6})<2500$.

There are at most $(\ell B+1)^N$ differences. Multiply by the
alias bound and divide by $H=(\ell C)^N$. Ordered off-diagonal
collisions per input are at most $2\rho^N$ where
$\rho=2500(\ell C+Q)/Q^2$. For k = 3, 4, 5 this is below
$2\cdot 2^{-tN}$ for $t=6,65,124$ respectively.
For three old and three different new fields, use the minimum
possible three-field product on both sides to retain $t=6$.

For k = 4 or 5 and $6-k$ new fields, use a box in place of the
ball. The jitter changes each coordinate by at most $NB/2$.
The rate before raising to power N is at most
$$
  (\ell C/Q+1)(2\alpha/U+N/Q)<.00000953 .
$$
If $Q=S$ and $U=q$ is a single prime, a linear observation of
rank at least $\lceil 2N/5\rceil$ leaves at most $q^{3N/5}$
possible differences modulo q. For each such vector t write
$Z'-Z=t+qW$. This translates the box and the residue relation
without changing either volume. The total rate is bounded by
$$
  (2\cdot638+1)(2\alpha q^{-2/5}+N q^{3/5}/2^{149})<.71 .
$$
The argument covers every fixed projection separately.

## Discrete count for one or two old fields

For fixed V write g for the index of its image on the finite
residues. Both V and W lie in the preimage lattice $\Lambda_g$
of the subgroup, with determinant g. Each reachable W has g
preimages. This follows from the unit factors in the identity.
Let $r=g^{1/N}$. The lattice is invariant under signed shift.
The N shifts of any nonzero member are independent. Hadamard
applied to V gives $r\le\sqrt N\,\ell B/2$, and for nonzero W
also $r\le\sqrt N\,\alpha E$.

The integer cube from zero through $\lfloor r\rfloor$ has
more than g points. Subtract two points in the same coset
to get a nonzero vector of sup norm at most r. Its signed
shifts generate a sublattice with parallelepiped of coordinate
width at most $Nr$. Tiling each sublattice coset in $\Lambda_g$
and summing the index gives at most $(L+Nr)^N/g$ points in
any translated box of side L.

There are fewer than $32^N$ possible g. Each prime dividing P
equals $1\bmod 2N$ by the order of C. Up to $2^{37}$ there
are at most $2^{15}$ such primes, each with fewer than $2^{25}$
possible exponent choices. For larger primes, charge one bit
per occurrence including repetitions. The sum of bit costs
is at most $25\cdot2^{15}+(159N+1)/37<5N$.

For nonzero W, count both boxes, multiply by g and the alias
bound, then divide by H. For each index the Nth root is at most
$(\ell B+Nr)(2\alpha E+Nr)/(rC)$. Summing over g gives rate
$$
 32\left(\frac{2\ell\alpha C}{QU}+\frac{N\ell}{Q}
      +\frac{2N\alpha}{U}+\frac{N^{5/2}\alpha}{U}\right).
$$
For W zero, independently round each real coefficient in the
short shift sublattice basis up or down with its unbiased probabilities.
The mean squared error is at most $N^2r^2/4$, hence covering
radius at most $Nr/2$ for the sublattice and for $\Lambda_g$.
Attach disjoint Voronoi cells of volume
g to the V points in the box. Their union lies in a ball of
radius $(\sqrt N\ell B+Nr)/2$. Multiplying the count by g
and normalizing gives rate at most
$32\cdot2.1\ell(1+N/2)/Q$. For k = 1 the two worst rates are
.166006 and .173987 rounded up, for k = 2 their sum is below
.000305. Thus in both cases fewer than $2^{-N}H$ ordered
collisions survive.

## Matching the exact bit count

Put $m=\lceil\ell C/(2Q)\rceil$. Send the index of each digit
within its residue class modulo $2Q$ above the left endpoint.
Pack the N indices in base m. CRT and the old parity recover the
digits, after which one can recompute the entire deterministic
step. This upper bound still pays for the square and carry.

Discard guarded failures and any input participating in a collision.
For the field pairs above more than $(1-2^{-21})H$ distinct
observation pairs remain. Divide by at most $(2Q)^N$ old images.
On both plans this already proves the bit ceiling for every
k from 1 through 4. For $Q=S$ the alphabet is exactly $\ell d/2$,
and the same bound proves the ceiling even for the partial output
for every one of the 61 allowed d values. All logarithmic
rounding checks use interval arithmetic at 192 bits.

For other five-field choices use only the
$s=\ell C-2Q(m-1)$ residue classes having exactly m aliases.
A uniform digit on this restriction is the left endpoint plus
independent uniform integers on $[0,s)$ and $[0,m)$, the latter
multiplied by $2Q$. Its mean is unchanged. Its normalized variance
is $(s^2-1+4Q^2(m^2-1))/(12C^2)$. The second moment is below
.34 for all the tested masks. Bernstein now gives exponent
29.9559564 and guard loss below $2^{-18}$. The digit mass is
$f=sm/(\ell C)$. Whenever $f>4\rho$ for the applicable collision
rate, the conditional collision loss is at most $2(1/4)^N$.
The remaining inputs use at most $s^N$ old observations, so
some old observation has more than $(1-2^{-17})m^N$ distinct
next images. This closes all 922 outstanding cases per plan
over both widths. The [subset checker](gfn_family_cache_subset.py)
uses the smallest output product for each k. These 4,092 fixed
input checks cover every choice of the new fields at once.

For adaptive selection of k old fields with those same k requested
at output, allow the decoder the selector for free. On the full
uniform box, with b additional bits and at most L predictions,
the probability of a correct guarded answer for k from 3 through
5 is at most
$$
 L2^b \sum_A (2Q_A/(\ell C))^N + 2\sum_A\rho_A^N .
$$
Take the union over subsets after counting the inputs with
unique observation pairs for each. For all guarded inputs on
the raw box, the resulting five-field bit intervals, using
the largest Q for the upper code, are 17,584,942 to 17,590,948
for d = 484 and 17,796,884 to 17,800,291 for d = 538.
The two-field adaptive calculation instead uses Cauchy on
each selector. With $s_0$ selector choices its success fraction
for a single prediction is bounded by
$s_0\max_A\sqrt{3\cdot 2^b(2Q_A\rho_A/(\ell C))^N}$
using $1+2\rho_A^N\le3\rho_A^N$.

## Private field owners

Take two old fields and the same two new fields. Here $B>2^{96}$.
For $r\le2^{40}$ sum over V once without grouping, then count
W in its lattice, charging g preimages. For larger r use the
two-box count and a loose $256^N$ index bound. Before aliases,
normalize by $B^{2N}$. The sum of the two Nth-root bounds is
$$
 (\ell+1/B)(2\alpha+N2^{40}/B)
 +256\left(2\alpha\ell/2^{40}
       +(\ell+2\alpha)N/B+N^{5/2}\ell/(2B)\right)
 <4.01\ell/2 .
$$
After restoring aliases the off-diagonal upper bound
$\ell^N B^{2N}(4.01\ell/2)^N$ exceeds the H diagonal entries.
For M different incoming transcripts, Cauchy on the counts of
successful inputs per old observation and transcript gives
success fraction squared at most $2M(4.01/Q)^N$. Indeed there
are at most $(2Q)^N M$ bins. Every ordered pair within a
successful bin matches the next fields.

Consider eleven private workers, one per field, required to
produce their own new fields. Give them the input parity.
A pair can simulate its local work from its initial data and
the messages entering the pair. Fix the coins independently of
the input. Charge timing, routing, boundaries and control choices
if informative. A cut using fewer than
$N\log_2(Q/4.01)-129$ bits has fewer than
$2^{N\log_2(Q/4.01)-128}$ possible transcripts. Thus except
on a fraction below $2^{-55}$ of uniform guarded inputs,
a correct protocol must meet all 55 cut thresholds together.
The union bound includes the guard conditioning.

Each point-to-point bit enters nine cuts and each prime appears
in ten pairs. The total traffic in bits per digit is at least
$$
 \frac{10\log_2(ST)-55\log_2(4.01)-55\cdot129/N}{9}
 >352.65761.
$$
This is **88.1644 MiB per square**, exceeding one 32-bit word
per field and position. The plan-specific bounds exceed 88.55567
and 88.54135 MiB. This model charges private communication.
The staged GPU uses shared memory, and co-location, broadcast
or persistent joint state require other models.

## Checks and reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).
The [volume checker](gfn_family_cache_volume.py) exhausts tiny
prime and composite cases at lengths 2 and 4 for both
multipliers. The [discrete count](gfn_family_cache_cut.py)
agrees on 336 finite counts, including 16 proper subgroup
cases. The [codec](gfn_family_cache_codec.py) recovers 144
packets, detects 432 mutations, tests 240 unchanged redraws
and verifies 10,560 next-field words. The different-field
checker finds 3,236 colliding pairs on tiny partial observations.
Of those 2,977 have a hidden difference and 259 match the full
output. Substituting the input modulus for the output modulus
breaks 2,562 identities.

~~~sh
probe gfn_family_cache_volume.py
probe gfn_family_cache_cut.py
probe gfn_family_cache_codec.py
probe gfn_family_cache_subset.py
~~~

The four local checks used 4.81 CPU and 5.02 wall seconds
in total on a low-priority M4 thread, peak resident memory
117,768,192 bytes. No GPU or cloud work. Retire exact short
corrections in the stated models. No change to the
[conditional search cost](gfn_family_intervals.md#recount-of-the-existing-schedule).
