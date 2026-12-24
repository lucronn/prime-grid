# Can the square omit two quarter transforms?

## Protocol before the mask replay · December 23, 2026

The [ten-plane count](gfn_discovery_plane_capacity.md) concerns
a centered lift. Test a decoder allowed to use the entire retained
square, including nonlocal information and an arbitrary decoding
rule. Keep the [eleven-field grid](gfn_discovery_parity_grid.md),
$n=2^{21}$, $C=dS$, $458\le d\le638$, and $M=C^n+1$. Use only
the two public arithmetic fixtures and the field inventory.
Keep holdouts sealed and the discovery and proof costs fixed.

* Split each field square into four branches at $Y=X^{n/4}$.
  In each of the 946 two-branch deletions, test whether the
  surviving 42 branches plus the entire input parity map can
  distinguish two guarded inputs with different true squares
  modulo M. Include deletions in different fields. Allow the
  decoder the multiplier, scales, rounding table and arbitrary
  existing configuration. Require actual coefficient bounds
  and exact agreement with the addressed signed ring, including
  an independent direct check on a shorter ring.
* Try two polynomials A and B of degree below four. Arrange
  the products to vanish on all retained branches. Put A on
  one offset and B on the next, then reverse the sign of B.
  Use both extremes of the carry multiplier. Try to distinguish
  the pair by adding back either missing branch, the old field
  inputs or a change of wrap. Check the original integer
  power at smaller lengths. A symbolic bound over the whole
  grid must allow the omitted primes to be the smallest ones.
* Price the obstruction under independent 13-bit midpoint
  draws. Permit selection of the omitted pair based on the
  entire random table, independently of the input. Use
  disjoint translations and a union bound over deletion pairs
  to test failure on at least one input fixed **before** the
  draws. Compare with the $2\cdot10^{-11}$ arithmetic allowance.
  Explicitly delimit any claim about input-aware choices,
  extra observations, retries and actual witness trajectories.
* Extend the deterministic test to narrower branches where
  possible. Use exact integer bounds, one low-priority host
  thread and no device runs. A field-word comparison alone
  earns no change to the campaign estimate.

## Result

For **all 946 pairs of omitted branches**, two inputs have the
same 42 remaining square images and the same input parity at
every position, yet they require different answers modulo M.
This holds even for a decoder that processes all its retained
results together. Restoring either missing branch distinguishes
the two inputs.

Allow the choice of the missing pair to depend on the entire
random rounding table, independently of the input. For at least
one input fixed before that table, the probability of an incorrect
answer exceeds **$2.502\cdot10^{-10}$** if the decoder must return
a result from these observations alone. This exceeds the current
$2\cdot10^{-11}$ allowance for a whole attempt. It is a worst-case
statement about arbitrary legal starting residues. The input
distribution along an actual primality test could be different.

## Two polynomials

Write $L=n/4$, $Y=X^L$ in $\mathbb Z[X]/(X^n+1)$. A branch
$(q,r)$ supplies the complete square modulo q and $X^L-r$.
The four choices satisfy $r^4=-1\bmod q$ and exist for all
64 field primes. The transform may apply known invertible
scales. The observation here is the mathematical field data.

Order the retained slots by increasing q with ties arbitrary.
Give the lowest 21 to B and the highest 21 to A. For either
list with product D, there exists a nonzero integer polynomial
of degree below four vanishing at every assigned slot, with
absolute coefficients at most $\lfloor D^{1/4}\rfloor$. Evaluate
all four-tuples from zero through that bound at the assigned
roots. There are more tuples than the D possible images, so
subtract two with equal images.

Put $q_-=810024961$ and $q_+=1103626241$. There are initially
20 slots from the five variable fields with product $S^4$.
Deleting at most two of them leaves at least 18. Each replacement
costs at most $q_+/q_-$, and B has one extra slot. Thus

$$
 D_A\le q_+^{21},\qquad
 D_B\le S^4 q_+(q_+/q_-)^2.
$$

The [radix floor](gfn_discovery_parity_grid.md) and
[minimum d](gfn_discovery_parity_extremes.md) give
$\max|A_i|<.619C$ and $\max|B_i|<.465C$ by fourth powers.
Neither polynomial can vanish on a 22nd slot. Its nonzero
absolute norm is at most $(\sum_i a_i^2)^2\le16q_+^{21}$
by the arithmetic and geometric means over the four conjugates.
Each vanishing slot contributes a factor q to the norm, even
for distinct roots at the same prime. Indeed multiplication
by the polynomial reduces to a diagonal map in the four roots
modulo q. A nullity of j makes its integer determinant divisible
by $q^j$, by lifting a basis with j kernel columns. The replay
checks $16q_+^{21}<q_-^{22}$.

Take different offsets $0\le t,s<L$ and put

$$
 x_\pm=X^t A(Y)\pm X^s B(Y),\qquad
 x_+^2-x_-^2=4X^{t+s}A(Y)B(Y).
$$

Both signs have identical digit parities and at most eight
nonzero digits. All square coefficients have magnitude below
$8C^2<.995Q$ under $Q\ge5450C^2$. The displayed difference
vanishes at every retained slot and is nonzero at each missing
slot. Over the integers $AB$ reduced modulo $Y^4+1$ is nonzero
by irreducibility. Its coefficients have magnitude below
$4C^2$. As $C^L>8C^2$, its value at $C^L$ is nonzero and
strictly smaller in magnitude than $C^n+1$. Multiplication by
$4C^{t+s}$, by the stored scale $d^2$ and by either multiplier
1 or 3 preserves this distinction modulo M. All are units.

The deterministic ambiguity extends to $k=4,8,\ldots,2048$
branches per field at $Y=X^{n/k}$, deleting any $k/2$ slots.
Give each polynomial $21k/4$ slots. The product bounds above
are raised to $k/4$, preserving the same coefficient limits by
the k-dimensional counting argument. The polynomial $Y^k+1$
is cyclotomic, $C^{n/k}>2kC^2$, and the input support is at
most $2k\le4096<.995\cdot5450$. The probability estimates
below use four branches only.

## Rounding tables

Let $J$ be the signed shift and $H=CI-J$. On a redraw use
$x-H\lfloor H^{-1}x+U+e\rfloor$ with independent midpoints
$U_i=(j_i+1/2)/8192$ and $|e_i|\le2^{-15}$. This permits the
[quoted projection error](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
The tail beyond $x_i/C$ in $H^{-1}x$ has magnitude at most
$1/(C-1)$. Both signs redraw to themselves under these events.

* A positive A entry gets one of the lowest 3,112 bins, a
  negative entry one of the highest 3,112. Give a zero entry
  either sign in advance.
* Every B entry gets one of the 566 central bins, indices
  3,813 through 4,378 inclusive. This works for either sign.
* All remaining coordinates are zero. Every midpoint works.

The replay checks the endpoints including the tail and error.
An exact change of representative $x\mapsto x+Hk$ just adds
the integer vector k inside the floor. For a fixed mask,
orientation and pair of offsets, at least one fixed input has
failure probability at least
$\tfrac12(3112\cdot566/8192^2)^4>2.37\cdot10^{-7}$.

### A mask selected after seeing the table

Rotate A alone by $Y^j$ for $0\le j<8$, moving its assigned
signs with it. Vanishing is preserved. Four rotations negate
the signs, so every sign orbit has size eight. The sixteen
sign strings form exactly two orbits. At any offset the four
draws can fit orbit 1, orbit 2 or B, three disjoint events of
probabilities $u,u,b$ respectively, with

$$
 u=8(3112/8192)^4,\qquad b=(566/8192)^4.
$$

For adjacent offsets in either order the success probability
for a specified orbit is $p=2ub$. Partition the L offsets into
$L/2$ disjoint adjacent pairs. Seeing both orbits at least once
in successful pairs suffices for simultaneous ambiguity across
every mask. Inclusion and exclusion give probability at least

$$
 1-2(1-p)^{L/2}+(1-2p)^{L/2}>.74541.
$$

For the selected mask some ambiguous pair then occurs among the
$946\cdot L\cdot8\cdot2=7{,}935{,}623{,}168$ labeled inputs fixed
before the draw. The sum of their failure probabilities is at
least this event probability, even with random decoding, since
the two indistinguishable answers cannot both be correct.
Averaging gives a fixed-input floor above $9.39\cdot10^{-11}$.

With any distinct offsets, seeing all three categories among
the L offsets suffices. A union bound gives simultaneous
ambiguity with probability at least
$1-(1-b)^L-2(1-u)^L>.9999935$. The [replay](gfn_discovery_quarter_mask.py)
bounds the powers by repeated squaring with outward rounding
on a 128-bit fractional grid.

For a stronger fixed-input result, fix B at offset zero and
allow all $m=L-1$ other offsets for A. Count the two orbit
events there as $N_1,N_2$, with common mean $\mu=m\cdot u$. The difference has
mean zero and variance $2\mu$. Hence

$$
 E\min(N_1,N_2)=\mu-\tfrac12 E|N_1-N_2|
 \ge\mu-\sqrt{\mu/2}>\mu-209.
$$

When the B event holds, every possible choice of mask leaves
at least $\min(N_1,N_2)$ ambiguous pairs among its labeled
inputs. The event at zero is independent of the two counts.
Summing errors over the fixed family and averaging gives at
least one fixed input with failure probability at least

$$
 \frac{b(\mu-209)}{946\cdot m\cdot8\cdot2}>2.502\cdot10^{-10}.
$$

This includes independent random coins in mask selection.
The decoder can read the parity map. The mask selection rule
must be independent of the input, including its parity.

## Arithmetic replay

For each slot use Euclidean division on q and $Y-r$ in
$\mathbb Z[Y]/(Y^4+1)$. For $z=(a,b,c,d)$ let
$D=\sum_i z_i^2$ and $F=ab+bc+cd-ad$. The norm is
$D^2-2F^2$. Round the four quotient coefficients to nearest
integers. The error has $D\le1$, and at the corners with
$D=1$ we have $|F|=1/2$. Thus the remainder norm decreases.
Check that every final factor has norm q and the intended
zero. Multiply the 21 factors and reduce the sum of squares
using the unit $1+Y-Y^3$ and its inverse. Check the resulting
coefficients directly against the limits from the existence proof.

| Public d | Max absolute A digit / C | Max absolute B digit / C | Same-field masks | Cross-field masks |
| ---: | ---: | ---: | ---: | ---: |
| 484 | .576690 | .418642 | 66 | 880 |
| 538 | .537675 | .386991 | 66 | 880 |

Maxima are rounded upward. The two replays checked 79,464
equal retained images and 3,784 distinguishing restored images.
All 166,496 scaled branch results from direct sparse squaring
at physical length agreed with an independent length-32
reduction of the inputs followed by squaring. Direct integer
powers in the short ring distinguished all pairs at both
multipliers. Using a positive wrap changed every retained
image in the control. The old input distinguished 23 of the
44 branches per mask.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_quarter_mask.py
~~~

The final replay used 2.86 CPU / 2.92 wall seconds and
77,889,536 bytes peak RSS on one Apple M4 thread. A preliminary
factor search and an earlier replay were additional.

## Cost and scope

The [binary transform price](gfn_discovery_trit_dispatch.md)
assigns $4096(641+591+1286)$ warp instruction visits per
field. Charging proportionally for half a field suggests
5,156,864 visits, 3.753% to 3.755% of a [complete interior
bit](gfn_discovery_trit_wings.md#comparison-per-trit).
Some early stages are shared. The counts supply no device
timing or campaign saving.

Retire unconditional omission at this interface. An input-aware
mask, extra stored input information, redundant representatives,
a verified fallback or a restriction to reachable states changes
the problem. In particular, a decoder allowed a fallback can
charge an ambiguous answer to a retry. A next test can measure
whether a cheaper extra observation resolves ambiguity before
the saved arithmetic is spent.
