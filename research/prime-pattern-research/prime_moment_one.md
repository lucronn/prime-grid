# One unweighted first moment using fixed address residues

## Construction and test · 2026-12-19

Can one nonadaptive measurement replace both
[additive replies](prime_cache_sums.md)? Use only the
first moment of the true norm positions, with every
representation counted once. Require the measurement
to identify a prime with conditional probability above
half, including overflow and the proof losses. Compare
an ordinary affine XOR, a sum of two factored masks
and a nonlinear address code. In the two-product plan
the single answer is **174 bytes** at the smaller cap.
The two products concern the address mask. The two
unary series are common to both.

### Encoding in the progression

Use the [large wheel](prime_cube_wheel.md) through
\(2^{20}\), with the prescribed residues one at three
and two at five, and any permitted other fixed units.
Write \(X=2^{2k},\ k=166096404,\ d=164585019\),
\(W\) for the odd primorial, \(m=2^{d+1}W\),
\(K=2^{k+450},\ Y=\lfloor X/(256m)\rfloor\).
Retain the original denominator law with \(C=2048\)
and either 23 or 24 shifts. Keep the step \(m\)
fixed throughout. Only the intercept inside each
label's progression will have a new low residue.

Let \(B=2^b\) be a count cap. Use an injective code
\[
 f_e=1+\sum_{j=1}^{h-1} B^j z_j(e),\qquad
 z_j(e)\in\{0,1\},\quad t=bh,\quad \sigma=2^{d-t}.
\]
All primary choices below have even \(t\). Use CRT to
choose \(0<c_0<2^tW\) with \(c_0=W\bmod 2^t\) and
\(\sigma c_0-1=n_p\bmod p\) at each odd wheel prime.
Set
\[
 \begin{split}
 A_0&=m\lceil3X/(4m)\rceil+\sigma c_0-1,\\
 N_e&=A_0+m(a+e\cdot\Delta)+\sigma W(f_e-1).
 \end{split}                                                   \tag{1}
\]
Both the new origin adjustment and the address
adjustment are below \(m/2\). Distinct codes give
distinct labels even on the uniform integer-shift
draw, by reduction of \((N_e+1)/\sigma\bmod 2^t\).
In all cases
\[
        (N_e+1)/\sigma=W f_e\bmod 2^t .
\]
The value on the left is odd. The unchanged odd
wheel targets, \(mK<X/128\) and \(24mY\le3X/32\)
give \(7\bmod24\) and the same 100-million-digit
interval \((3X/4,7X/8)\).

For \(u=4x^2,\ v=3y^2\) of a true positive odd
representation, the residues of \(u,v\) modulo
\(\sigma\) sum to exactly \(\sigma-1\). Their sum
cannot be \(2\sigma-1\). Also \(u\ne0\bmod\sigma\).
Thus the single additive statistic
\[
 T=\sum_{e,u+v=N_e}
       \left(\left\lceil u/\sigma\right\rceil+
                         \left\lfloor v/\sigma\right\rfloor\right)
   =\sum_{e,u+v=N_e}(N_e+1)/\sigma\pmod {2^t}                  \tag{2}
\]
has no carry uncertainty at all. The second expression
is the ordinary first moment in the coordinate
\((N+1)/\sigma\). Multiplying by the odd inverse of
\(W\bmod2^t\) recovers the sum of the address codes.
When the total representation count \(R<B\), the
low base-\(B\) digit is \(R\), and the others are
counts of the indicated tag bits. Their low bits
give the same parities one would obtain from just
the labels of odd multiplicity. A separate count
answer is unnecessary. Charge the entire event
\(R\ge B\) even if unrecognized by the decoder.

The [ellipse count](prime_cache_edges.md) applies
separately at every tag. Modulo \(2^{d+1}\) every
odd \(x\) still has four choices of \(y\), since
\((N_e-4x^2)/3=1\bmod8\). The shell width and
all odd factors are unchanged, so
\(\mathbb E R<q\) for \(q\) labels. Thus the cap
debit is at most \(q/B\).

### A single coefficient and two factored masks

Use \(q=2^{24}\) and split by \(e_0\), with payload
\(e_1,\ldots,e_{23}\). Take \(h=48\) and
\[
 f_e=1+B e_0+
 \sum_{i=1}^{23}e_i\left((1-e_0)B^{i+1}+e_0B^{i+24}\right).
                                                               \tag{3}
\]
The digit at \(B\) counts half one. Subtract it
from the total for half zero. The two remaining blocks
of 23 digits give the address XORs separately. Select
the first odd half, in order zero then one. Propose
the label at its XOR, with the half bit restored.
If both counts are even, stop for failure.

For an explicit generating function, use both
unaries clipped to \(0<u,v<7X/8\), with odd \(x\)
and \(y=\pm3\bmod16\). These restrictions follow
from \(N_e=-1\bmod32\). Take monomials at
\((u-4)/32,(v-27)/32\), respectively. In the ring
with \(\eta^2=0\) and base coefficients modulo \(2^t\)
give them coefficients
\(1+\eta\lceil u/\sigma\rceil\) and
\(1+\eta\lfloor v/\sigma\rfloor\). Their product
uses the first moment by ordinary addition. Write
\(A=A_0+ma\), \(a_i=m\Delta_i/32,\ l=\sigma W/32\).
The address mask is
\[
 \prod_{i=1}^{23}(1+z^{-a_i-lB^{i+1}})
   + z^{-a_0-lB}\prod_{i=1}^{23}(1+z^{-a_i-lB^{i+24}}).
                                                               \tag{4}
\]
Multiply the common unary product by (4) and read
the \(\eta\) coefficient at \((A-31)/32\) modulo
\(z^{X/16}-1\). The physical period \(2X\) exceeds
the entire possible displacement. Scaling all
exponents by the odd denominator product \(P\)
keeps the original short \(u_i\) offset formula
and adds the explicit shifted terms \(-PlB^j\).
One may pack the dual coefficients into ordinary
integers using \(\eta=2^t\bmod2^{2t}\) here, since
the low coefficient at the requested position
is \(R<B<2^t\) on success. The proof uses only
the moment component.

This replaces an adaptive second evaluation by
46 binomials in two products and a prefactor. A
method which separately evaluates the two products
must charge both. Ring operations, carries and
the changed low section need to be priced even
if the common input is generated only once.

## A finite conditional lower bound

Write \(n=2^{23}\), \(p=m/(\varphi(m)\log X)\),
\(\lambda=np\in(.8995,.9)\) by the [directed
wheel arithmetic](prime_cube_compact.md). Assume
Dirichlet GRH and no prior exclusions. First take
uniform independent integer shifts. Let \(Z_0,Z_1\)
be the true prime counts, \(Z=Z_0+Z_1\). Credit the
disjoint events
\[
   Z_0=1,\qquad (Z_0,Z_1)=(0,1),\qquad (Z_0,Z_1)=(2,1).
\]
For \(J_s(z)=\sum_{i=0}^s(-1)^i\binom zi\)
the following is a pointwise minorant for their union:
\[
 Z_0J_7(Z_0-1)+Z_1J_7(Z-1)+\binom{Z_0}2 Z_1 J_5(Z-3).
                                                               \tag{5}
\]
Each prefactor selects the indicated witnesses,
with its term zero when those witnesses are absent.
An odd truncation on the remaining tags bounds
the empty event from below.

### Uniformity of the joint moments

Apply the [affine-rank proof](prime_cache.md) with
at most eight distinct rows and no visible anchor
bits. For clarity about the changed intercepts,
choose the independent columns including the
anchor and tile their image in **index** units.
Use separate fixed additive label constants for
the rows. The independent singleton classes have
modulus \(m\delta\) for the same determinant
\(\delta\), and each is reduced since every prime
of \(\delta\) divides \(m\). For nonsingleton
groups the slopes are still \(ma_i\), with the
same replacement minors. A forbidden-root collision
outside the wheel requires a divisor of
\(a_iN_j-a_jN_i\), still below \(2^{H+77}\) in
absolute value with \(H=2k\). A resultant cannot
vanish identically since distinct tags have
nonproportional augmented coefficient vectors.
The exceptional hyperplane, logarithm, volume
and endpoint bounds there hold with these constants.
The tag-independent offsets are fixed before the
random draw, and the added offsets in (1) have
absolute size below \(m\). All extended endpoints
remain inside \((X/2,X)\).

Consequently the independent contribution is
between \((1-2^{-50})p_-^r\) and
\((1+2^{-24})p_+^r\) for the directed endpoints
\(p_+/p_-=1+10^{-12}\). At rank deficit \(j\)
multiply the upper bound by at most
\[
       C_j\le (j+1)!\,16.01^j(3/2)^{j(j+1)/2}.
\]
Indeed the nonsingleton group sizes have total
at most \(2j\). Merging two groups of sizes
\(u,v\ge2\) into size \(u+v-1\) only increases
the factorial and pair bounds.

For any term of (5) choose the witnesses without
replacement in their specified halves, then choose
the other indices without replacement in the
specified half or the whole grid. At most seven
choices have already been made. The earlier affine
span contains at most \(2^{r-2}\) binary vertices
at each possible dependent draw, by projection
onto independent coordinates. Thus the chance of
deficit at least \(j\) is bounded by
\(\binom{r-1}j\alpha_r^j,\ \alpha_r=2^{r-2}/(n-7)\).
The upward relative excess from dependent sets
is at most
\[
 \sum_{j=1}^{r-1}\binom{r-1}j\alpha_r^j
              (j+1)!\,16.01^j(3/2)^{j(j+1)/2}.
\]
At six and eight rows respectively the \(j=1\)
terms are below .000459 and .002566. The ratio of
the next term to the current term is
\[
 \frac{r-1-j}{j+1}\alpha_r(j+2)16.01(3/2)^{j+1}
      <.01 \qquad(1\le j<r-1,\ r\le8).
\]
The two sums are therefore below .00047 and .0026.
For a lower bound delete
every dependent tuple. The replacement of falling
factorials by powers costs at most \(28/n\) in
relative error, by the union bound on collisions.
For each unsigned term, including the independent
rate errors, the resulting relative errors are
below .0005 through degree six and .003 through
degree eight. The same estimates apply on the
23-shift cube and with witnesses chosen from the
whole grid only.

### Arithmetic and transfer

With \(F_s(x)=\sum_{j=0}^s(-x)^j/j!\), the main
term in (5) is
\[
       \lambda F_7(\lambda)+\lambda F_7(2\lambda)
                    +\tfrac12\lambda^3 F_5(2\lambda).
\]
The odd truncations decrease on the positive
axis, since the preceding even truncations are
positive. At .9 and 1.8 one has
\(F_7(.9)>.4065,\ F_7(1.8)>.1630,\ F_5(1.8)>.1279\).
The sum is above .5587. The absolute coefficient
sum is below
\(.9e^{.9}+( .9+.9^3/2)e^{1.8}<10\).
The part in degrees seven and eight is below
\[
 .9\sum_{j=6}^7\frac{.9^j+1.8^j}{j!}
       +\frac{.9^3}2\sum_{j=4}^5\frac{1.8^j}{j!}<.28 .
\]
Thus .006 covers all joint moment errors here.

Transfer the bounded three-event payoff, using
respectively two, two and six rectangles on
the count split at any shift. At fixed other
shifts a side depends only on \(a\) or only
on \(a+\Delta_i\), even with the different
intercepts. The [rounded shift discrepancy](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
is unchanged at \(2^{-42}\) because \(C,Y\)
and the denominator and numerator laws are
unchanged. Hence the total transfer cost is below
\(240\sqrt2\,2^{-42}<2^{-33}\). Use \(2^{-30}\)
for this transfer, the sampler, denominator
coupling and proof distance. The ordinary error
is below .000001716 by the [same cofactor
bound](prime_cube_wheel.md) at twice the previous
label count. All label classes remain reduced.
Subtract the assumed .002002 execution loss and
\(2^{24-b}\) for the record cap. This gives

| \(b\) | Single moment bits | Bytes | Net lower bound above |
|---:|---:|---:|---:|
| 29 | 1,392 | 174 | .5194 |
| 32 | 1,536 | 192 | .5467 |

Here .5587 minus .006 minus .002004 minus
\(1/32\) exceeds .5194, and using \(1/256\)
instead exceeds .5467. These are paper bounds.
The last digit needs only its parity. With the
same physical labels, reducing the answer and
the inverse multiplication modulo \(2^{47b+1}\)
suffices because no lower digit carries on success.
This takes 1,364 or 1,505 bits, **171 or 189 bytes**.

There is a size constraint on any such cyclic sum
with a universal decoder. Require one odd address
whenever the odd support is a singleton or a pair
spanning the halves, with arbitrary even multiplicities
added and fewer than \(B\) total records. Let \(A_U\)
be the set of sums of at most \(U\) arbitrary codes
in \(\mathbb Z/2^s\), allowing repeats. For \(2\le U<B\)
the \(n^2\) translates
\[
   f_e+f_f+2A_{\lfloor(U-2)/2\rfloor},
       \qquad e\text{ in half zero},\ f\text{ in half one},
\]
are disjoint. Pairs with no common member need
different outputs. For pairs sharing one member,
subtract its code from any collision to produce
two indistinguishable distinct singleton supports.
Doubling loses at most a factor two in size.
Thus \(|A_2|\ge n^2\), and each step \(U\mapsto 2U+2\)
multiplies the lower bound by \(n^2/2\). After
\(b-2\) steps, \(U=B-2\) and
\(s\ge46+45(b-2)\), or **1,261 and 1,396 bits**.
This lower bound uses arbitrary nuisance records
and a decoder seeing only the cyclic sum. It leaves
open shorter summaries specialized to physical inputs.

## Other masks and a limitation

On the original **23-shift** draw, take the half
and two quarter blocks in the [fixed-block proof](prime_cache_sums.md).
Use the low count digit, two block indicators
and the \(22+21+21\) payload bits, zeroing each
payload outside its own block. This gives 67
digits at \(b=32\), hence **268 bytes**. It is
a sum of three products of 22, 21 and 21 binomials.
The same calculation yields a floor above .5037.
For the required four- and six-row split sieve
in that proof the fixed intercept changes replace
an index difference by an actual label difference.
Each still has a remaining independent shift with
slope a unit outside the wheel. In the Hölder
bound sum over \(d\le X\) with weights
\(\prod_{\ell\mid d}12/\ell\). The rounding
tail is bounded by
\(\sqrt X\,\exp(24/\sqrt{1129})/Y\), below
\(2^{-446}\). This leaves the original factor
1.012 and the indicated floor valid.

Alternatively set \(z_j(e)\) to the binary
coordinates of \((x,x^3,x^5)\) where \(x\)
is the 23-bit tag interpreted in \(\mathbb F_{2^{23}}\).
Use all 23 random shifts as before. The 70 digits
at \(b=28\) take **245 bytes**. From \(R\bmod2\)
and the parities of the digit counts obtain power
sums \(s_0,s_1,s_3,s_5\) of the odd addresses.
Squaring gives \(s_2,s_4\). For at most three
distinct marks the matrix \((s_{i+j})_{0\le i,j<3}\)
is the product of a Vandermonde matrix with its
transpose. Its rank is the number \(v\) of marks,
and its leading \(v\)-square block is invertible.
Solve for the monic recurrence of degree \(v\)
on \(s_0,\ldots,s_{2v-1}\). Its roots are exactly
the addresses, including a possible zero root.
At most \(3\cdot2^{23}\) small-field Horner steps
suffice even with exhaustive root checks. The
nonlinear mask can require \(2^{23}\) short offsets.

The pointwise minorant for one through three
prime labels is
\[
 z-\binom z2+\binom z3-2\binom z4
       =z(4-z)(z^2-4z+7)/12 .
\]
Use the [independent four-row control](prime_cache_sums.md)
with every dependent quadruple charged by just
a triple upper bound. The uniform lower bound is
\[
 (1-2^{-25})(.8995+(1-3/n).8995^3/6)
 -(1+2^{-25})(.9^2/2+.9^4/12+
                            2\cdot10^{17}(1.08\cdot10^{-7})^3)
     >.5607 .
\]
The three-event transfer uses nine rectangles.
After the cap loss \(1/32\) and other losses
the floor exceeds .5274. At \(b=32\) the output
is 280 bytes and the floor exceeds .5567.

**Control for a single affine product.** Consider
any decoder observing only the parity and the XOR
of the odd addresses on the complete 23- or 24-bit
cube. It may use the whole displacement grid and
private randomness, but has no other anchor data.
This includes any linear transformation of the
parity and XOR. At \(z=2,3,4\) prime labels,
each XOR value permits at most one proposal. For
a successful proposal that label is present. Choose
another \(z-2\) addresses arbitrarily. The last is
forced by the XOR. There are at most
\(q^{z-1}/(z-1)!\) such supports, since the
other \(z-1\) can be freely permuted. At fixed
distinct shifts, the [one-dimensional sieve](prime_cube_joint.md)
over the anchor with the [singular product bound](prime_cache.md)
gives an upper price
\(z!\,4.0001^z(3/2)^{\binom z2}p_+^z\)
per support. At \(q=2^{24},\,qp_+<1.8\), the
three charges are respectively below .000010,
.000226 and .00731 by substituting
\(z\,4.0001^z(3/2)^{\binom z2}(qp_+)^z/q\).
They sum to less than .008 and decrease with
the grid size at fixed \(p_+\) when passing
from 24 bits to 23.

Upper bound the singleton indicator by the
degree-seven truncation \(ZJ_6(Z-1)\) and
\([Z\ge5]\) by \(\binom Z5\). At \(\nu=qp\)
the main upper is
\(\nu F_6(\nu)+\nu^5/120\). At \(q=2^{24}\)
use \(F_6(1.799)<.176\) and decrease through
1.8, giving less than .4743. At \(q=2^{23}\)
the bound is below .373. The degree-seven
term has absolute main value at most \(1.8^7/720\)
and the total absolute sum is below 11.1.
The preceding relative errors therefore cost
less than .006. Transfer only the singleton
and at-least-five events, by two and fifteen
rectangles. Adding the ordinary and sampling
allowances still leaves the total **below .49**.
This obstruction concerns XOR-only decoding.
It does not assume the higher integer digits
of the occurrence counts are independent of
prime locations.

## Proof, setup and budget

At each label use the [trace-three criterion](prime_cube_certificate.md)
with \(D'=\sigma,\ d'=d-t,\ \ell'=k-d'\).
The odd cofactor \(c_e=(N_e+1)/D'\) varies with
the anchor in steps \(2^{t+1}W\). It is uniform
on its coset modulo \(D'\), because
\(D'/2^{t+1}\mid K\). For the distance threshold
\(2^{2\ell'}\), the probability of rejection
at one tag is at most
\((2^{2\ell'+1}+2^{t+1})/D'\).
Even summed over \(2^{24}\) labels for \(t\le2464\)
this is below \(2^{-150000000}\). The order
argument uses the retained residue two at five.

Each of the primary and alternate signed paths
needs \(499800593+t\) squares and
\(667408381+2t\) linear operations, from
\(2(H-d'-1)+d'-2\) and \(3(H-d'-1)+d'-2\).
The added projected time at the slower price
is at most \(2t(.0066899224+.002)<43\) seconds.
For input formation the [old quotient](prime_project_postcost.md)
still recovers \(2W\sum e_i\Delta_i\). Add it
to \(2W(\lceil3X/(4m)\rceil+a)\), shift left
by \(t\), then add \(c_0+W(f_e-1)\) to obtain
the exact new \(c_e\). With at most 24 denominators,
\(P<2^{2472}\) fits 80 radix-\(2^{31}\) limbs.
Allow 5,407,000 columns of 80 multiply-adds
plus 30 carry, output and checking steps per
column, and fewer than 13 million short-product
steps including the new code term. A budget
of \(7\cdot10^8\) word steps per expansion
therefore suffices under the prior model. At
10 or 50 ns per step this allows 14 or 70
seconds for both expansions. The previous budget
already charged 12 or 60 seconds.

Using a conservative 100-second additional debit
from the [one-proof budget](prime_project_arms.md)
leaves **17,026,568–18,361,433 seconds** for
the moment, all setup overruns, checks and retries.
Charge the odd wheel, CRT with the new low residue,
all sampled denominators, compact mask remainders,
the \(W\) inverse modulo \(2^t\) and the dense
anchor product. In the 24-shift version the
accepted random data use \(166096854+24(103+92)\)
bits. The short scaled offsets divided by
\(\sigma\) have fewer than 1,517,000 bits each,
by \(u_i/(2^{d+1})<2WP\) and \(f_e<2^t\).
This bound covers all the dyadic-code schemes.
Neither the few mask factors nor the short
reply give a measured price for acquiring (2).
This is an analytic result with no production
tests or hardware runs.
