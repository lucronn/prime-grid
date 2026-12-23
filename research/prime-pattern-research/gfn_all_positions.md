# Including composite positions in the aggregate

## Protocol · December 21, 2026

The [separated binary mask](gfn_tag_rank.md#short-seed-with-low-rank-across-all-cuts)
restricts the hidden vector to prime positions. Include all
\(a=1+2^{24}k\) between the 44-bit screen and
\(X=\lfloor\sqrt N\rfloor\), counting one when a divides N.
Try unweighted modular sums. Charge one scalar per input
on the [same annual inventory](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof).
Seek a deterministic coefficient with fewer than 12,000
bits or a single random 64-bit output with total false
tag probability below .0001. Require both to accept every
prime. Compare with the [earlier factorization counts](gfn_divisor_marker.md#exact-tests-using-small-residues)
and the half-progression binary test.

A prime-researcher predicted a sufficient primorial endpoint
of 8,317 by bounding how many nontrivial factors can survive
in half the divisor count. Check that envelope with exact
integer powers and by the exact balanced integer product.
Test a fresh finite set of shorter generalized Fermat bases,
including multiple later divisors, and a deliberately false
tag at a small prime modulus. Compare with an early-exit
screen. The inputs have no role in choosing the endpoint.

The [previous finite binary proof](gfn_lambert_rank.md#a-finite-interval-after-all-known-zero-sections)
uses cancellation in complementary pairs. Test an
odd-characteristic recurrence by subtracting coefficient
sequences at two large prime multipliers in the same
wheel class. Require the proof to allow every dyadic
section of the target index and the full residue of
every progression prime through 44 bits. Require more
than \(2^{39999918}\) scalar states for a linear
constant recurrence along that full finite prefix.
Reject on any failed size inequality, periodic
identity or Hankel check. Test distinct strides,
moduli and wheels by direct enumeration at small scale.
Check loss of the identity on removing the common
congruence requirement. Assess only the representation
actually covered by the proof.

## Refinement before testing the stronger rank

The recorded census counts give a smaller wheel
than the initial Brun–Titchmarsh estimate. Aim for
rank above \(2^{52599900}\) using twenty multiplier
intervals with upper endpoints \(X/2^{26300000+6j}\),
j from zero to 19. Include 44-bit progression primes,
all odd primes through 5,000, 12,289 and, if needed,
the odd characteristic through 64 bits. Try both
the unweighted count and a weight nonzero everywhere
on the progression. For small finite controls choose
multipliers in a common residue with ratio greater
than four and check the exact difference against
direct divisor pairs through the smaller square
root and the predicted rational periodic sum.

For the independent label check take even bases 98
through 512 inclusive at fourth power, removing
every strike through 32. Enumerate all later
denominators one modulo eight through the square
root, including composites. Compare the first
nonzero indicator with the full count. Require
an example of a false positive modulo two and
verify the deterministic residue by direct
primality tests. This panel is disjoint from
the preceding fourth-power parity panel.

## The first panel missed a negative control

The 158 survivors contained 46 primes and 27 inputs
with at least two later divisors. There were 21 hits
at composite denominators. None of the 112 composites
passed modulo two. This failed the anticipated
false-positive check. The other arithmetic checks
passed. Keep that panel intact and construct a
separate edge case. Seek \(B^4+1=q^2r\) with q and r
distinct primes above 32. Try the first four eligible
primes 41, 73, 89 and 97 in that order. Lift each
of the four residues to its square by the derivative
and take the first even B above 512 in that class,
then up to fifteen more even representatives. Require
FLINT primality of r and an independently enumerated
count of two. The engineered case supplies no rate
information.

## One unweighted coefficient

On the [44-bit survivors](gfn_progression_holdout.md#holdout-results)
take \(A=2^{24}\), \(X=(16D)^{2^{22}}\) and
\(N=X^2+1\). Since every prime factor is one modulo
A, so is every divisor. N lies strictly between
consecutive squares. Thus the integer coefficient
\[
 C_X(N)=\sum_{\substack{2^{44}<a\le X\\a=1\bmod A}}[a\mid N]
       =\tau(N)/2-1
\]
is zero precisely at primes. The subtraction of one
removes the unit. Evaluating this sum requires neither
a primality predicate on a nor a random function on k.
The coefficient includes composite divisors. The
[earlier tests](gfn_divisor_marker.md#exact-tests-using-small-residues)
use multiple arities of ordered factorization. This
test needs one residue of an ordinary half-divisor count.

### A deterministic 11,843-bit residue

The prime-researcher suggested the following compression.
Let \(E=\lfloor333192839/44\rfloor=7572564\).
For exponents \(e_i\) of the distinct prime divisors,
\(\sum e_i\le E\). Take \(R=\prod_{p\le8317}p\)
over primes. If the count vanishes modulo R then
\(Y=\tau(N)/2\equiv1\bmod R\), in particular Y is
odd. Exactly one \(e_i+1\) is even and has a single
factor of two. Divide this one by two. The resulting
integers t have product Y and
\(\sum(t-1)\le E-1\). Every nonunit t is coprime
to R and therefore at least 8,329. At most 909
nonunits occur. Pad with ones and apply AM–GM:
\[
 Y\le \left(\frac{E-1+909}{909}\right)^{909}<R.
\]
The [integer check](gfn_all_positions.py) cross-multiplies
before exponentiation. It also bounds the product by
balancing the integer parts. That upper bound needs
11,840 bits, versus 11,843 for R. Therefore \(Y=1\),
proving primality if the coefficient is computed exactly.
The prior prime endpoint 8,311 gives 910 available
slots, an 11,851-bit balanced bound and an 11,830-bit
modulus. The envelope decreases as the next permitted
factor increases, whereas the modulus grows. This
proves minimality only for the given primorial envelope.
The output fits in 1,481 bytes.

### One random 64-bit prime

Alternatively draw one odd prime r uniformly below
\(2^{64}\) and reuse it on the entire list. An exact
draw can reject nonprime uniform odd words. A composite
has \(0<C_X(N)<2^{E-1}\), since \(e_i+1\le2^{e_i}\).
There are at most \(E-1\) prime divisors of the count.
For even x, the central binomial coefficient is at
least \(2^x/(x+1)\), and each prime contributes at most
x to its factorization since the difference of floors
at each prime power is at most one. Consequently the
odd-prime population at \(x=2^{64}\) is at least
\((2^{64}-65)/64-1\). The union bound on **any** false
tag across 3,271,642 rows is below .000085955. This
bound uses the fixed inventory before the draw and
allows perfectly dependent errors between rows.

Keep the [one-primary fees](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof)
including the shallow screen and independent confirmation.
All aggregation and any extra setup must fit within
8.052186 historical or 7.967424 slower T4 seconds per
input. With perfect coefficient evaluation within that
budget, nominal and stressed net success lower bounds
are .532747717 and .529169307 using R or .532661763
and .529083353 with the random prime. Only the conditional
occupancy and implementation assumptions give those
probabilities. Residue zero at a random modulus is
a filter. The retained candidate still receives the
full deterministic proof and independent replay.

## Finite rank in odd characteristic

Fix cutoff X while varying the argument m of \(C_X(m)\).
Take any dyadic stride \(A\mid s\mid X^2\) from the
original [section calculation](gfn_lambert_rank.md#target-coefficient).
Work on the full prefix
\[
   1\le m\le N,\qquad m\equiv N\bmod sW_0
\]
in increasing order, where \(W_0\) is the product of
the odd primes up to 5,000, 12,289 and all progression
primes through 44 bits without duplication. This fixes
the actual residues of the entire earlier sieve. Use any
prime characteristic up to 64 bits. Append the odd
characteristic to \(W_0\) if absent, forming W. Require
a unit residue at this extra prime separately. The
binary case takes \(W=W_0\). Write \(L=sW\).
The [40-bit census](gfn_shift_four.md#inventory-and-the-shared-calculation),
[41–42](gfn_progression.md#exact-eliminations) and
[43–44](gfn_progression_holdout.md#holdout-results)
give 4,882 + 4,693 + 9,127 + 17,728 + 35,141 = 71,571
progression primes. Using their individual bit bounds,
\[
 \log_2 W<3157899,\quad \log_2 L<87050000,\quad
 \omega(W)+1<2^{17}.
\]
Here \(s\le2^{83886080}\) by \(v_2(16D)\le10\).
The height gives \(X\ge2^{166096403}\).

### Two multipliers in one class

Put \(h=26300000\). For j from zero to 19 take
\(Y=X/2^{h+6j}\) and the primes in \((Y/16,Y]\).
Every Y exceeds or equals \(2^{139796289}\).
The central binomial bound at \(2\lfloor Y/2\rfloor\)
gives \(\pi(Y)>.69Y/\log Y\). Use
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
modulo two to get
\(\pi(Y/16)\le1+(Y/8)/\log(Y/32)\). Thus there
are more than \(.5Y/\log Y\) primes in each interval.
Every one is coprime to L. By the same inequality
each reduced class modulo L has at most
\(2Y/(\varphi(L)\log(Y/L))\) primes up to Y.
Each interval therefore occupies a fraction exceeding
\[
       \tfrac14(1-87050000/139796289)>1/16
\]
of the reduced classes. Two intervals share a class.
Choose primes \(p>4p'\) from these in the same class.
Set \(T=X/p'\). Then \(2^h\le T<2^{h+118}\).

Choose \(1\le n_0\le L\) with
\(pn_0\equiv p'n_0\equiv N\bmod sW_0\) and a
unit at any extra prime. For \(n=n_0+Lj<p'\),
all common contributions from divisors of n cancel in
\[
 C_X(p'n)-C_X(pn)=
 \sum_{\substack{X/p<b\le T,\ (b,W)=1\\
                  b=p^{-1}\bmod A}}[b\mid n].
\]
Indeed the new divisors are exactly \(p'b\) or
\(pb\) with \(b\mid n\), all above the shallow
cut. The two residue conditions on b agree. All n
in use are coprime to W, and \(pn<X^2\). With
a weight w on the original divisors, use coefficient
\(w(p'b)-[b\le X/p]w(pb)\) for all eligible b up
to T, taking the second term as zero above its cutoff.

### The required dimension

Each remaining b gives one periodic spike in j
since \((b,L)=1\). Its generating function is
\(z^c/(1-z^b)\) with \(0\le c<b\). The reduced
denominator degree D of their weighted sum satisfies
\(D\le\sum_{b\le T} b\le T^2\).
For each eligible \(b>T/2\), the primitive b-th roots
are simple and do not occur in any other denominator.
They contribute \(\varphi(b)\) to D whenever the upper
weight \(w(p'b)\) is nonzero. This holds for the
unweighted formula, including odd characteristic.
We need no assertion about poles shared by smaller b.

There are more than \(2^{h-26}\) b in the specified
class modulo A above \(T/2\) through T. In consecutive
wheel cycles of W terms each residue occurs once.
Complete cycles cover at least half the interval.
For any integer b, ordering its distinct prime factors
shows \(\varphi(b)/b\ge1/(\omega(b)+1)\) by telescoping.
Hence the wheel retains more than \(2^{-17}\) of the
complete cycles' terms. Each retained b contributes
more than \(2^{h-26}\) primitive roots, using
\(1+\log_2 b<2^{25}\). Therefore
\[
                   D>2^{2h-70}=2^{52599930}.
\]
For the first 2D terms, \(n\le2LD<2^{139650237}
<2^{139796285}\le p'\). The constructed sequence
really coincides with the indicated periodic sum on
the required finite rectangle.

A proper rational series of reduced denominator
degree D and nonzero constant denominator has an
invertible leading D by D Hankel matrix. A dependence
of its columns would give a nonzero combination of
the first D shifts vanishing on D consecutive terms.
The degree-D recurrence propagates that vanishing,
contradicting the reduced denominator. If the full
screened prefix has a representation \(u^\top M^jv\)
of dimension r, both arithmetic subsequences have
dimension at most r, using powers of the same transition
matrix. Their difference has dimension at most 2r.
Thus **\(r>2^{52599929}\)**. This applies to each
field component of a recurrence over the primorial
ring by reduction. It also applies to a nonvanishing
field weight at all eligible upper positions. The
unprojected exponent mask with nonzero z is one
example on the all-position domain.

This argument addresses exact constant recurrences
on the full section with fixed cutoff. The subprogressions
contain auxiliary integers. Single-index methods, nonlinear
representations, and computations only on actual GFN
inputs require separate tests.

## Results and reproduction

The [driver](gfn_all_positions.py) matched 2,260 direct
values and rational coefficients on 32 finite panels
with two dyadic strides per progression, moduli three
and five, and constant or varying nonzero weights.
The Hankel ranks 17 through 55 equaled the reduced
degrees. Changing the multiplier to minus one modulo
the period lost its required contribution at the
first term. Independent review of the smaller
\(h=20000000\) construction checked 60 differences
and the two-multiplier argument. The stronger exponent
uses the recorded census in the displayed inequalities.

The separate repeated-prime control gave
\(16034^4+1=41^2\cdot39318759150977\).
The two small divisors 41 and 1,681 made the binary
test pass. Both new criteria with the deterministic
primorial or any odd prime reject this control.
The original 158-row computation required 2,113,598
position checks for the full count, versus 716,382
on stopping at the first hit. The physical sum spans
roughly \(X/A\) positions before further pruning. No
fast evaluation or change to the [campaign estimate](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
follows from reducing the output.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_all_positions.py
~~~

Final low-priority M4 run 1.36 CPU / 1.38 wall
seconds. Including the original missing-control run,
2.82 CPU / 2.99 wall, peak 73,105,408 bytes. Independent
checks .10 CPU / .15 wall, peak 17,121,280 bytes.
No accelerator or cloud use.
