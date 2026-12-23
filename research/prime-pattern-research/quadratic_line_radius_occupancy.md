# Inverting one low coordinate across many multipliers

## Protocol · 2026-12-18

At the balanced split of the [determinant lift](quadratic_line_radius_midpoint.md)
let \(h=K^{4/3},\ c=h/K\). Reveal the residue of
\(u\) modulo \(4c^2\). Test whether all possible
multipliers for one odd prefix \(b=y\bmod h\) and
slope \(t\) can be found in a short list before
seeing the other 26,927,249 random bits.

* Derive one determinant \(R\) and one progression
  for a scaled dot product \(S\). Recover that progression
  constructively from the low lattice, including directions
  with nonunit coordinate gcd. Use the radius interval
  **before** checking the quadratic equation. Predict at
  most two values of \(S\) outside a fraction \(2^{-17}\)
  of prefixes, and at most a constant times \(h\)
  visits in aggregate per slope. Show a failure with
  only \(u\bmod 2c^2\).
* For every prefix, including one deliberately chosen
  after seeing the residue, use an imaginary quadratic
  norm to bound the number of distinct multipliers
  giving a point. Combine a geometric estimate with
  a finite divisor bound, targeting \(2^{10220000}\)
  possible multipliers per prefix and slope. Include
  an adaptive sequence of prefix queries where a miss
  returns the empty set. Try granting every slope at
  each query, all upper-word carries, and a further
  selection of the remaining seed bits. Charge any
  final guess even if all requested sets are empty.
* At \(k=3,6,9\) test powers with integral
  \(K^{4/3}\). For every odd \(u\) giving a positive
  label at each \(t=1,3,5,7\) and \(L=1,7\),
  compare the inverted lists against independent
  positive ideal counts. To limit work at \(k=9\)
  use \(u\bmod 4c^2=1,3,5,7\) there. Include the
  full admissible interval and its upper half, and
  check counts, signs, exact squares and point sets.
  Compare the maximum after filtering with all prefixes,
  retaining the costs of constructing empty ones.
  Use exponent arithmetic for the target, tiny local
  controls, one low-priority CPU thread and no new
  predictive labels, GPU, cloud or target powers.

### Refinement before replay

A prime-researcher proposed reducing the ideal count
by the common congruence on the scaled dot product.
Test the gcd of two ideals after removing their
common part with the modulus. Use the index of an
integer lattice in the maximal order as an independent
check. Include planted pairs with imprimitive gcd
and an example showing why that removal matters.
Target \(2^{4620000}\) possible multipliers for one
prefix and slope, uniformly in the chosen prefix.

## An inverse list before the last 26,927,249 seed bits

Here \(K=2^{83048208},\ X=2K^2,\ A=X-1,\ h=K^{4/3}\)
and \(c=h/K\), so \(X=2hc^2\).
For each \(b\) odd in \([1,h)\) take
\(a=1\bmod4\) in \([0,8h)\) with
\(a^2+8b^2=A^2-X\bmod16h\). Use the
[signed lift](quadratic_line_radius_midpoint.md)
\(x=a+8hH,\ y=b+hJ\). For a positive odd slope
\(t<2^{14}\) set
\[
 N_t=A^2-X(Ltu)^2,\quad
 H_0=a^{-1}(N_t-a^2-8b^2)/(16h)\bmod h,\quad
 s=-(b+h/2)a^{-1}\bmod h .
\]
The inverse is taken after the exact division.
Then \(H=H_0+sJ\bmod h\). Take the short
lattice vector \((p,q)\) supplied by consecutive
Euclidean rows, with \(0<p\le\sqrt h,\ 0<|q|\le\sqrt h\)
and \(p=sq\bmod h\). Define
\[
 F=8p^2+q^2,\qquad R=8py-qx,\qquad S=2(px+qy)/h .
\]
We have \(pa+qb=-qh/2\bmod h\), so \(S\) is
integral with \(S=q\bmod2\). The determinant satisfies
\[
 R=8pb-qa-8hqH_0\bmod8h^2,\qquad
                -X\sqrt h<R<3X\sqrt h .
\]
This fixes exactly one integer by the endpoint
argument in the determinant study.

The entire affine system depends on \(u^2\bmod8c^2\).
Revealing **\(u\bmod4c^2\)** suffices since odd
integers congruent there have sum divisible by two.
In contrast, adding \(2c^2\) changes \(u^2\) by
exactly \(4c^2\) times an odd integer at this height.
Then \(H_0\) changes by \(h/2\bmod h\), which
changes the determinant class when \(q\) is odd.
For \(u=u_0+2i\) the sufficient revelation takes
\(2\log_2 c+1=55365473\) bits of \(i\), leaving
exactly \(2^{26927249}\) equally likely draws.

### Computing the progression

Put \(R_0=8pb-qa-8hqH_0,\ d=(R-R_0)/(8h^2)\)
and \(f=(p-sq)/h\). With \(H=H_0+sJ+hW\)
the required equation is
\[
                         fJ-qW=d .
\]
Primitivity of the vector in the lattice with
basis \((h,0),(s,1)\) means \(\gcd(f,q)=1\),
even if \(\gcd(p,q)>1\). Take any solution by
modular inversion. All others add multiples of
\((p,q)\) to \((H,J)\), hence multiples of
\(2F\) to \(S\). This gives one computable
progression \(S=S_0\bmod2F\), including its sign.
The exact norm becomes
\[
    c^2S^2+F(Ltu)^2=M,\qquad
    M=(FA^2-R^2)/X < FX .
\]
Indeed \(FN_t=R^2+8(px+qy)^2\). The same identity
applied to a lifted point proves integrality of
\(M\), since \(X\mid2h^2\) and the norm agrees
modulo \(16h^2\). Drop \(M\le0\).

For the first and last possible multipliers \(u_-,u_+\)
visit the progression only where
\[
         M-F(Ltu_+)^2\le c^2S^2\le M-F(Ltu_-)^2 .
\]
Use both signed intervals with zero once. For each
entry check \((M-c^2S^2)/(F L^2t^2)\) for an exact
integer square, recover its positive root, and check
its residue and interval. The recovered point is
\[
        x=(4phS-qR)/F,\qquad y=(qhS/2+pR)/F .
\]
Enforce \(y>0\) and use \(|x|\). Conversely every
target point yields its own \(R,S\), so this is
an exact inverse for the entire residue class.

### Counting the visits

By the [carry estimate](quadratic_line_radius_reciprocal.md),
\((Lu_+)^2-(Lu_-)^2<B\,139/2^{28}<B/2^{20}\)
where \(B=X/2^{28}\). As \(t^2<2^{28}\),
the squared-\(S\) interval has width less than
\(2^{-19}hF\). The length on either sign is at
most the square root of this width. With spacing
\(2F\) there are at most two visits altogether for
\(F\ge h/2^{20}\).

At most \(4T\) prefixes have \(F\le T\) for
\(T<h\), by the [short direction count](quadratic_line_radius_midpoint.md)
with both coordinates bounded by \(\sqrt T\).
The exceptional fraction for the two-visit result
is at most \(8/2^{20}=2^{-17}\).
For any \(F\) the visit count is bounded by
\(2+2^{-9}\sqrt{h/F}\). Summing the latter square
root costs at most \(h/2+4h\) by integrating its
tail count \(4h/z^2\) for \(z\ge1\).
The total is therefore below \(1.009h\) visits
per slope across all multipliers with this residue.
There are still \(h/2=2^{110730943}\) lattice
constructions per residue even if every list is
empty. The remaining bounds address the option
of choosing only a few prefixes.

## Uniform bound including the most skew directions

A prime-researcher proposed the following stronger
count using ideal gcds. In the maximal order of
\(\mathbb Q(\sqrt{-F})\) write
\[
     z_i=cS_i+Ltu_i\sqrt{-F},\qquad
     \mathfrak h=(2c\sqrt{-F}),\qquad Q=4c^2 F .
\]
Each \(z_i\) has norm \(M\). Differences of their real
parts are multiples of \(2cF\) and differences of
the imaginary coefficients are multiples of \(4c^2\).
Thus they lie in one coset of \(\mathfrak h\).
The ideal \(\mathfrak a=\gcd((z_i),\mathfrak h)\)
is common to them all. Put
\(\mathfrak i_i=(z_i)/\mathfrak a\), of common
norm \(m=M/N\mathfrak a\).

For different points \((S_i,u_i)\) the nonzero
difference \(z_i-z_j\) is in the intersection of
\(\mathfrak h\) and \(\gcd((z_i),(z_j))\).
Their gcd equals \(\mathfrak a\), so the intersection
has norm \(Q N\gcd(\mathfrak i_i,\mathfrak i_j)\)
by prime-ideal valuations. Consequently
\[
 N\gcd(\mathfrak i_i,\mathfrak i_j)
      \le |z_i-z_j|^2/Q\le4M/Q<X/c^2=2h .
\]
This includes ramified primes and arbitrary imprimitive
points. Using the gcd before division by
\(\mathfrak a\) can violate the inequality.

An ideal of norm \(m\) has at most \(e+1\) local
choices at \(p^e\parallel m\), by distributing
the exponent over the two primes when split.
If \(m\le2h\) there are at most \(\tau(m)\) ideals,
with at most six generators of each principal ideal
after restoring \(\mathfrak a\). Otherwise take
prime-power components of \(m\) in any order until
the product first exceeds \(2h\). Agreement on
these components would contradict the gcd bound.
The product \(v\) before the last step is at most
\(2h\), and the last exponent plus one is below
\(2^{29}\) since \(m<FX\le9hX\). This gives a
uniform bound of
\[
     6\cdot2^{29}\max_{v\le2h}\tau(v)
                  < 2^{4620000}
\]
points per prefix and slope. The argument requires
no factoring in the inverse algorithm.

### Explicit divisor estimate

Use \(P=2^{26}\) and \(P_j=(1+1/j)^{26}\).
Expanding \(\log_2(e+1)\) as a sum of successive
increments and dropping negative terms gives
\[
 \log_2\tau(v)\le\frac{\log_2 v}{26}
       +\sum_{j\ge1}\sum_{p\le P_j}\frac{\log(P_j/p)}{\log P}.
\]
For \(j\ge38\) the terms vanish since
\((39/38)^{26}<2\). For \(j\ge2\) bound
\(\sum_{p\le y}\log(y/p)=\int_2^y\pi(t)dt/t\le y\).
The total contribution is at most
\(((3/2)^{26}+36(4/3)^{26})/\log P<6000\).

The \(j=1\) term equals
\(\int_2^P\theta(t)dt/(t\log^2t)\) by partial
summation. The [central binomial bound](quadratic_line_radius_symmetry.md)
gives \(\theta(t)\le2t\log2\).
For \(T=2^{10}\), integrate \(1/\log^2t\)
through \(T\) crudely, then differentiate
\(t/\log^2t\) and \(t/\log^3t\) to get a bound of
\[
 2\log2\left(\frac T{\log^22}
     +\frac P{\log^2P}
       \left[1+\frac{2}{\log P(1-3/\log T)}\right]\right)
       <350000 .
\]
Here \(\log^22\) denotes \((\log 2)^2\).
Since \(\log_2 v\le110730945\), even adding
32 bits for the last component and generators
gives less than 4,620,000. The tighter arithmetic
in the replay gives 4,609,998.082 as an upper bound.

### A stronger bound when the reduced norm is large

Let \(a_0=\log_2(2h)\) and \(b_0=\log_2 m\).
For \(r\ge2\) different points the distance of
two ideal allocations is
\(\log_2(m/N\gcd(\mathfrak i_i,\mathfrak i_j))>b_0-a_0\).
At a split prime of exponent \(e\), this is the
absolute difference of the two first-prime exponents
times \(\log_2 p\). Inert and ramified contributions
are zero. For each of the \(e\) binary threshold
cuts through the allocations, at most
\(\lfloor r^2/4\rfloor\) pairs differ. Hence
\[
       \binom r2(b_0-a_0)<\lfloor r^2/4\rfloor b_0 .
\]
For \(m\ge2(2h)^2\), this implies
\(r<2+2a_0/(b_0-2a_0)<2^{28}\).
The smaller reduced norms require the uniform
bound above.

## Adaptive occupancy queries

Grant the low residue of every multiplier, the
entire [carry vector](quadratic_line_radius_reciprocal.md)
for each batch and arbitrary independent preprocessing.
A query names a batch and a prefix. Return all its
points for the actual multiplier at all 8,192 slopes,
or the empty set. A prefix may depend on all previous
observations. Grant success immediately on any nonempty
response, even if its eventual parity vanishes.

Simulate the empty path. Fix the other batches, the
selected batch's low residue and all independent
coins. For that batch the carry vector partitions the
\(2^{26927249}\) possible draws into fewer than
\(2^{19}\) intervals. In each interval the whole
empty path is fixed. If there are at most \(T\)
queries, the first true hit must be among the
simulated queries, each covering at most
\(2^{13+4620000}\) multipliers. Summing over the
\(2^{10}\) possible batches gives
\[
                \Pr(\text{any hit}) < T\,2^{-22307207}.
\]
A further \(b\) bits of arbitrary observations
per sliced batch can multiply the hit bound by
\(2^b\) if the empty path has at most that many
extra transcripts. To price a fallback prime guess
the geometry of the extra observations also matters.

With just the residue and carries, the
[progression selector](quadratic_line_radius_reciprocal.md)
at level \(2^{13463560}\) gives probability below
.00000332 for one fallback guess. Apply it to
the simulated empty path regardless of actual
hits. The step is dyadic, and the endpoint cost
is at most
\(2^{10+19+2(13463560)-26927249}(1+13463560\log2)^2\).
Consequently even \(2^{22307200}\) such adaptive
queries give success below .007816. This is a
bound for decisions made from the specified data.
An evaluator acting directly on all bits of \(u\),
or querying a large set of prefixes in one operation,
requires a separate analysis.

## Replay and cost

Run [the code](quadratic_line_radius_occupancy.py)
in the [one-thread environment](quadratic_line_supply.md).
Across 132 intervals including 21 with multiple
multipliers, the inverse recovered all 136 points
on 157 label visits. Of 84,696 lists, 84,560 were
empty. There were 4,389 dot-product visits with a
maximum of 14 on one list. The enlarged toy intervals
can be much wider than the target relative interval.
The checks rejected 110 wrong signs and 60 wrong
residues, exercised 28,360 nonunit directions and
found 56,336 failures of the shorter residue.

The 64 planted pairs use \(F=9,\ c=2,\ Lt=1\),
multipliers \(u,u+16\) and
\(S_1=2(u+8)+9,\ S_2=2(u+8)-9\). For the squarefree
part \(d\) of \(F\) the order has basis
\(1,\sqrt{-d}\), since \(d=1\bmod8\) by the equal
two-adic valuations of \(p,q\). The gcd index is the
gcd of two-row minors of the generators and their
multiples by \(\sqrt{-d}\). All 64 divisibilities
passed. All 22 imprimitive cases failed without
removing the common part.

The initial M4 pass used .80 CPU seconds and failed
the fallback ceiling because of an excessive endpoint
term. Reducing the sieve exponent by 20 gave the
quoted bound. The final replay used .90 CPU seconds,
1.02 wall seconds and 60,194,816 bytes peak RSS.
The work used no fresh predictive holdout or target
powers. One streamed bit per lattice construction
already costs over \(2^{110730876}\) years at 320 GB/s.
The [budget](quadratic_line_radius.md) allows
17,950–20,120 seconds per batch including acquisition
and recovery after reserve, generation, proof and
replay. The inverse list changes which data can be
shared. It supplies no affordable way to find the
occupied prefixes.
