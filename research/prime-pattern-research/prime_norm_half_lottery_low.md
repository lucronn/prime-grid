# Weighted low-bit contraction and sparse high coefficients

## Protocol · 2026-12-20

Work with the [two weighted unaries](prime_norm_half_lottery_cut.md)
and normalized dyadic cycle \(G=2^{332192808}\).
Sum the complementary Hasse terms on **any initial
segment** of the first \(d-4\) low bits. Permit
all cancellations between the two factors, an
arbitrary monomial split, and an arbitrary nonzero
scalar direction of the 69-bit answer. Ask whether
a sparse list of the resulting single high polynomial
can fit the 16,184,124–17,707,258 second allowance.
This is a test on the product after contraction.
Recording either separate unary is already too costly.

* Test a direct pairing of raw low residues and an
  independent Hasse contraction. Determine whether
  the grouped weight of **every** contributing pair
  at an arbitrary sum can take at most two values.
  Try to replace the high product by two binary
  unweighted parity arrays plus one short interval
  test per representation. Verify carries at the
  phase jump and count what happens when the jump
  is ignored. For the actual core the two-level
  [phase identity](prime_norm_half_lottery_cut.md)
  must be recovered.
* For a quantitative obstruction take the joint high
  coefficient array in the ordinary cyclic monomial
  basis after a low contraction. Apply six successive
  additions of a copy shifted by distinct powers of
  two, before extracting any single coefficient.
  This is a cyclic shift sum, so include all carries.
  Predict that each Taylor monomial covers a fraction
  at most \(.19^{-6}/\binom n6\) of the array
  after averaging over the six positions at depth
  \(n\). Check via a generating function with
  nonnegative real coefficients. Compare a bitwise
  xor translation and an estimate ignoring borrows.
* For a lower bound on the actual high array after
  each shift sum, use a label at a prime in the top
  quarter of the first cycle. Require its only
  representation to survive the chosen 69-bit
  scalar. Exclude all competing norm occurrences
  by a sieve at inert primes **conditional on the
  first prime**. Use Dirichlet GRH and the same
  endpoint bound as the sampler. Try \(2^{64}<p
  \le2^{12000000}\), sieve level \(2^{20000000}\)
  and at most 191 nonzero offsets. Predict success
  above \(2^{-34}\) per index, and over \(2^{108}\)
  surviving Taylor terms below the required cutoff.
  Charge the exceptional slopes with a long phase
  period, without assuming any independence of norm
  hits. Check all constants with directed arithmetic.
* Test on \(g=16384,32768,\ F=2800,\ R=4\) with
  the cubic phase of order seven, its missing residue
  two and the first three origins \(1\bmod4\)
  protected by five. Use every admissible low cut,
  shifts \(0,1,-1,11\) on the first factor, and
  every nonzero output direction. At two uniform
  sets of six bit positions check the cyclic and
  Taylor calculations against each other. Include
  both signs of a parameter, earlier and later
  powers of the cycle, and direct positive counts.
  Check the average support inequality through
  twelve bits for every deficit. Compare the prime
  conditioning and squared sieve weight by exact
  enumeration of short CRT periods. Require a case
  where forbidding a divisor even at its square
  would incorrectly remove an actual representation.
  No target-size powers, empirical prime extrapolation,
  training, cloud or accelerator use.

### Further tests before the replay

To remove the unused tail at a cut of \(m\) bits,
choose all six places **above** the entire free
block. This leaves the same number of choices
at every cut. Use all six lowest such positions
and all six highest as the two toy patterns.
Also test the rank of the actual complementary
products as the shift split varies. Predict a
lower bound equal to the number of nonzero terms
through the cutoff of the reflected high array
with a translated origin. Expand the generating
polynomial in the complementary index about one
and use a triangular minor for the split parameter.
Require exact agreement with direct enumeration
on small arrays, including a case with strict
rank increase over this lower bound. Also check
whether a large rank forces a large minimum row
weight on unrestricted binary inputs. Do not
infer a single-split lower bound from a rank
on a family of splits.

The smaller toy gap at step 2,800 admits
\(e_{R-1}\ge g/2\) and a possible third spill.
Retain it to test out-of-range aliases, charging
every extra contribution. At 16,384 also use
step 1,400 for an eligible gap. Require
\(2I<3g\) on both protected panels. Keep the
third-spill comparison out of the physical
proof. Check the low identities on every panel.

A prime-researcher audit tightened the density
test to \(2^{-32}\) using the entire reduced
progression and \(\log X<231000000\). Try for
\(2^{110}\) high terms after removing the tail.
For the split-rank control use every four-place
binary input at every target, plus the initial
eight high coefficients of the actual low
contractions on the protected toy grids.
On the last test compare all binary directions
and the reflected profile, using only a truncated
target. This lets the independent calculation
enumerate all splits cheaply.

The first run stopped on the square-divisor toy
control \(25\cdot31=7\bmod96\), outside the
positive-count helper's supported residue. Use
\(25\cdot151=4\cdot5^2+3\cdot35^2=31\bmod96\)
and keep the stopped trial in the total.

### Sharpening after the six-shift panel

An independent prime-researcher suggested lowering
the inert sieve endpoint to \(2^{32}\) and using
seven differences. Take the first and last seven
available high places in addition to the six-place
panels. Predict a conditional per-offset loss below
\(1/405\), at most 382 offsets, and more than
\(2^{130}\) terms by retaining the exact rational
fraction of isolated prime positions. Redo the
borrow test with both weights. Check xor in place
of ordinary translation explicitly. In the full
field version use the single representation of a
prime with no phase-size restriction. In the
scalar version test the two simultaneous phase
values by exact enumeration in the cubic field,
including prime powers in the phase. Compare the
character estimate for every cyclic shift on a
smaller three-field example.

The follow-up stopped because degree seven
is absent from the shared field fixture. Check
the full orbit modulo \(x^7+x+1\) directly with
the repository's polynomial monomial routine,
then run the same rotation test. Keep the
field fixture local to this calculation.

## Result

After summing **all** complementary low indices,
each raw high position needs at most six parity
counts. The weights on a fixed integer diagonal
take only two values. Under Dirichlet GRH the
single resulting polynomial still has **more than
\(2^{130}\) nonzero Taylor coefficients through
the requested order**, even after translating or
reflecting its cyclic indices. The same lower bound
holds for the rank of the complementary products
as the high split varies. These estimates concern
explicit lists or a family of splits. A single
chosen split and a direct coefficient query remain
open.

### Joint low contraction

Use the [normalized unaries](prime_norm_half_lottery_cut.md),
writing \(a=u(3u-1)/2,\ b_t=8t^2+3t\) with signed
parameters, \(E=(e_0-1)/4,\ B=2^{d-4},\ R=2^{22}\),
\(G=g/4=2^{2k-32},\ S=96G,\ X=2^{2k},\ k=166096420\).
Both inputs end at
\(I'=E+(R-1)F/4+G<1.334G\).
Take the odd inverse \(c\) of \(F/(4B)\) modulo
\(G/B\), with any lift, and shifts summing to \(w-cE\)
where \(w=G-1-(R-1)B\). Use the original weights
\(T^{h(4a)},T^{-h(4(E-b_t))}\) before reducing
the exponents.

Let \(M=2^m\mid B,\ L=G/M=2^n\) and put
\[
 l=\lfloor w/M\rfloor=L-1-(R-1)B/M,\qquad
 y=1+z,\quad Y=y^M=1+Z,\quad Z=z^M .
\]
Work modulo \(z^G\), so \(Y^L=1\). For the two
shifted raw exponents the sum of their residues
modulo \(M\) is at most \(2M-2\). To contribute
at degrees \(M-1+iM\) it must be exactly \(M-1\)
by Lucas. There is no carry into the high sum.
This also follows by summing the complementary
low Pascal products by Vandermonde. Add the
high exponents modulo \(L\) on just these pairs,
retaining their weights. Call the result
\(K(Y)=\sum_{x<L}\alpha_xY^x\). Then the full
product at degree \(M-1+iM\) equals \([Z^i]K(1+Z)\)
for every \(0\le i<L\).

At index \(x\) there is one \(0\le V<G\) with
\[
 c(V-E)+w=M-1+Mx\bmod G .
\]
It satisfies \(V=E\bmod M\). The pairs there have
\(a+b_t=V+jG\) for \(j=0,1,2\). The label
\(N=96V+31\) runs through a fixed reduced class
modulo \(96M\) as \(x\) runs through the cycle.
A displacement in \(x\) corresponds to a fixed
displacement modulo \(S\) in the label. This
property survives every \(x\mapsto h_0\pm x\).

### Two phases per diagonal

Use \(P=2^{23}-1=47\cdot178481\), its primary part
\(C\) in \(F\) (all powers of both primes),
\(\lambda=2(F/C)^{-1}\bmod P\) and
\(u_x=(x-3)g^{-1}\bmod C\) in the least
nonnegative representatives. Set
\[
 \delta=4(V-E),\quad s=\delta g^{-1}\bmod C,\quad
 \phi=s+\lambda(\delta-gs)/C,\quad J_*=\lambda g-C .
\]
Here \(v=u_{4a}\ge1\) by the [missing residue](prime_norm_half_lottery_cut.md).
Because \(s+j\le C+1\), the other residue is exactly
\(v-s-j+C[v<s+j]\). Subtracting the two phases
gives the pair weight
\[
             T^{\phi+j+J_*[v<s+j]} .
\]
Thus for each \(j\) add \(T^{\phi+j}\) times
the parity of all pairs plus \(T^{\phi+j}(1+T^{J_*})\)
times the parity below the threshold. Use the
actual clips in both counts. On the core \(s=0\)
since \(C\mid F\), and the threshold never fires
at \(j=0,1\). The [eleven guard](prime_norm_half_lottery_guard.md)
removes \(j=2\) there. This recovers the original
moments. At other positions discarding the threshold
can change the answer.

### A support test allowing borrows

Apply the following argument to the register,
one of its three fields or a binary projection.
For \(r=6,7\), choose \(r\) distinct places
from \(\log_2(B/M)+22\) through \(n-1\).
There are at least 214,000,000 places, using
\(d<k-48000000\) from the [wheel bound](quadratic_line_radius_strip_grh.md).
For \(q\) the sum of the chosen powers of two,
multiply by
\[
                  Z^q=\prod_{i\ {\rm chosen}}(1+Y^{2^i}).
\]
This adds \(2^r\) ordinary cyclic translates.
All Taylor terms above \(l\) die since \(q\ge RB/M\).
For a term \(Z^h\) put \(v=L-1-h\). The density
of its surviving raw support is zero if \(q>v\),
and \(2^{-\operatorname{wt}(v-q)}\) otherwise
by Lucas, where \(\operatorname{wt}\) counts ones.

For a bound over *all* choices, define
\[
 F_v(t)=\sum_{j=0}^v 2^{-\operatorname{wt}(v-j)}
                   t^{\operatorname{wt}(j)} .
\]
Splitting even and odd \(j\) gives \(F_{-1}=0,\ F_0=1\)
and
\[
 F_{2v}=F_v+(t/2)F_{v-1},\qquad
 F_{2v+1}=(1/2+t)F_v .
\]
For \(v=2^a(2u+1)\), expand the first term repeatedly
to obtain
\[
 F_v=(1/2+t)F_u+(t/2)F_{2u}\sum_{j<a}(1/2+t)^j .
\]
Induction gives \(F_v(.19)\le1\), since
\(.69+.19/(2\cdot.31)<1\). Thus one Taylor
term covers at most \(.19^{-r}/\binom{214000000}r\)
of the raw array on average. Cancellation only
decreases coverage. A density lower bound \(b\)
on every translated sum therefore forces at least
\[
                  b\cdot .19^r\binom{214000000}r            \tag{1}
\]
nonzero Taylor coefficients through \(l\).

### Isolating one raw term

Take a prime \(N=96V+31\) in \([3S/4,S)\) in
the class above. It has exactly one positive norm
representation by the [ideal count](quadratic_line_radius_strip_riesel.md).
Choose the unique signs \(x=6u-1,\ y=16t+3\)
in \(4x^2+3y^2=N\), using \(3\nmid x\) and
\(y^2=9\bmod32\). Both degrees lie in the clip.
Its weight is nonzero in every field on every slope.

For an arbitrary nonzero binary functional \(\ell_0\)
of the full register require **both** possible
weights at \(j=0\) to project to one. Use \(PC\le2^{160}\),
whose exceptional probability is [below \(2^{-66}\)](prime_norm_half_lottery_cut.md).
In each reduced label class modulo \(C\), the \(P\)
lifts to \(PC\) are units. Within the progression
modulo \(96M\), increments \(MC\) in \(V\) keep
\(s\) fixed and change \(\phi\) by \(4M\lambda\),
a unit modulo \(P\). Thus all phases occur equally
among the lifts. Both \(J_*\) and the exponents
\(1,3,5\) are units modulo \(P\), so \(1+T^{J_*}\)
is a unit in the product of the fields. The two
functionals on \(T^i\) and their sum are nonzero.
Expanding their joint one indicator and using
the [character bound](prime_norm_half_lottery_cover.md)
on the three sums, including zero where the indicator
vanishes, gives good fraction at least
\[
                  \frac{2^{23}-3\cdot8192}{4P}>.24 .
\]
For the full register or a field alone omit the
phase modulus and take fraction one.

The other translates can only contribute at labels
\(N+t\) in \([0,2.67S)\). For each nonzero
translate the displacement is fixed modulo \(S\).
The interval for possible \(t\) has length at most
\(2.92S\), giving at most three nonzero values.
The base translate itself allows just \(+S\)
besides the chosen prime. There are at most
\(3(2^7-1)+1=382\) offsets for seven differences
and at most 191 for six. All satisfy \(0<|t|<3S<X\).
Exclude every represented competing label, even
if it would cancel or miss the clip.

### Inert prime sieve conditional on the base prime

Assume Dirichlet GRH. Fix any one reduced base
class modulo \(96MPC\) as above, or \(96M\)
without a phase restriction. Its modulus is at
most \(2^{d+163}\). The [explicit progression estimate](quadratic_line_radius_strip_grh.md)
on \([3S/4,S)\) has main term at least
\(2^{2k-28-(k-48000000+163)-28}\), since
\(\log X<231000000<2^{28}\). The two endpoint
errors together are below \(2^{k+30}\) even
after adjoining a coprime modulus \(D\le2^{40000000}\).
Divide the refined count by the base count.
The conditional probability of any specified unit
class modulo \(D\) differs from \(1/\varphi(D)\)
by less than \(2^{-47000000}\) in absolute value.

For a fixed offset use all \(p=2\bmod3\) prime
in \(A<p\le Y_0=2^{12000000}\) with \(p\nmid t\).
Take \(A=2^{32}\) for seven differences, \(2^{64}\)
for six. These primes avoid the base modulus.
A represented \(N+t\) either avoids all such
primes or is divisible by some \(p^2\), since
each is inert. The square charge is at most
\(\sum_{p>A}1/(p(p-1))+Y_0 2^{-47000000}\),
below \(2^{-30}\) or \(2^{-60}\) respectively.
This also covers zero.

On reduced residues put
\[
 h_p=\frac{1-(p-1)[p\mid N+t]}{p-2},\qquad
 U=\sum_{d_1\le Q}\prod_{p\mid d_1}h_p,\qquad
 G_Q=\sum_{d_1\le Q}\prod_{p\mid d_1}\frac1{p-2},
 \quad Q=2^{20000000}.
\]
Use squarefree products of the allowed primes
including one. Under uniform units each \(h_p\)
has mean zero, mean square \(1/(p-2)\), absolute
sum two and maximum absolute value one. On
avoidance \(U=G_Q\). Orthogonality gives mean
square \(G_Q\) under uniform CRT sampling.
For the conditional prime distribution, expand
the square. Each ordered pair needs modulus at
most \(Q^2\), with at most \(40000000/\log_2 A\)
prime factors. The discrepancy in the entire
expectation is at most
\(Q^2 2^{40000000/\log_2 A}2^{-47000000}<2^{-128}\)
by the absolute sums. The avoidance probability
is at most \((G_Q+2^{-128})/G_Q^2\).

To bound \(G_Q\), the full product with factors
\(1+1/(p-2)\) normalizes to independent inclusions
of probability \(1/(p-1)\). Its logarithm is
at least \(\sum 1/p\). The same explicit estimate
at modulus three gives
\(\left|\pi(y;3,2)-\operatorname{Li}(y)/2\right|
\le4\sqrt y\log y\) for \(y\ge A\).
Partial summation against \(1/y\) gives a lower
bound of \(\tfrac12\log(\log Y_0/\log A)-.01\)
for the harmonic sum. Indeed, the two endpoints,
integral and omitted prime divisors cost at most
\[
  4(3\log A+4)/\sqrt A+2k/(A\log_2 A)<.006873 .
\]
Against \((\log y)/y\) the endpoint and integral
errors are at most \(4(3\log^2 A+8\log A+16)/\sqrt A\).
Adding \(\sum_{m>A}\log m/(m(m-1))\), bounded by
\(2(\log A+1)/A\), gives
\(E\log d_1\le\tfrac12\log Y_0+1<.31\log Q\).
Markov retains at least .69 of the full product,
so
\[
 G_Q\ge .69\cdot.99\sqrt{12000000/\log_2 A}>
 \begin{cases}410&A=2^{32},\\290&A=2^{64}.\end{cases}
\]
Including the square charge, the per-offset
risk is below \(1/405\) or \(1/285\).

Finally \(\varphi(96M)=32M\), so the progression
main term divided by \(L\) is at least
\(3/(4\cdot231000000)\) before the phase cut.
Sum the good unit classes and take a union bound
on all competitors. The seven-difference density
is at least
\[
 b=\frac{3\cdot.24}{4\cdot231000000}
     (1-382/405)(1-2^{-128})>4.42520\cdot10^{-11}.
\]
Formula (1) exceeds \(1.18515\cdot2^{130}\).
For six differences use \(191/285\) instead,
obtaining \(b>2^{-32}\) and over \(1.12567\cdot2^{110}\)
terms. The argument holds for every nonzero
binary projection on the same short-period event,
without any union charge or independence hypothesis
on the norm counts.

### Rank across the shift splits

Write the joint contraction as
\(\sum_r A_r(Z)B_{M-1-r}(Z)=K(1+Z)\) modulo \(Z^L\).
Use either raw low remainders or complementary
low Pascal channels. Change the shifts by
\(+Ms,-Ms\) respectively for \(0\le s\le l\).
Let \(D_s(x)\) list the projected products, so
its coefficient at \(p\) sums over low channels
at high indices \(p,l-p\). With the projection
applied coefficientwise, put
\[
 U(x,Z)=\ell_0\left(\sum_r A_r(xZ)B_{M-1-r}(Z)\right),
 \qquad D_s(x)=[Z^l]U(x,Z)
              \left(\frac{1+xZ}{1+Z}\right)^s .
\]
Take the binary Pascal transform on \(s\). Row
\(j\) becomes
\[
       (1+x)^j[Z^{l-j}](1+Z)^{-j}U(x,Z).
\]
Expansion about \(x=1\) is triangular. Its
diagonal at \(j\) is
\[
 [Z^{l-j}]Y^{-j}\ell_0(K(Y))
   =[Z^{l-j}]\ell_0\big(Y^{l-1}K(Y^{-1})\big),
 \qquad Y=1+Z .
\]
Indeed \(\binom{a-j}{l-j}=(-1)^{l-j}\binom{l-1-a}{l-j}\)
on each monomial. The sign disappears. The
reflected and shifted polynomial has the support
bound just proved. Selecting the nonzero diagonal
positions gives rank over \(2^{130}\). Keeping
all individual low products as separate columns
has at least this rank, by summing columns to
recover the grouped matrix. This holds for every
fixed low split. For a single field use the same
argument over that field with the identity in
place of \(\ell_0\).

### Checks and scope

Run [the replay](prime_norm_half_lottery_low.py)
by the [single-thread command](prime_norm_half_mix.md).
The phase checks covered 392 panels and 630
rotation checks. Sixteen exact CRT panels verified
the sieve second moment. The recurrence agreed
on all 4,096 deficits at both weights. Omitting
borrows changed 4,026 and 3,963 results respectively.
All 7,168 unrestricted rank checks passed, including
48 strict inequalities and 176 cases with an empty
row and rank at least half the cycle.

On 75,429 signed pairs all phases agreed. Ignoring
the jump changed 11,480 raw positions. One oversized
toy word had a third spill. All 331,776 joint
coefficients matched, and all 336 six-place and
336 seven-place differences passed. Bitwise xor
instead of cyclic addition changed 336 results.
Of 105 restricted rank checks, 98 were strict
and four had an empty row with rank at least
half the truncated cycle. Thus the rank test
itself cannot certify every individual row.

Four low-priority trials including the two stopped
controls used **1.76 M4 CPU seconds**, 2.01 summed
wall and 54,722,560 bytes peak RSS. Even one bit
per nonzero joint Taylor term at 320 decimal GB/s
takes over \(2^{63}\) years to transmit. The
[guarded plan](prime_norm_half_lottery_hasse.md)
still requires acquisition and all remaining
work in 16,184,124–17,707,258 seconds at packed
prices for its conditional .50385589 floor.
No improvement to the [direct calendar](prime_near_precision.md)
is priced. Computing one coefficient directly
could avoid writing any such list.
