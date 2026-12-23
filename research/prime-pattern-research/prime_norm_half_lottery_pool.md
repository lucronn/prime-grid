# Summing the low inputs before moving the boundary

## Protocol · 2026-12-20

Use the [packet law](prime_norm_half_lottery_runs.md) and the
[diagonally padded disk](prime_norm_half_lottery_strands.md).
Retain all sites through the specified congruence, including
their exact lifts and reflected branches. Take the low-input
sum before trying a spatial difference. Keep the original
screen, proof path and independent verification costs in the
acquisition model. No large prime tests or fitted predictors.

* On a fixed branch at \(h=b\), express the entire pooled
  occupancy of a cell as a polynomial in the start residue.
  Try a common stride and a stencil of strides covering a
  slope class. Test the predicted order at one of the binary
  polynomial after summing the two branches, then all the
  reflected quadrants. Include the true quadratic terms at
  higher precision. Compare to direct binary rank on small
  periods. Test membership, shifts and pooled differences
  by a separate low-coordinate enumeration. Charge all the
  extra edges of a longer shift. A high cyclic rank is a
  constraint on the full shift table, separate from the
  work to read one entry.
* For the two proof plans \(b=110730997,166096015\),
  take \(h=110730560,83048100\) respectively. Put
  \(L=166096399,\ M=2^h,\ R=2^{L-h}\). On the actual short
  square \([R/8,R/4)^2\) inside the disk, compare pooled
  parity in successive diagonal cells at degree precision
  \(2M^2\). First test one branch, with true packet starts.
  Use its first and second moments including all distinct
  low inputs. Target an expected proportion of changes
  above .008. Compare the short-square discrepancy with the
  complete-plane calculation and record where it fails.
* At degree precision \(M^2 2^q,\ q=200,\ldots,220\),
  the actual lift remains quadratic in the high coordinates.
  Combine all low inputs, both branches and all four signs.
  Try to prove that many isolated contributions of either
  primitive sign survive **every** choice of noncentral
  shifted taps with both coordinates of magnitude at most
  \(2^{20}\), even chosen adaptively. Require simultaneous
  coverage over both packets, all positions and these levels
  with failure below \(2^{-60}\). Account for repeated
  slopes, aligned inputs, small determinants, reflections
  and all incomplete rotation sums. This prices explicit
  differences before deleting screened positions.
* Test an alternative near the last bits of the integer
  test at \(h=b\). Introduce neighboring labels with spacing
  greater than the degree range of a single cell, and use
  the prime-site identity to exclude all within-cell
  cancellations. Charge costs for selecting the useful
  orientations and summing over rows. Require the actual
  shifted locations to be inside the original disk.
  Look for a scalar computation that bypasses traversing
  nonzero terms. Distinguish a period identity from recovery
  of the required high input bit.

### Small checks fixed before computing

Use one low-priority local thread. For orders at one take odd
\(h=3,5,7,9\), the low target \((M/2-1)/3\), both branches
and signs, shifts with step components in
\(\{-3,-1,1,3\}\), strides through eight and powers of the
first difference. Include higher degree precisions and the
first annihilating stride on small periods. Test the folded
case at \(x=2\bmod4,\ y=3\bmod4\). Compare direct cyclic
elimination at periods through 256.

For rectangle moments take \(M=8,16,32\), low targets 1 and
13, start multipliers one and \(M/4\), and degree moduli
\(2M^2,8M^2\). Include the full \(2M\) square and shorter
squares. Enumerate all allowed starts by their buckets, and
independently solve the two-congruence collision problem for
each pair. Test all relative orientations, branches and
representatives of axial and diagonal shifts, recording
singular and degenerate cases. Separately replay the complete
pooled counts and changes at several precisions over the
actual disk for \(M=8,16,32,64\) and \(R=8,16,32\).
Include all four quadrants. Use seed 178 if sampling any
choices. Check the high-spacing construction by the integer
discriminant and a direct congruence reader. Check physical
exponents, moment margins and probability bounds by integer
or directed rational arithmetic before extrapolating.

### Strengthening before the first replay

Take horizontal differences of the already combined diagonal
difference along one ordinary row. Test whether all but three
dimensions of a short binary start block can be recovered on
the true interior, without adjoining cyclic translates of its
output. For an index period \(Q=2^s\le 2M\), test the order
\(j+3\) for differences of order \(j<Q-3\). In particular
\(j=Q/2-4\) should change on **every** half-period shift.
Obtain the exact coefficient mask and check whether fewer
terms in this row suffice. Also test the folded analogue
on the line \((k,k+1)\) using symmetric differences.

Use the earlier start pairing with a shorter block if needed
to fit within the interior row. Require the chosen block to
leave both real masks intact with the previously charged
error. Count calls to the pooled reader even when individual
stencil coefficients are implicit. Only an improvement in
selection, with costs, can change the discovery estimate.

### Additional grouped count test

The first replay passed the half-shift and moment checks.
For the complementary stencil only, try linearizing the
original quadratic congruence after fixing fewer than
\(h\) bits. Test the integer count, before parity, against
the direct residue test. Use all odd \(h=3,5,\ldots,13\),
index lengths \(2^s,\ 3\le s\le h+1\), both branches,
both diagonal endpoints, negative as well as positive cells
and starts separated by a half-period. Include even \(h\)
and alternate targets as a check on the count algorithm.
Test the two floor sums on independent small rotations and
measure the number of groups and clipped intervals. Reject
on one count mismatch. A gain here must still be priced
against using the known start bit directly.

## The pooled polynomial

Use the [original two-packet draws](prime_norm_half_lottery_runs.md).
Write \(A=2^L,\ F=2^{2L-17},\ K=2^{2L-21-b},\ J=K/2^{36}\).
A position in row \(j\) and slot \(i\) has degree
\[
 T=T_0+2^b(a+\lambda j)+iF,\qquad
 T_0=401408F+(2^{b-1}-1)/3.
\]
Here \(a<K\) and \(u<J\) are independent uniform words,
\(\lambda=\lambda_0+2(2^{25}-1)u\) for the prescribed odd
\(\lambda_0\), and the candidate is \(96T+31\). Its signed
sites solve
\[
 f_e(v,t)=a_e(v)+g(t)=6v^2+(6e-1)v+e+8t^2+3t=T
\]
on the two branches \(e=0,1\). The [divisor identity](prime_norm_half_lottery_strands.md)
gives one site at a prime. Every use of the disk below
concerns the expanded sum on its interior. The padded edge
itself has fewer cells. At \(h\ge110730990\) the probability
of any padding change is below \(2^{-55000000}\). At smaller
\(h\) the formula can include extra cells.

Put \(M=2^h,\ R=A/M=2^\rho,\ B=2^{b-h}=2^w,\ Q=M2^q\).
Index a centered low \(t\) by \(s\in[-M/2,M/2)\). There is
a unique centered \(r_s\) solving \(f_e(r_s,s)=T_0\bmod M\).
Both quadratics have odd divided differences, so \(r_s\)
permutes that interval. Suppress \(e\) on the coefficients
\[
 D_s=(f_e(r_s,s)-T_0)/M,\quad p_s=12r_s+6e-1,\quad Y_s=16s+3.
\]
At \((v,t)=(r_s+Mx,s+My)\) the hit modulo \(MQ\) is
\[
 H_s(x,y)=D_s+p_s x+Y_s y+M(6x^2+8y^2)
                =B(a+\lambda j)\pmod Q.                     \tag{1}
\]
Here and below the chosen periods divide \(F/M\).
Let \(X_Q\) count hits. Each hit has sign \(+1\) or
\(-1\) in \(2X_{2Q}-X_Q\) according to its next bit.

### Short strides after summing both branches

First take \(h=b\). Encode the start word on one branch by
\(G_e(x,y)=\sum_s z^{H_s(x,y)}\) in
\(\mathbb F_2[z]/(z^Q+1)\). With \(t_*=1+z\) this is the
truncated polynomial ring modulo \(t_*^Q\). A word of order
\(d\) at one has cyclic rank \(Q-d\), with order \(Q\) for
the zero word. In each branch
\[
 \sum_s D_s=7(M^2+2)/6-(2e+1)-T_0
\]
is odd, using \(T_0=1\bmod4\) and \(h\ge3\).
The same holds for \(\sum H_s\). Thus each \(G_e\)
has order one. Write \(G=G_0+G_1\).

Let \(E\) translate by \((u,v)\) with both entries odd.
For \(j\ne0\),
\[
 \operatorname{ord}(1+E^j)G=\min(Q,1+2\cdot2^{\nu_2(j)}).    \tag{2}
\]
Indeed \(p_su+Y_sv=2\bmod4\) on one branch and zero
modulo four on the other. Write \(d=2^{\nu_2(j)}\).
The first multiplier is \(t_*^{2d}\bmod t_*^{4d}\)
and the second starts at \(4d\) or higher. The quadratic
increment is divisible by \(2Md\), hence cannot change
the leading term. For \(Q\le2M\) the profile is affine
in both cell indices. For any stencil \(P(E)\) whose
polynomial has order \(d\ge1\) at one, the first multiplier
is \(t_*^{2d}\bmod t_*^{2d+2}\) and the second has
order at least \(4d\). This gives order \(\min(Q,2d+1)\).

There is also a limit on pairing individual addresses, even
when the shift is selected from a menu. At \(Q=2M\) the
slopes \(-Y_s/p_s\) cover one odd class modulo four twice
per branch. The difference at a gap \(l\) has valuation
\(2+\nu_2 l\) until truncated, since the numerator changes
by \(16l\) and the denominator by twelve times a difference
of valuation \(\nu_2 l\). For a nonzero preserving translation
\((u,v)\) with magnitudes at most \(D< M/2\), both must have
the same valuation \(c\). At most \(2^{c+1}\) inputs can
work per translation when \(2^c<M/2\). To sum this bound
let \(n_c=\lfloor D/2^c\rfloor\). There are
\(2(n_c-n_{c+1})\) available signed entries at level \(c\).
Using \((n_c-n_{c+1})^2\le n_c^2-n_{c+1}^2\) gives a
bound of \(8(D^2+\sum_{c\ge1}2^{c-1}n_c^2)<16D^2\)
addresses per branch. At \(D=2R\) the fraction is below
\(64R^2/M\), at most \(2^{-187}\) for these two plans.
A step \(k\) in the outward injection of the
[disk formula](prime_norm_half_lottery_strands.md) charges
\(D_e\setminus O^{-k}D_e\), all the first \(k\) boundary
layers. Its inverse misses \(1-k,\ldots,k\) on each axis.
Keeping only the old edge after a longer jump loses layers.

### A row which distinguishes every paired start

Allow a shorter period \(N=2^s\le2M,\ s\ge3\) for the
start in (1). Here the subscript \(s\) of a coefficient
still refers to a low address. Set
\[
 Z=(1+E_xE_y)G,\qquad
 \operatorname{ord}(1+E_x)^j Z=\min(N,j+3).                  \tag{3}
\]
On branch zero \(p=3\bmod4,\ p+Y=2\bmod4\).
The multiplier divided by \(t_*^{j+2}\) begins \(1+jt_*\)
uniformly in the low address. The odd sum of exponents
gives the first nonvanishing term. On branch one the
multiplier is divisible by \(t_*^{j+4}\). This proves
(3) including \(j=0\). Consequently the first \(N-3\)
ordinary horizontal translates span the entire ideal
\((t_*^3)\), by triangular elimination. These are actual
spatial rows when the segment fits inside the disk.
There is no need to adjoin cyclic translates in the start.

In particular the following word complements on **every**
shift of the start by \(N/2\).
\[
 F_s=(1+E_x)^{N/2-4} Z
      =\bigoplus_{0\le k<N/8} E_x^{4k} Z .                   \tag{4}
\]
Indeed \((1+z^{N/2})F_s=t_*^{N-1}\), the all-ones word.
Conversely complementation requires order exactly \(N/2-1\).
By (3) any polynomial in horizontal translates of \(Z\)
achieving it has order \(N/2-4\) at one. A binary polynomial
of exact order \(d\) in a power-of-two period has weight
at least \(2^{\operatorname{popcount}(d)}\). For order
below half the period, XOR the two halves, preserving order
and weakly decreasing weight. For order at least half,
the two halves coincide, doubling the weight of a word
with order reduced by half the period. Induction proves
the bound. Thus \(N/8\) taps in (4) are minimal for this
particular class of stencils.

There is an exact relation between successive precisions
at fixed \(M\) and fixed spatial origin. For \(s\ge4\)
\[
 F_s(a+N/4)\oplus F_s(a)=F_{s-1}(a).
\]
Split the taps into two halves. On each low address the
quarter difference multiplies the shorter sum by
\((1+z^{-N/4})(1+z^{pN/4})\). This is \(1+z^{N/2}\)
on branch zero and its translate by \(N/4\) on branch one.
The shorter branch-one sum already has order at least
\(N/4\) in period \(N/2\), hence period dividing \(N/4\).
The identity follows. Each \(F_s(a)\) equals the top bit of
\(a\bmod 2^s\) XOR a function of the lower bits. All these
outputs together with the first two start bits therefore
give a triangular bijection. Recovering the corrections
still costs work. For example adjacent horizontal origins
give corrections whose XOR has odd weight on the lower
half, by order \(N/2\) in (3). Exactly one of the two
corrections has Boolean degree \(s-1\).

For the [screened pairing](prime_norm_half_lottery_strands.md)
use \(s=\rho-4\), respectively 55,365,398 or 380. Then
\(N=R/16\) fits from \((2,3)\) into the true interior.
Both exponents are within the previous limit
\(\log_2 K-2(L-110730990)-8388631-128\). For \(W_0\)
the product of primes from five through \(2^{22}+1\),
write the start as \(j'W_0N+\alpha+W_0 n\) on full blocks.
The screen and all large-split masks still agree except
on the already charged \(2^{-95}\) of draws. The pair
differs by \(W_0N/2=N/2\bmod N\), so (4) distinguishes
it. The previous .49210533 and .49210692 ceilings assumed
the missing shift stayed hidden. They do not bound a
selector using (4). The start itself is already available
to a general algorithm. No correlation with primality has
been inferred from this bit.

### After the four reflections

At \(Q=2M\) let \(W_k\) sum \(G(\sigma k,\tau(k+1))\)
over the independent signs. Write \(Z_k=W_k+W_{k-1}\)
and \(E\) for incrementing \(k\). For \(j\ge1\)
\[
       \operatorname{ord}(E+E^{-1})^j Z_k=\min(Q,4j+7).      \tag{5}
\]
For each low address pair signs by \(\epsilon=\pm1\)
and put \(q_*=(p+\epsilon Y)/2,\ A_r=z^r+z^{-r}\).
The contribution is
\[
       z^D A_{q_*}^{2j+1} A_{(2k-1)q_*+\epsilon Y}.
\]
Even \(q_*\) gives order at least \(8j+6>4j+7\).
Odd \(q_*\) occurs for \(\epsilon=(-1)^e\), and
\(q_*=1+2r_s\bmod4\). Now
\(A_{q_*}=t_*^2(1+t_*)+O(t_*^4)\) and the last factor
is \((k+1+r_s+e)t_*^4+O(t_*^6)\).
The order \(4j+6\) terms sum to zero. At the next order
the nonconstant contribution is
\(\sum_{e,s}D_s(k+1+r_s+e)=1\bmod2\).
To check this, for \(r_s=\alpha\bmod2\) we have
\(s=\beta=1-e-\alpha\bmod2\), where \(\alpha,\beta\)
are zero or one. The restricted sum of \(D_s\) is exactly
\[
 \frac{a_e(\alpha)+g(\beta)-T_0}{2}
 -\frac{12\alpha+6e-1+16\beta+3}{2}
 +7((M/2)^2+2)/3,
\]
of parity \(\alpha\). This proves (5). Center at \(k=R/8\)
and use \(1\le j\le R/8-2\) to get that many independent
rows from actual folded differences in the disk.

At order zero a separate calculation gives order 11 for
the folded difference at \(x=2\bmod4,\ y=3\bmod4\).
Write \(a'=A_p,\ b'=A_Y\). The polynomial expressing
\(A_{mn}\) in \(A_n=X\) is \(X+c_m X^3+O(X^5)\) for
odd \(m\), by the two-term recurrence, and doubling the
index squares the polynomial. The folded multiplier
modulo \(t_*^{12}\) is
\[
 a'b'(a'+b')+c_y(a')^2(b')^3+c_{x-1}(a')^3(b')^2 .
\]
The last two terms start at ten with coefficients through
eleven independent of the address, so they cancel after
the sum with \(z^D\) over both branches. For the first
term \(a'+b'=z^{-p}(1+z^{p+Y})(1+z^{p-Y})\) starts at
order at least six with coefficient \(1+r_s+e\).
Its next coefficient is the same since the two exponents
in parentheses are even. The restricted sum above yields
one at order eleven. These rank results price specified
shift tables. They allow fast nonlinear evaluation of
individual entries if such a formula can be found.

## A shorter exact calculation for a single complement

For a requested coefficient \(a\) in (4), use the low
addresses directly. For each of the \(2M\) roots and
each diagonal endpoint \(i=0,1\), toggle when
\[
      p^{-1}(a-D-px-Yy-i(p+Y))\bmod N
                  \quad\text{is divisible by four and below }N/2 .
\]
This evaluates every tap at once. The quadratic term in
(1) vanishes at these periods. A second method groups
the addresses themselves. It computes integer counts
before taking parity.

Let \(m=2^{\lfloor(h+s)/2\rfloor},\ C=M/m\).
For one branch and endpoint, start at
\(v_0=M(x+i)-M/2,\ t_0=M(y+i)-M/2\).
For each \(0\le w<m\) use \(t=t_0+w\) and take the unique
\(v\in[v_0,v_0+m)\) with \(f_e(v,t)=T_0\bmod m\).
All desired coordinates in this class have the form
\[
  t+mV,\quad v+mU,\qquad 0\le V<C,\quad
  U=4Ck+j,\quad 0\le k<N/8,\quad 0\le j<C .
\]
Since \(MN\mid 2m^2\), the entire lifted congruence becomes
\[
 U=P+D'V\bmod CN,\qquad
 (P,D')=-\frac{1}{12v+6e-1}
  \left(\frac{f_e(v,t)-T_0-Ma}{m},16t+3\right).
\]
Thus \(P+D'V\) must be below \(C\) modulo \(4C\) and
below \(CN/2\) modulo \(CN\). The coefficients use the
actual starting bin, including the half-bin displacement
when \(m=M\).

Two elementary algorithms suffice. For \(N/8\) short
intervals, count visits to each \([4Ck,4Ck+C)\) modulo
\(CN\) by a difference of two [floor sums](pell.py).
For long stencils take \(d\le\lceil\sqrt C\rceil\) with
\(|D'd|_{4C}\le4C/\lceil\sqrt C\rceil\) by pigeonholing
the first \(\lceil\sqrt C\rceil+1\) multiples on a circle.
Choose its sign so the low residue advances by this
positive distance \(e'\). In each residue class of \(V\)
modulo \(|d|\), follow the increasing low progression.
At every wrap clip to the initial length \(C\) and count
the high test by two floor sums on that interval. The
sum of wrap counts is at most \(|d|+e'/4\), by summing
the progression lengths. Searching for \(d\) directly
also fits the \(O(\sqrt C)\) bound.

The elementary upper cost, up to polynomial factors in
\(h+s\), is \(m\min(\sqrt C,N/8)\). A theoretical
alternative is fixed-dimensional lattice counting in
\((V,k,q')\) with the same bounds on \(V,k\) and
\(4Ck\le P+D'V-CNq'<4Ck+C\). This bounded polytope
has one point per hit. The fixed-dimension counting
theorem gives \(m\) times polynomial work with a larger
unspecified polynomial. Only the elementary methods
were implemented.

| \(b\) | Tap count exponent | Direct low exponent | Elementary exponent | Group exponent |
|---:|---:|---:|---:|---:|
| 110,730,997 | 55,365,395 | 110,730,997 | 96,889,597 | 83,048,197 |
| 166,096,015 | 377 | 166,096,015 | 83,048,574 | 83,048,197 |

These are base-two exponents, omitting constant and
polynomial factors. The group count has a matching
obstruction for a cover of the **full** root graph by
affine progressions. If three consecutive points of
\((v_*+\beta j,t_*+\delta j)\) solve the congruence
modulo \(MN\), then the first difference forces
\(\nu_2\beta=\nu_2\delta\) for a nonzero step modulo
\(MN\), by the odd divided differences. The second
difference \(12\beta^2+16\delta^2\) has valuation
\(2+2\nu_2\delta\). Thus the vertical step is divisible
by \(2^{\lceil(h+s-2)/2\rceil}=m\) at both physical
splits since \(h+s\) is odd. Such a chart covers at most
\(C\) vertical points in the length-\(M\) interval.
Singletons and pairs obey this too for physical \(C\).
At least \(m\) charts are required to cover the graph.
A scalar sum could bypass this restriction by avoiding
a cover or retaining curvature. Even one operation per
chart is prohibitive. Retire full affine enumeration
for the correction.

## What cancels on a short interior square?

Use the other two splits in the protocol, with
\((h,w)=(110730560,437)\) or \((83048100,83047915)\).
Take a square of side \(W=R/8\) in \([W,2W)^2\) and
allow both signs on each coordinate. The translates
of interest stay inside the disk. Here \(B\mid W\),
and \(K\) is divisible by \(Q/B\) even at \(q=221\).
One branch and orientation have mean
\(\mu=M/Q=2^{-q}\) over the uniform packet start and
the square. This is exact since \(H=0\bmod B\) selects
one class of \(x\) for each \(y\), and a compatible
start has probability \(B/Q\).

### Estimates for incomplete intervals

We need a uniform first moment at fixed start, and an
average pair bound with no assumption that addresses
are independent. For rotations \(x=c y+z\bmod U\) on
equal power-of-two interval lengths \(V\), with \(U\)
dyadic, write \(S_i\) for the geometric sum of length
\(V\) at frequency \(i\bmod U\). The absolute discrepancy
from \(V^2/U\) is bounded by
\[
              U^{-1}\sum_{i=1}^{U-1}|S_i||S_{ci}|.
\]
For frequency order \(d\le V\) the first sum vanishes.
For \(d>V\) the average of \(|S_{ci}|\) over all \(c\)
is at most \(V/d+1+\log U\), by the zero frequency and
the harmonic sum. Summing the first factor by the same
geometric bound gives a mean discrepancy at most
\((1+\log U)(2+\log U)\). Offsets and interval origins
may vary with the slope. A restriction to a residue
class of index \(l\) costs at most a factor \(l\), by
positivity. If only lower bits of the slope are known
to be uniform, sum the error over all possible lifts,
paying their number. When \(U=1\) the discrepancy is zero.

For the fixed-start mean split \(y\bmod 2^{q-1}\).
The congruence fixes \(x\) at the same precision. On
each lift the quotient is an affine rotation modulo
\(2M\) with slope \(-Y/p\), since the quadratic increments
after division vanish there. The slopes cover a single
odd class modulo four twice. The [odd-slope average](prime_norm_half_lottery_telescope.md)
bounds the discrepancy by \(4(1+\log(2M))^2\) per address
on average for each split. Summing over \(M2^{q-1}\)
progressions and dividing by \(\mu W^2\) gives relative
error below \(2^{3h-2L+68+2q}\), less than \(2^{-600}\)
through \(q=221\).

### Ordered pairs with signs, shifts and both low inputs

Compare one component at \((x,y)\) to any component at
\((\epsilon x+u,\delta y+v)\) with \(|u|,|v|\le2^{20}\).
Reflections of the first square merely change the interval
origins and relative signs. Primes on coefficients indicate
the second address and branch. The quadratic terms cancel
on subtraction even for \(q>1\). Solve
\[
 \Delta_x x+\Delta_y y=D-D'-p'u-Y'v-M(6u^2+8v^2)\pmod Q,
 \quad D+px+Yy=0\pmod B,                                   \tag{6}
\]
where \(\Delta_x=\epsilon(p'+12Mu)-p\) and
\(\Delta_y=\delta(Y'+16Mv)-Y\). Every compatible point
has weight \(B/Q\) over the start. Omit just the identical
address of the unshifted identical component.

When convenient remove \(\epsilon=-1\) by replacing
the second horizontal coordinate by \(-v_{\rm full}-1/3\)
in the opposite branch. This preserves its degree exactly
over the 2-adic integers. Its high
index becomes \(x-u-\gamma/3\), with
\(\gamma=(1+3r_{0,s'}+3r_{1,s'})/M\). Centering and
reduction modulo three give at most two choices among
\(\{\pm1,\pm2\}\). For estimates use a separate fixed
shift for each choice and drop the corresponding restriction
when bounding a nonnegative discrepancy. In the next two
cases \(u\) denotes this adjusted shift if needed.

* For \(\delta=+1\) and the same effective branch, put
  \(l=s'-s\ne0,\ g=2^{\nu_2 l},\ k=r_{s'}-r_s\).
  The common divisor of the coefficients and \(Q\)
  is \(4g\). Reject incompatible constants. After
  division the equation is \(x=c y+z\bmod P,\ P=Q/(4g)\),
  with \(c/4=-(l+Mv)/(3(k+Mu))\) interpreted as a
  dyadic quotient. Modulo \(M/g\) this is the negative
  reciprocal of three times the [secant](prime_norm_half_lottery_plateaus.md)
  \((F_e(s+l)-F_e(s))/l\) of the full dyadic root
  \(F_e\). The secant differences have valuation two
  plus the input difference valuation, hence this
  quotient covers one odd class modulo four uniformly
  down to the available precision. We may extend \(s\)
  to the whole centered interval for each fixed \(l\)
  in the discrepancy bound.
  If \(P\le B\), (6) fixes \(y\bmod P\) and then
  \(x\bmod B\) exactly. Otherwise it fixes both indices
  modulo \(B\) and leaves a rotation modulo \(P/B\)
  on side \(W/B\). In either case the weighted main
  term per pair is \(1/(PQ)\) after normalizing by
  \(W^2\). Ignoring eligibility and using
  \(\sum_{0<|l|<M}g=hM\) gives at most \(4h\mu^2\).
  At equal low addresses a nontrivial shift requires
  \(pu+Yv=0\bmod M\). No nonzero horizontal shift
  alone works. Otherwise the slope coverage modulo
  \(M\) bounds the number of eligible inputs by
  \(2^{22}\), each contributing at most \(1/Q\).
  The fractional shift from a reflection cannot be zero.
* For \(\delta=+1\) and mixed effective branches,
  \(\nu_2\Delta_x=1\) and \(P=Q/2\). The slope
  \(c=-\Delta_y/\Delta_x\) is divisible by eight.
  For fixed first input, \(c/8\bmod M\) covers every
  residue once over the second input for a fixed shift.
  Its numerator \(s'-s+Mv\) has unit divided differences,
  while its odd denominator up to sign, \(\Delta_x/2\),
  has even divided differences. As above the other
  constraint fixes both residues modulo \(B\). The
  total main contribution is bounded by \(2\mu^2\).
* For \(\delta=-1\) use the original signs in (6).
  Here \(\nu_2\Delta_y=1,\ P=Q/2\), and the rotation
  is \(y=c x+z\bmod P\) with \(c=-\Delta_x/\Delta_y\).
  At fixed first address, \(c\) covers one parity
  class modulo \(2M\). Indeed increments in the
  numerator divided by two have valuation one plus
  that of the gap, while in the odd denominator they
  have valuation three plus that of the gap.
  Write \(v_0=\min(w,\nu_2(p+Yc))\). On compatibility,
  \(x\) is fixed modulo \(B'=B/2^{v_0}\), hence \(y\)
  is too. The rotation has modulus \(P/B'\) and side
  \(W/B'\). The main term becomes \(2^{v_0}/(PQ)\).
  For \(j\ge1\) at most \(2M/2^j\) second addresses
  have \(v_0\ge j\). The total main contribution is
  at most \(2(1+2w)\mu^2\). Charge all \(w+1\) possible
  rotation moduli when bounding the discrepancy.

For clarity, in the first case the known slope modulo
\(4M/g\) is restricted to a class of index at most
16. In the second case use \(8M\) and index eight.
In the last case use \(2M\) and index two. The ratio
of the requested rotation modulus to available precision
is at most \(2^q\) in every case. Extending signed gaps
to full intervals costs at most a factor two overall.
Including the two reflection types and the harmonic
constants, the total absolute discrepancy normalized
by \(\mu\) is at most
\[
 \frac{M^2 B}{Q\mu W^2}\,2^{12+q}(w+1)(1+\log Q)^2
   \le 2^{2h+b-2L+6+54+12+28+q}.
\]
The exponents at \(q=220\) are \(-361,-263\).
The extra equal-input term relative to \(\mu\) is
at most \(2^{22-h}\). Thus for \(1\le q\le220\)
the ordered-pair upper per component pair is
\(2^{34}\mu^2\). The same short-interval estimate
at \(h=b\) loses its margin already in the first
moment since \(3b-2L>0\) for both choices.

### First parity at a physical start

Restrict to branch zero, one orientation and diagonal
lags \(d=0,\ldots,15\) at \(q=1\). Let \(X_d\) be
the pooled count at the cell translated by \((d,d)\).
For distinct low addresses the eligibility in (6) is
\[
 \frac{k}{g}=\frac{l+Md}{g}\,H_{l+Md}(s)-\frac{M}{g}d
                    \pmod {4M},                              \tag{7}
\]
where \(H_\Delta\) denotes the secant of \(F_e\).
To see this, evaluate the difference modulo \(4g\)
at height zero with the first high coordinate taken
from the full root of \(T_0\). Multiplying by \(M\)
and using the unit divided difference in the horizontal
coordinate gives (7). Other first roots give the same
eligibility since both coefficients in (6) are divisible
by \(4g\). At equal inputs and a nonzero lag there is
no contribution, as \(p+Y=2\bmod4\) and \(d<M\).

The [interval calculation for secants](prime_norm_half_lottery_plateaus.md)
applies to (7). It uses only a nonzero \(\Delta\) with
\(\nu_2\Delta=\nu_2 l\) and a fixed additive translation.
For \(g\le M/4\) the eligible count per signed gap is
\((M-|l|)/(4g)\) with absolute error at most \(M E_h\),
where
\[
 J_0=2^{\lfloor h/12\rfloor},\qquad
 E_h=600J_0(h+3)^3 2^{-h/6}+4/J_0+6/M.
\]
For \(g=M/2\) it is at most two. The main contribution
is \(g/M^2\) per eligible pair. Sum over signed gaps and
add the short-interval discrepancy above. Both the second
factorial moment at one cell and the ordinary product at
distinct lags differ from \(1/4\) by less than
\(\varepsilon=2^{-90}\). Indeed the main error is at most
\(hE_h+4/M\), and the discrepancy exponents are below
\(-470\). All translated first moments equal \(1/2\).

Since \(1_{n\ {\rm odd}}\ge n-n(n-1)\) for nonnegative
integers, \(\Pr(X_0\ {\rm odd})\ge1/4-\varepsilon\).
The mean of the sixteen counts has variance at most
\((1/2+16\varepsilon)/16\). If all are odd the mean
is at least one. Cantelli bounds this probability by
\((1/2+16\varepsilon)/(4+1/2+16\varepsilon)\).
Subtract it from the first odd probability. Each
remaining event needs a parity change on one of the
fifteen edges. Translation of the sampling square costs
at most \(30/W<\varepsilon\) per edge in probability.
Consequently the expected fraction of one-step diagonal
changes is **above .00925**. The averaging includes the
packet start. This bound covers one branch at the two
specified splits. Pooling the other branch could change
the first parity.

### Both primitive signs after pooling

For \(200\le q\le220\) the fixed-start first moments
at \(Q,2Q\) give at least
\((1/2-2^{-598})\mu W^2\) hits of each sign per component.
For a chosen component compare against all eight components
and every shift in \([-2^{20},2^{20}]^2\), including
the central cell and excluding the identical address
there. There are fewer than \(2^{46}\) comparisons of
components and shifts. Count every ordered collision,
including those of opposite signs. Markov at
\(\mu W^2/8\) and a union over fewer than \(2^{26}\)
positions of both packets and \(21\cdot8<2^8\) level
and component choices give failure below
\[
             2^{34+46+34+3-200}=2^{-83}.
\]
No independence between neighboring cells or slots enters.
On the complementary event each sign has more than
\(\mu W^2/4\) singleton cells in the chosen component
with every competing address absent throughout the
stated folded neighborhood. Even at \(q=220\) these
counts exceed \(2^{110731450}\) or \(2^{166096370}\).
They survive any adaptive selection of noncentral taps
in that box with the central coefficient kept at one.
This counts explicit terms of the expanded difference
before screening. Global cancellation between distant
terms and a different formula for the scalar answer
remain possible.

## An independent check much closer to the last bit

Return to \(h=b\). Use one column across all 1,024 rows
in one packet. Set
\[
 S=2^{120}AM,\quad N_*=2^{\rho-132},\quad
 T'=T-(2i+\sigma)S,\qquad 1\le i\le N_*,\quad\sigma=0,1.
\]
Here \(N_*\ge2^{252}\), the maximum shift is below
\(A^2/1024=128F\), and \(96T'\ge96\cdot401280F>288A^2\).
The [marginal and pair estimates](prime_norm_half_lottery_orbits.md)
still apply. Also \(S/M\mid J\), \(2S\mid F\).
A prime at \(96T'+31\) is used as a mathematical witness
to a hit of sign \((-1)^\sigma\) in the original degree
test \(2X_{2S/M}-X_{S/M}\).

For a site with \(|v|,|t|>2^{22}M\), any cell in its
folded neighborhood of radius \(2^{20}\) has coordinates
within \((2^{20}+1)M\) of some reflections of the original
coordinates. Since \(|v|,|t|<A\), expansion of the two
quadratics, including both linear terms and any branch
change, bounds the degree difference by \(2^{26}AM\).
All these cells are inside the original disk by the
downward margin of at least \(2S\). Any other hit at
this row must therefore have degree exactly \(T'\).
The unique-site identity excludes it. This also makes
the witness cell distinct from those of all other
neighboring primes of that row.

A row gap of valuation \(j\le9\) times the random
\(\lambda\) is uniform on the class \(2^j\bmod2^{j+1}\)
modulo \(S/M\). A second row could interfere only within
distance \(2^{27}A\) of zero in those units. The probability
is \(2^{-92}\) since the interval endpoints are multiples
of \(2^{j+1}\). Union over fewer than \(2^{19}\) row
pairs costs less than \(2^{-73}\). Columns share these
residues since \(2S\mid F\). Count a common column residue
once, with no extra supply from adding columns.

The near-axis loss probability per neighboring label
is bounded by \(4(2^{23}+1)M\cdot3R/K<2^{49}/R\le2^{-335}\).
Indeed choose the short coordinate and branch. The other
coordinate is fixed modulo \(M\) by the odd divided
difference, giving at most \(3R\) choices, each fixing
at most one start. At fixed sign let
\(\mu_*=1024N_*p_-\) with \(p_-=1.30288\cdot10^{-8}\)
and \(p_+=1.30289\cdot10^{-8}\).
With \(a_Z=\lfloor(\log_2K)/2\rfloor-110\) take
\[
 1+\eta=\frac{p_+/2^{252}
       +18(1+2^{-190})1.12/(a_Z\log 2)^2
       +1023[p_+^2(1+106.325/2^{252})+2^{-200}]}
              {1024p_-^2}.
\]
This is the [previous second-moment bound](prime_norm_half_lottery_strands.md)
using the smaller supply in both cases. In each same-row
difference the step between indices is \(2S/M\) in start
units, a pure power of two. Across rows it is invertible
at the relevant odd primes. Thus the balanced occupancy
bounds there still apply. Assuming Dirichlet GRH, Cantelli
at \(\mu_*/16\) for each sign, Markov at \(\mu_*/32\)
for its axis losses, and the row charge give joint success
at least
\[
 1-\frac{2\eta}{\eta+(15/16)^2}
       -64\cdot2^{-335}/p_- -2^{-73}.
\]
This exceeds **.95827 or .92543** per packet. Each sign
then has more than \(2^{\rho-154}\) witnesses, exponents
55,365,248 and 230. Even the latter is prohibitive for a
reader traversing isolated hits. These probabilities
describe contributions to intermediate sums. They are
unrelated to the chance of finding a prime in the actual
candidate list.

## Replay, costs and decision

[Local replay](prime_norm_half_lottery_pool.py) on one
low-priority M4 thread, with exact unfiltered timings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_pool.py
~~~

* The 1,184 strides included 128 annihilations. All 720
  cyclic ranks, 2,688 horizontal orders, 20 row ranks,
  1,344 complementary pairs and 16 quarter recurrences
  agreed. Eight minimal-stencil checks enumerated subsets
  of the first half-row. The unrestricted translated-row
  minimum follows from (3). All 16 order-eleven tests
  and 570 higher symmetric orders passed. An independent
  in-memory implementation also checked 127 strides and
  776 symmetric orders through \(h=11\).
* In 384 pair panels, 172,032 equations yielded 1,977,992
  coincidences. The bucket sums all agreed. The 90,112
  individual checks agreed too. There were 99,887
  incompatible first equations, 161 coincident equations,
  10,824 nonunit secondary pivots and 470 compatible
  short periods. Another implementation checked the
  mixed and reflected slope distributions on 16,128
  fixed-input tests, 1,548,288 second-input evaluations
  at \(M=32,64,128\).
* The complete affine controls with \(B=1\) had 762,880
  odd buckets out of 2,392,064 counted across the four
  lag comparisons. The disk reader agreed on 576 independent
  cell lifts. At steps 1, 2 and 4 the total odd differences
  were 6,858, 6,418 and 5,975 on those small disks, while
  the integer edge totals grew from 1,548 to 2,886 and
  5,383. Of 708 folded comparisons, 295 were odd, 426 had
  nonzero integer difference and 80 cancelled at equal
  positive counts. The artificial spacing test used 72
  smaller labels, 639 folded comparisons and eleven primes,
  all eleven isolated. The small step was \(128MA\) and
  the tested neighborhood radius was one.
* Both elementary clipped rotation methods agreed with
  all 1,536 direct rotations. The grouped reader agreed
  on 616 branch and endpoint counts, including 42 paired
  starts at the prescribed odd depths. It used 510,016
  groups for 1,441,792 direct inputs, 45,440 individual
  tap intervals and 213,146 clipped intervals. The
  independent implementation used five cell and start
  choices at odd \(h=3,\ldots,13\) and distinct exponents
  from \(3,\min(5,h+1),\lceil(h+3)/2\rceil,h+1\).
  Its 420 panels included 281,920 groups and 870,720
  direct lifts. The first check overflowed JavaScript's
  exact numeric range at \(h=13\). Repeating the large
  intermediates with arbitrary-precision integers gave
  agreement on all groups.
* Four timed runs including partial replays used **8.67
  M4 CPU seconds**, 9.24 summed wall seconds and 108,724,224
  bytes maximum RSS. The final full replay used 4.09 CPU
  and 4.31 wall seconds. The independent in-memory checks
  were untimed. No GPU or cloud computation. These
  deterministic checks test identities and finite bounds.
  They supply no out-of-sample prime ranking result.

Retain the [two independent packets](prime_norm_half_lottery_runs.md)
of 1,024 rows by 32,767 slots each, possible overlap between
packets, no prior exclusions and the [optional screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\), charging prime generation, reductions,
2,048 starting residues per prime and all strikes. Under
Dirichlet GRH the supply of proof-eligible prime starts
per fixed slope and position exceeds \(2^{221461753}\)
or \(2^{166096735}\). The respective conditional discovery
floors .52667404 and .52470821 require exact bitmap acquisition
within the [previous budget](prime_norm_half_lottery_strands.md).
Charge 110,730,897 or 83,048,388 input bytes at 16–80 seconds
per 41,524,201-byte unit rounded up, 10,800 seconds setup,
four .001-second actions per position, 4,194,176 reusable
bitmap bytes, selection, output, 75 reserve days, one
deterministic proof and an independent signed replay.
Each proof path uses 553,654,609 or 498,289,591 squares
and 996,578,221 or 830,483,167 linear steps, priced at
.0066899224 and 0–.001 seconds respectively on a T4.
The remaining 15,375,589–17,368,916 or 16,448,608–18,109,703
seconds must pay for the screen, all grouping, root lifts,
floor sums, memory, final residuals, any retries and handoff.
Neither explicit enumeration above fits that budget.

The [direct model](prime_near_precision.md) remains at
**139,017–159,354 calendar years for a 50% chance** with
one M4 thread and one T4, pilot prices and independent
prime flags among the final survivors. The price range
does not measure uncertainty in that independence model.
No qualifying discovery. The December 20, 2026 [EFF listing](https://www.eff.org/awards/coop)
and [official rules](https://www.eff.org/awards/coop/rules)
checks in the [earlier note](prime_norm_half_lottery_balls.md)
apply. The $150,000 tier requires at least 100 million
digits, earliest verifiable UTC proof of a distinct integer,
a reproducible deterministic proof, open methods and code,
hardware and timing details, unrestricted redistribution,
independent checking and a published citation following
EFF-approved refereed review.

### Next experiment

Try contracting the **parity** of the grouped count instead
of visiting the root graph. Fix several low bits of the
vertical address. Test whether summing the remaining lifts
modulo two reduces to a bounded number of endpoint carries
under the horizontal and vertical bin cuts. Compare the
result to the full two-filter count using both diagonal
endpoints and branches. Measure the number of distinct
remaining correction functions after sharing across
prefixes, both at a fixed start and after a start shift.
Test the transition on the actual next degree bit before
crediting any transfer to the final bitmap. Reject a
shortcut that computes only a known start bit.
