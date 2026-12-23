# Tracing a complete family of signed charts

## Protocol · 2026-12-20

Continue the [local conic construction](prime_norm_half_lottery_sharing.md)
on the [unguarded packet](prime_norm_half_lottery_runs.md).
Try to get a parent answer without solving its two
children. A hypothesis is that a trace over the
dyadic norm-one group will eliminate the coordinate
enumeration. Test its exact integral precision, the
cost of attaching the actual integer cut, and a
separate low/high split of the anchor after **all**
coordinate cancellations. Require proof for physical
extrapolations. Use only small local controls.

* Order the charts by powers of a norm-one element
  with distance valuation \(s+3\) from one, at parent
  depth \(s\). Check that this is the physical address
  tree up to permutation. Start with \(s=0\), take
  signed coordinates in \([-64,64)\), and compare
  the exact sites and parity at every node through
  seven bits against ordinary enumeration. Use targets
  0 through 255, 516 and 257 through 4,095 at step 37.
  Keep zero, single, multiple and canceling cases.
  Check the divided residual through nine additional
  bits. Count discarded spurious roots at each earlier
  bit and compare stopping at the first modular lift.
  Compute the unique binary Pascal coefficients and
  compare every parent with its descendant trace.
* For angular degree \(n=1,2,3,4,5,7\), parent
  depths \(0,1,4\) and block depths \(h=1,\ldots,7\),
  compare the integral trace operator on initial
  values to direct power sums. Test the prediction
  that all dyadic Smith exponents equal those for
  ordinary polynomial dilation. Check every minor
  for \(n\le2\), every invariant factor for all orders,
  and independently minimize valuation sums on a
  binary tree. Include a zero frequency, negative
  frequencies, different centers, empty and repeated
  nodes, constant and oscillating initial data.
  Reject any exact formula on disagreement.
* Test the first possible bit of a divided trace,
  and the first possible dependence on a block
  translation. Compare exact shifted sums and
  Pascal predictions, including attainability.
  Try to compute 8, 32 and 64 bits of the normalized
  trace with cost independent of the skipped depth.
  Compare with an independently powered finite
  recurrence at the first predicted stable depth.
  Apply to depth 83,048,174 only via exponent
  arithmetic and stabilized small calculations.
  Seed 171. Charge coefficient acquisition, including
  the possibility that a single exceptional root
  already contains the whole answer.
* Test a separate linear contraction of the scalar
  signed parity across low and high anchor bits.
  Construct a large identity minor using prime times
  square labels, keeping the entire minor inside
  the small-prime screen. Check the stronger variant
  with prime diagonals under Dirichlet GRH. Target
  at least \(2^{879580}\) rows at the short proof
  depth with screening through \(2^{22}+1\). Test
  reduced CRT panels by full signed counts, including
  bad lifts where one prime occurs to higher order,
  and a direct enumeration of all admissible labels
  on small low/high splits. Compare matrix rank
  before and after summing all the charts. A linear
  separation bound must not be charged to unrestricted
  nonlinear evaluation of a single draw.

### Controls fixed before the replay

Use \(p_*=31\) or 127 for toy square diagonals.
For the smallest CRT panel take label step 96, low
bit count 8, no odd prescreen, and primes 5 and 7.
Use a second panel screened by five, low bit count
10 and primes 7 and 11. Choose \(f\) odd with
\(p_* f^2=31\bmod96\), coprime to the screen and
\(p_*\), and one modulo the auxiliary primes.
Replay the first eligible lift in each column and
verify every entry. Use a separate family with
four auxiliary primes to check the two-valuation
rule and its failure for a single forced divisor.
For the direct small matrices use all \(2^{10}\)
anchors at step 96 and the five-bit split.
Check both branch and full parity, and the
effect of deleting columns by a small-prime test.
No fit to a prime rate or use of these controlled
composites as positive prime labels.

### Refinements after the first checks

The first tree run completed, then a comparison
subtracted a list of rows from a scalar. Use the
second row of the trace matrix in that test. The
first successful trace checks found all cases still
stable one depth before the predicted sufficient
threshold. Compare the next earlier depth with the
two critical Pascal coefficients, with zero as the
missing coefficient. Keep the original depths, seed
and inputs. Compare the first discarded precision
with actual **slot** parity in addition to individual
false lifts. Compute the binary ranks on the two
small prime-times-square panels.

For a real application of the sum, test the price
of the rational angle at odd primes. For the same
parent depths, \(1\le n\le7\) and \(1\le h\le8\)
predict that the square of the cleared top geometric
factor is at least
\(\delta^{n\lfloor2^h/3\rfloor}\), where
\(\delta=1+3\cdot2^{2s+4}\). Check the product
and the independent geometric quotient in exact
integer norms. Compare to the maximum possible
dyadic division. This extra control concerns a
sum whose source and output obey the full local
integrality conditions.

## Result

For a supplied locally integral angular polynomial,
the first \(b\) bits after dividing out the universal
power of two in a complete trace can be computed
with work independent of the number of skipped
levels once \(h\ge b+\lfloor\log_2(2n+1)\rfloor-1\).
This gives a genuine short calculation for that sum.
The initial samples still have to be produced.
There is a separate obstruction to making these
samples a low-degree encoding of the integer hits.

The integral trace has the same dyadic invariant
factors as ordinary polynomial dilation. These give
the exact price in bits to retain an arbitrary
parity profile after division, even when individual
input functions have extra cancellation. Also,
after summing over every spatial address and both
branches, the actual scalar bit on the shallow
packet has rank exceeding \(2^{879580}\) at one
low/high anchor split. The entire exhibited minor
passes the screen through \(2^{22}+1\). This
last result applies to exact separated linear
representations. All three results leave joint
nonlinear evaluation of the actual cut open.

## A geometric order for the true address tree

For each turn write \(T=E+iF\), \(\ell=96T+31\),
and use
\[
 a_e(v)=6v^2+(6e-1)v+e,\quad g(t)=8t^2+3t,\qquad
 X=24v+12e-2,\quad Y=16t+3,\quad U=X+\omega Y,
 \quad \omega^2=-3.
\]
Here \(e=0,1\), and \(a_e(v)+g(t)=T\) is equivalent
to \(U\bar U=\ell\). At two, \(t\) is uniquely
determined by \(v\) since \(g\) has odd difference
quotients. On a parent with \(v\) fixed modulo
\(2^s\), choose any local center \(U_*\) and put
\[
 B=s+3,\quad A=2^{s+2},\quad
 \gamma=\frac{1+A\omega}{1-A\omega},\quad
 U(x)=U_*\gamma^x.
\]
Multiplication by \(\gamma\) changes \(X\) by
exactly \(2^B\) times a unit and \(Y\) by a multiple
of \(2^{B+1}\), since \(X\) is even and \(Y\) odd.
The same calculation for each squaring increases
both guaranteed valuations by one, with equality
for the first. For odd powers, the geometric sum
is a unit. Thus for \(\nu=\nu_2\)
\[
 \nu(U(x)-U(y))=B+\nu(x-y),\qquad
 \nu(v(x)-v(y))=s+\nu(x-y).
\]
One can also read the second equality from
\(\nu(U-U')=3+\nu(v-v')\) on the branch. By
continuity this parametrizes the entire local
ball. On every finite address tree it is a
permutation preserving all parent relations.
The orbit is local. An arbitrary rational rotation
need not send an integer point to an integer point.

For the small controls set \(s=0,\ v_*=0\),
lift \(t_*=g^{-1}(T-e)\), and use the first 128
powers. Each low \(v\) occurs once. Take the signed
representatives of \(v,t\bmod128\) and form
\[
                    J=(a_e(v)+g(t)-T)/128 .
\]
The low congruence is automatic. All integer hits
in the test range lie in the signed box, and
\(|J|<512\). This follows by the extrema of the
two quadratics on the box and \(0\le T\le4095\).
Thus zero through nine further bits is exact.
This procedure supplies an oracle for small trees
by visiting every leaf. Its price is exponential
in the number of low bits.

## What a parent can sum

Fix \(n\ge1,\ m=2n+1,\ a=\lfloor\log_2m\rfloor\).
An angular polynomial on this orbit is a linear
combination of the frequencies \(\gamma^{jx}\),
\(-n\le j\le n\), with conjugate coefficients
so that its values belong to \(\mathbb Q_2\).
The center is absorbed in the coefficients.
Write \(G(x)\) for its value, \(E_x\) for the
unit shift, \(z=E_x-1\), and
\[
 \chi(z)=\prod_{j=-n}^n(z-(\gamma^j-1)),\qquad
 \alpha_i=(E_x-1)^iG(0).
\]
The coefficients of \(\chi\) are dyadic integers
and the coefficient at \(z^j\) has valuation at
least \(B(m-j)\). The conjugate pairs are defined
over \(\mathbb Q_2\). Distinct frequencies make
the first \(m\) evaluations independent. Their
values can be prescribed arbitrarily in
\(\mathbb Z_2\). Vandermonde inversion gives the
unique polynomial with the required conjugation.
The recurrence with unit constant in the ordinary
shift propagates integrality in both directions.
It follows that the first \(m\) differences are
also free integral coordinates. By induction
using \(\chi(E_x-1)=0\),
\[
               \nu(\alpha_i)\ge B(i-m+1)
                              \qquad(i\ge m).              \tag{1}
\]
In particular the reductions modulo two are exactly
the binary span of \(\binom{x}{i}\) for \(0\le i<m\).

For \(M=2^h\) the block trace is
\(S_h(y)=\sum_{j=0}^{M-1}G(j+My)\). For any
binary table written in Pascal coordinates, Lucas'
theorem gives the exact rule
\[
 \sum_{j=0}^{M-1}\binom{j+My}{rM+b}
               =[b=M-1]\binom yr\pmod2,\qquad 0\le b<M.
\]
In particular an odd total on \(M\) leaves needs
the last Pascal coefficient. This is also true
when the pointwise values have been modified by
any terms canceling under the trace. More generally,
if the desired binary output on the remaining
digits has last nonzero Pascal index \(R\), the
least input angular degree without division is
\(\lceil(M(R+1)-1)/2\rceil\). This calculation
gives a lower bound on degree even for a scalar
odd answer. It assumes the answer is obtained by
the trace itself.

### Computing a divided sum without enumerating its terms

Assume \(h\ge a\). From the finite difference
formula and the hockey-stick identity,
\[
 S_h(0)=\sum_{i=1}^M\binom Mi\alpha_{i-1},\qquad
 \nu\binom Mi=h-\nu i.
\]
The minimum valuation is \(h-a\). The only possible
contribution at this precision is \(\alpha_{2^a-1}\);
it can be chosen odd. For efficiency consider
\[
 C=2^a\sum_{i\ge1}(-1)^{i-1}\frac{\alpha_{i-1}}i,\qquad
 V_h=2^{a-h}S_h(0).
\]
Both are integral. The first \(b\) bits of \(C\)
need at most \(m+\lceil b/(B-1)\rceil\) differences
by (1) and \(\nu i\le a+i-m\) for \(i>m\).
Obtain them by the finite recurrence from the
first \(m\) values. Carry \(b+\lfloor\log_2
(m+\lceil b/(B-1)\rceil)\rfloor+1\) bits before
dividing individual terms. Straightforward work
uses \(O(m^2+mb/(B-1))\) ring operations plus the
odd inverses for the divisions. Memory can be
linear in the number of retained terms.

In fact, for \(h\ge a\),
\[
 \begin{aligned}
 \nu(V_h-C)&\ge h-a+1,\\
 \frac{V_h-C}{2^{h-a+1}}&\equiv
   \alpha_{2^a-1}+\alpha_{3\cdot2^{a-1}-1}\pmod2 .        \tag{2}
 \end{aligned}
\]
An index at least \(m\) contributes zero in the
second line. To prove it, the multiplier of the
\(i\)-th term of \(C\) in \(V_h\) is
\(\prod_{j=1}^{i-1}(1-M/j)\), zero for \(i>M\).
For \(2\le i\le M\) the difference from one has
valuation at least \(h-\lfloor\log_2(i-1)\rfloor\),
with equality since only one index has the maximal
valuation. For \(i>M\) the same lower bound holds
trivially, with equality when \(M<i\le2M\).
Now
\(\nu i+\lfloor\log_2(i-1)\rfloor\le
2\lfloor\log_2 i\rfloor-1\).
Through \(m\) the maximum \(2a-1\) is reached
only at \(2^a\) and, if available, \(3\cdot2^{a-1}\).
Terms beyond \(m\) gain at least \(B(i-m)\),
strictly more than the possible increase in the
maximum. This proves (2), including at \(h=a\).

Thus once \(h\ge a+b-1\), one short sum gives the
normalized trace modulo \(2^b\). For example with
\(n=5,\ s=0,\ b=64\), use 11 initial values and
at most 43 differences even at \(h=83048174\).
The initial values must describe a single integral
angular polynomial on the whole parent. This
condition is essential to the computational saving.

### First variation between adjacent blocks

The first possible change also has a sharp exponent,
\[
 \begin{aligned}
 \nu(S_h(y+1)-S_h(y))&\ge 2(h-a)+2,\\
 \frac{S_h(y+1)-S_h(y)}{2^{2(h-a)+2}}
     &\equiv\alpha_{2^a-1}+\alpha_{3\cdot2^{a-1}-1}
                  \pmod2.                                \tag{3}
 \end{aligned}
\]
At \(y=0\), the multiplier of \(\alpha_{i-1}\)
is \([z^i]((1+z)^M-1)^2\). Each diagonal pair
\(u=u'\) in the convolution costs \(2(h-\nu u)\)
and each unequal pair costs
\(2h+1-\nu u-\nu u'\) after combining the two orders.
For \(u+u'\le m<2^{a+1}\), the leading pairs
are exactly \(u=u'=2^{a-1}\) and
\(\{u,u'\}=\{2^{a-1},2^a\}\) when present.
At larger sums replace \(a\) by
\(\lfloor\log_2 i\rfloor\) and apply (1).
A shift of the start by \(My\) preserves the two
critical differences modulo two. Indeed modulo two
the shift uses only differences with added indices
multiples of \(M\), already zero by (1) at these
indices. The bound is attained by prescribing
just the first critical difference to be odd.
When \(h<a\) the first variation can be odd,
using Pascal index \(2M-1\).

## Exact price of retaining higher parity information

One could try to choose the coefficients to cancel
many more leading bits and divide by the resulting
content. Let \(\Lambda\) be the integral trace image
in the rank-\(m\) lattice \(\Omega\) for the target
orbit with generator \(\gamma^M\). Write the ordered
Smith exponents as \(e_1\le\cdots\le e_m\). Then
\[
 \dim_{\mathbb F_2}\big((2^{-q}\Lambda\cap\Omega)
                       \bmod2\Omega\big)
                =\#\{j:e_j\le q\}.                       \tag{4}
\]
This follows immediately in Smith coordinates.
The space of outputs in (4) is invariant under
translation by one, since translating the input
by \(M\) is integral and invertible. In the binary
Pascal basis the difference operator has one
Jordan block. Its invariant subspaces are precisely
the initial segments. Thus the minimum division
exponent to obtain any particular nonzero output
of last Pascal index \(j\) is **exactly \(e_{j+1}\)**.
The entire divided trace must be integral. Extracting
an arbitrary high bit with lower bits varying is
a different operation.

### Why the exponents agree with additive dilation

Take the primitive \(Q(0)=0,\ Q(x+1)-Q(x)=G(x)\).
It belongs to the span of \(1,x\) and the nonzero
frequencies. Input and output are equivalently
\(Q(1),\ldots,Q(m)\) and \(Q(M),\ldots,Q(mM)\)
by integral cumulative sums. To compare minors,
use the following determinant fact for that
\((m+1)\)-dimensional space at distinct integer
nodes \(x_i\). Its valuation is a constant plus
\(\sum_{i<j}\nu(x_i-x_j)\).

To see this, put \(Z_i=\gamma^{x_i}\), multiply
rows by \(Z_i^n\) and take ordinary power columns
0 through \(2n\), plus \(Z_i^n\log Z_i/\log\gamma\).
The determinant is a Vandermonde times the order
\(m\) divided difference of \(Z^n\log Z\) up to
units and the fixed log factor. In the expansion
at one, the coefficients for \(r\ge m\) have
magnitude up to sign \(n!(r-n-1)!/r!\).
For the ratio at \(r=m+j\) relative to \(m\)
the numerator contains \(\prod_{l=1}^j(n+l)\)
and the denominator \(\prod_{l=1}^j(2n+1+l)\).
The even factors of the latter cancel at cost
at most \(\lceil j/2\rceil\) bits. The divided
difference at this higher degree is a complete
homogeneous sum of products of \(j\) terms
\(Z_i-1\), gaining \(Bj\) bits. Thus only the
first term controls the valuation. Finally
\(\nu(Z_i-Z_j)=B+\nu(x_i-x_j)\), proving the fact.

Each minor in cumulative coordinates is a determinant
ratio replacing selected rows of the nodes
\(0,1,\ldots,m\) by nodes from \(M,2M,\ldots,mM\).
Repeated nodes give zero. The valuations of all
minors therefore coincide with those for ordinary
polynomials through degree \(m\). This proves the
claim over the dyadic integers. Equivalently the
ordinary matrix in differences has entries
\([z^j]((1+z)^M-1)^u,\ 1\le u,j\le m\).
In particular
\[
       \sum e_j=h\binom{m+1}{2},\qquad
       e_m=mh+\nu(m!)\quad(h\ge1).
\]
For the second identity interpolate \(Q\) at
\(0,M,\ldots,mM\) back to the ordinary nodes.
Each denominator costs \(mh+\nu(i!(m-i)!)\),
at most the stated exponent, and \(i=m,\ x=1\)
attains it since every numerator factor is odd.
This is the largest denominator in the inverse map.

### Computing the spectrum with a small tree

Write \(F(t)=\sum_{0\le i<t}\nu(i!)\).
It is the minimum sum of pair valuations among
\(t\) distinct dyadic integers, by balancing residues
at each depth. Let \(C_h(t,b)\) be that minimum
with at least \(b\) of the points in \(2^h\mathbb Z_2\).
The first \(r\) exponents sum to
\[
 C_h(m+1,r+1)-F(m+1).
\]
Indeed one takes \(r\) target rows, the fixed origin
and \(m-r\) source rows in a mixed determinant.
One may use arbitrary integer nodes for the source
and multiples of \(M\) for the target since they
are integral combinations of the respective initial
evaluation rows. The reverse inequality follows by
using initial rows in the minimum. Translating one
distinguished point to zero preserves feasibility.
The exact recurrence is
\[
 C_0(t,b)=F(t),\quad
 C_h(t,b)=\min_{b\le u\le t}
 \left[\binom u2+C_{h-1}(u,b)+
             \binom{t-u}2+F(t-u)\right].
\]
At an optimum \(u\le\max(b,\lfloor2t/3\rfloor)\)
for \(t>1\). Otherwise remove one unprotected point
from the distinguished branch, saving at least
\(u-1\). The odd branch of size \(w=t-u\) can
accept it for \(w+\nu(w!)\le2w-1\) if nonempty,
and zero if empty. This is a strict improvement.
Once the distinguished count reaches \(b\), every
additional level adds \(\binom b2\). Thus only
\(O(\log m)\) levels are needed at arbitrary depth.
At \(h=83048174\) the rank-three spectrum is
\(83048173,166096348,249144523\). At rank eleven,
the first and last exponents are 83,048,171 and
913,529,922. This prices arbitrary accidental
divisions of a trace without constructing any
target-sized matrix.

## Two costs of attaching genuine sites

### Sparse exceptions in the address tree

A binary angular profile reduces to a sum of
\(\binom{x}{j}\) for \(j<m\), hence by Lucas it
has Boolean degree at most \(\lfloor\log_2 m\rfloor\)
in the address bits. A nonzero binary polynomial of
degree at most \(d\) on \(h\ge d\) bits has weight
at least \(2^{h-d}\). Split on the last bit. If the
two restrictions differ, their XOR has degree at
most \(d-1\) and its weight is bounded by the sum
of theirs. Otherwise double the weight of the common
restriction. This proves the claim by induction.

On a prime label exactly one signed site occurs,
by the [Eisenstein count](prime_norm_budget.md)
and the [sign choices](prime_norm_half_lottery_turns.md).
On the occupied branch a nonzero polynomial fit
to its address profile therefore needs at least
\(2^{h-\lfloor\log_2m\rfloor}-1\) point corrections,
even if the fit is chosen after the label is known.
A zero fit needs the single unknown address itself.
For \(m\le2^{128}\) and \(h=83048174\), even writing
one bit per exception for a nonzero fit is prohibitive.
This is a price for an explicit corrected profile,
not a lower bound for every scalar algorithm.

### Why the rationally rotated sum is expensive as a real certificate

Suppose \(G\) comes from a rational angular polynomial
\(P(U)\) of actual degree \(n\), locally integral on
the source chart of a prime label. Try to use
\[
 R(U)=2^{-q}\sum_{j=0}^{M-1}P(\gamma^j U)
\]
as a nonconstant angular certificate of sup norm
below one, locally integral on the target chart at
two and on the usual local sets at all odd primes.
The target chart at two is the orbit of \(\gamma^M\)
through \(U_*\). Make \(G\) primitive at two by
removing its common content and adjusting \(q\).
Then \(q\le e_m\), by the inverse Smith bound.
For the present physical labels \(m\le2^{128}<\ell\).

Write \(\pi=1+A\omega,\ \delta=\pi\bar\pi=1+3A^2\).
The two factors \(\pi,\bar\pi\) are coprime in the
Eisenstein ring since their sum is two and their
norms are odd. Write \(a_n\) for the top Laurent
coefficient of \(P\) in \(U\). By the previous
[local interpolation](prime_norm_half_lottery_sharing.md)
the denominator
\[
 D=2^{2n(s+3)+\nu((2n)!)}D_o,\qquad
 D_o<(256m)^{2n}
\]
clears \(a_n\). At each prime ideal dividing
\(\bar\pi\), the last term of \(\sum_{j<M}\gamma^{nj}\)
has uniquely lowest valuation. The same odd
denominators clear the top coefficient of \(R\).
Thus \(D a_n\) is divisible by \(\bar\pi^{n(M-1)}\)
and \(D|a_n|\ge\delta^{n(M-1)/2}\).

The geometric multiplier is
\(\prod_{j<h}(1+\gamma^{n2^j})\).
After multiplication by \(\delta^{n2^j/2}\), each
factor has absolute value at least one, being the
magnitude of a nonzero algebraic integer in this
imaginary quadratic field. Among \(1+z,1+z^2\)
on the unit circle, at least one has magnitude
at least one, by comparing real parts. Pair the
indices from the largest downwards. The sum of the
smaller powers in the pairs is \(\lfloor M/3\rfloor\).
The top Fourier magnitude for \(R\) is consequently
at least
\[
 2^{-q}(\sqrt\ell)^n\,\delta^{n\lfloor M/3\rfloor/2}/D .
\]
For \(h\ge3\) this exceeds one. Indeed
\(\log_2D\le n(2s+280)\), \(\log_2\delta>2s+4\),
\(\log_2\sqrt\ell>k-17\) with \(k=166096420\),
and \(q\le 3n(h+1)\). Even after dropping the
remaining nonnegative \(s\) term, the lower bound
on its logarithm divided by \(n\) is greater than
\(k-297+2\lfloor2^h/3\rfloor-3(h+1)>0\).
Thus this fast local trace cannot also supply that
real certificate. This argument requires both sets
of odd local constraints and this rational angle.

## Rank of the scalar answer after all cancellations

Here the input is the actual shallow packet at
one fixed row, position and slope. Write
\[
 d=110731001,\quad q=6\cdot2^d,\quad K=2^{221461780},
 \quad N(a)=N_0+qa,\qquad 0\le a<K.
\]
These are the [unguarded labels](prime_norm_half_lottery_runs.md)
of exactly 100 million digits. Let \(C(a)\) be
the parity of the full signed count. Choose the
binary split \(a=u+2^r z,\ r=31268631\).
We exhibit an identity minor of the matrix
\(C(u+2^r z)\) of size greater than \(2^{879580}\).
Every entry in the minor is a unit at every
screening prime through \(2^{22}+1\). Therefore
arbitrarily filling the discarded cells cannot
remove the bound.

For a label seven modulo 24, the number of signed
representations is \(\frac12\sum_{b\mid N}\chi_{-3}(b)\).
An inert prime to odd exponent gives zero. Otherwise
the divisor sum is the product of \(1+\nu_p(N)\)
over split primes. In particular two distinct
valuation-one prime divisors force even parity.
A label \(p_* f^2\) with \(p_*=2^{31}-1\) and
\(p_*\nmid f\) has odd parity. Here \(p_*\) is
the known Mersenne prime, split and seven modulo 24.
These composite marks serve only as exact controls
for the scalar function.

### Row construction

Let \(W\) be the product of the primes from five
through \(2^{22}+1\), and let \(P\) be the product
of \(J=880000\) distinct primes \(p_j\) between
\(2^{24}\) and \(2^{26}\). There is no need to
generate them. Write \(\theta_2(x)=\sum_{p\le x}\log_2p\).
The central binomial bound gives
\(\theta_2(x)\le2x+\lceil\log_2 x\rceil\) at integers
by iterating \(\theta_2(x)\le x+\theta_2(\lceil x/2\rceil)\).
At powers of two it gives \(2x-2\).
Thus \(\log_2W<2^{23}+23\).
For \(x=2^{25},2^{26}\), the logarithm of
\(\binom{x}{x/2}\) is at least \(x-\log_2(x+1)\).
Primes through \(\sqrt x\) contribute at most
\(\sqrt x\log_2 x\), by the factorial valuations.
Larger primes through \(x/3\) contribute at most
\(\theta_2(\lfloor x/3\rfloor)\), and those in
\((x/3,x/2]\) contribute zero. Charging at most
\(\log_2 x\) per remaining prime gives conservative
counts of 441,595 and 852,172 on the two dyadic
intervals. Hence the supply suffices and
\(WP<2^r\).

For every binary word \(b\) with weight \(J/2\),
choose one row by the simultaneous congruences
\[
 u_b=0\bmod W,\qquad q u_b=p_* b_j\bmod p_j,
                       \qquad 0\le u_b<WP .
\]
The rows are distinct. In column \(z_b\) arrange
that \(N(u_b+2^r z_b)\) is a unit modulo \(W\)
and equals \(p_*\bmod P\). Every cross in that
column also survives the screen. For another word
\(b'\) and every \(j\) with \(b_j=1,\ b'_j=0\),
the cross at row \(u_{b'}\) vanishes modulo \(p_j\).

### Unconditional diagonal choices

There is a root \(f_0\) of \(p_*f_0^2=N_0\bmod q\).
The ratio is one modulo eight and one modulo three,
so ordinary square lifting gives a solution. Set
\(f=f_0+(q/2)y\). Then
\[
 a(f)=(p_*f^2-N_0)/q
     =a(f_0)+p_*f_0y+p_*(q/4)y^2.
\]
The difference quotients are odd. Thus the required
\(a(f)=u_b\bmod 2^r\) specifies one \(y\) class.
The positive \(f\) interval giving \(0\le a(f)<K\)
has length greater than \(qK/2^k\), since
\(N_0+qK<2^{2k-33}\) and \(p_*<2^{31}\).
In \(y\) this gives width greater than \(2^{k-d-58}\).

Require also \(f=1\bmod p_*P\) and \(f=1\) at
all primes from five through \(2^{16}\). All these
are independent linear residue conditions on \(y\)
at odd primes. The small product costs less than
\(2^{17}\) bits. The remaining progression has
length \(L>2^{1085624}\) after allowing boundary
rounding. On it avoid divisors at the remaining
primes of \(W\). For \(j=16,\ldots,21\) the sum
of reciprocals over \((2^j,2^{j+1}]\) is at most
\(2/j\) by the central binomial bound. The combined
loss is at most \(12/16\) plus the possible upper
endpoint and less than \(10^{-6}\) for rounding.
More than .24 of the choices survive. A surviving
choice gives a column by \(z_b=(a(f)-u_b)/2^r\).
Its diagonal is odd.

### Genuine prime diagonals under Dirichlet GRH

Alternatively directly require
\(N(u_b+2^r z_b)=p_*\bmod P\). The admissible \(z_b\)
form a progression with at least \(2^{k+1216728}\)
terms. Its label step is \(q2^r P\), and the
specified class is a unit. The [two-endpoint GRH
estimate](quadratic_line_radius_strip_grh.md) used
on the packet applies with this enlarged modulus.
The error in the count is below \(2^{k+29}\).
The main term per position is at least
\(3/\log(2^{2k})\) up to the endpoint rounding,
since the modulus contains two and three. A fraction
greater than \(2^{-27}\) therefore gives genuine
prime diagonals. Every such diagonal passes \(W\).
This is a supply argument only. Finding the prime
column efficiently would already solve the search.

### Bounding the crossed entries

Choose a column independently on each of the
corresponding progressions before conditioning
on survival or primality. At each forced \(p_j\)
there is exactly one bad lift modulo \(p_j\)
of the remaining progression index for which the
cross is divisible by \(p_j^2\). For square diagonals,
\(f\) varies with step divisible by \(p_j\) exactly
once and \(2p_*f\) is a unit there. For prime
diagonals the label step has precisely one such
factor. Lifts at distinct primes are independent
congruence conditions by CRT, with at most \(1/L\)
rounding error for any one simultaneous class.

If \(l\) coordinates go from one to zero, at
least \(l-1\) bad lifts must occur for the cross
to be odd. Its probability is therefore at most
\[
           l(2^{-24(l-1)}+1/L).
\]
Write \(w=J/2\). There are \(\binom wl^2\) other
words at this distance. The expected number of
odd crosses out of a column, before conditioning,
is at most
\[
 \begin{aligned}
 B_0&=w^2\exp(J/4096)+1 .
 \end{aligned}
\]
Indeed \(l\binom wl^2\le w^2 w^{2l-2}/((l-1)!)^2\),
and the sum of the squared terms of an exponential
series is at most the square of its sum. The total
rounding cost is bounded by \(w2^J/L<1\).

Conditioning costs a factor \(c=1/.24\) or \(2^{27}\)
respectively. Some choice of columns gives a graph
on the words with average degree at most \(2cB_0\),
joining two words if either cross is odd. A random
ordering retaining each vertex earlier than all its
neighbors gives an independent set of size at least
\(\binom Jw/(1+2cB_0)\) by convexity. Its columns
are necessarily distinct, since a repeated column
would give an odd cross. This is the claimed identity
minor. The lower bounds on its logarithm from the
[directed arithmetic](prime_norm_half_lottery_trace.py)
are 879,629.74 and 879,604.80 respectively.

Consequently any exact expression for the scalar bit
as \(\sum_{j=1}^D L_j(u)R_j(z)\) over a field has
\(D>2^{879580}\), including when only required on the
screened inputs. The proof is worst case. The
constructed minor can be an extremely small fraction
of the actual packet law. It does not rule out
distributional approximations with a justified loss,
or a computation using both halves jointly.

## Further test before the last replay

Allow an arbitrary integral result after division
by a common power of two on the entire screened
minor. Try to read bit \(b\) above that division,
with no promise on the intervening bits. Predict
binary rank at most \(\binom{D+2^b}{2^b}\) for a
separated input of rational rank \(D\). Check
the claim by explicit multivariate binomial
differences and direct binary elimination for
\(D=1,2,3,4,\ b=0,1,2,3\). Include negative
integers and rational factors whose individual
entries have denominators. Require a rank increase
from at least one carry bit. Use seed 171 and
verify the physical comparison to a full 365-day
one-bit stream at 320 decimal GB/s through bit 15.

### Which carries can evade the rank test?

Suppose a matrix over \(\mathbb Q_2\) has rank
at most \(D\) on the rectangular minor just proved.
Allow division by an arbitrary common power of two,
provided every resulting entry there is integral.
This does not change its rank. The integral matrix
has a factorization with at most \(D\) coordinates
over \(\mathbb Z_2\) by Smith reduction. Thus even
if the original terms have denominators, one can
write the divided entries as
\(\sum_{j=1}^D x_j(u)y_j(z)\) with integral factors
on this minor.

Read bit \(b\) of that sum, counting from zero.
Lucas and continuity give
\[
 [\text{bit }b]\left(\sum_j x_j y_j\right)
       \equiv\binom{\sum_j x_j y_j}{2^b}\pmod2 .
\]
For fixed \(y\), this is an integer-valued polynomial
in \(x\) of total degree at most \(2^b\) before
reduction. Expand in the multivariate binomial
basis. All coefficients are integral by forward
differences at zero. The resulting binary matrix
has rank at most
\[
                        \binom{D+2^b}{2^b}.               \tag{5}
\]
For \(b=0\), reduction alone cannot increase rank
above \(D\). For positive \(b\), intervening
uncontrolled bits can increase it substantially.

As a generous explicit traversal price set
\(D=320\cdot10^9\cdot8\cdot365\cdot86400\), a
whole year of one bit per component at 320 GB/s.
For \(v=2^b\) the logarithm of (5) lies between
\(v\log_2(D/v)\) and \(v\log_2(e(D+v)/v)\) by
the elementary factorial bounds. At bit 14 the
upper end is 877,731.39, below 879,580. Thus
even with arbitrary exact division, a single
separated sum at this width cannot give the
screened parity via any fixed bit through 14.
At bit 15 even the lower end for the **ceiling**
is 1,675,420.54. This comparison stops deciding
the question there. No useful construction at
bit 15 follows from the upper bound.

In particular a low-rank description of all
initial samples of a trace has to pay for their
combined rank. For fixed \(s,n,h,\gamma\), the
trace is a linear functional of those samples,
so their ranks add as an upper bound before
division and extraction. This permits cancellation
and arbitrary exact common division. It leaves
methods with costly joint samples, implicit
summation, adaptive bits, several interacting
results or a different input cut outside its scope.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_trace.py
~~~

* On 361 labels and 722 branch orbits the exact
  enumeration found 327 sites, 58 branches with
  multiple sites and 129 odd labels. Independent
  positive norm counts matched. All 184,110 nodes
  and 91,694 sibling pairs passed, including 99
  nonempty nodes of even count. The first lift
  had 92,089 spurious roots. With zero through nine
  further bits the counts of incorrect **label
  parities** were 129, 129, 176, 177, 184, 183,
  187, 137, 95, 0. At eight bits there were still
  187 false roots. The modular answer alone fails.
* The [replay](prime_norm_half_lottery_trace.py)
  checked 38,100 power samples, 126 complete
  spectra and 5,670 minors, 498 with repeated
  nodes. The 804 leading columns obeyed (2)–(3)
  at the specified first-bit precisions. All 162
  stable traces through 64 bits agreed with
  repeated squaring. At one depth earlier than
  the sharp general threshold, 26 of 54 differed,
  exactly at the predicted bit. All 168 real
  angle products passed.
* On the first square panel the two signed count
  columns were \((3,0),(0,3)\), and after screening
  by five on the second they were \((1,0),(0,3)\).
  Both parity matrices are identities. The separate
  four-prime controls gave 36 single bad-lift checks,
  14 crosses with at least two valuation-one
  divisors, all even, and 76 with fewer, two odd.
  Four cases with multiple forced primes lost the
  two-valuation guarantee. On the complete 32 by
  32 split at step 96 the two branches and combined
  answer had ranks 31, 31 and 31. Setting entries
  divisible by 5, 7 or 11 to zero gave 30, 31 and 32.
  This small screen uses zero filling. The physical
  proof keeps every entry of its minor.
* All 4,620 rationally scaled entries, 887 Pascal
  coefficients and 16 bit-extraction matrices
  passed. Rank increased above the input dimension
  in 12 matrices. Six low-priority local invocations,
  including the first failed harness run, took
  **11.28 M4 CPU seconds**, 13.35 summed wall
  seconds and 62,537,728 bytes peak RSS. Final
  complete replay 3.00 CPU and 3.69 wall seconds.
  No GPU or cloud computation. Two prime-researchers
  contributed the trace, interpolation, sparse
  correction and anchor separation arguments.

### Discovery model

Keep the [two-packet law](prime_norm_half_lottery_runs.md)
with independently uniform starts and slopes,
1,024 rows and 32,767 slots each, zero prior
exclusions and the [optional charged screen](prime_norm_half_lottery_sharing.md).
Even the rank construction uses the short proof
depth only. It supplies no measured prime enrichment
and gives no independence assumption for labels
within a packet. Under Dirichlet GRH the eligible
fixed-slope anchor counts per position exceed
\(2^{221461753}\) and \(2^{166096735}\) at depths
110,731,001 and 166,096,019. The .52667404 and
.52470821 conditional floors require acquisition
within 15,375,589–17,368,916 or 16,448,608–18,109,703
seconds after input, 10,800 seconds setup, four
.001-second actions per position, bitmap and rank,
75 reserve days, one deterministic proof and its
independent signed replay. The two proof plans
respectively use 553,654,609 or 498,289,591 squares
and 996,578,221 or 830,483,167 linear operations
per path at .0066899224 and 0–.001 T4 seconds.
The missing acquisition includes all sample
construction, clipping, extra precision, failures,
substitutions and retries. Keep the [direct
projection](prime_near_precision.md) of **139,017–159,354
years for 50%** with one M4 thread and one T4 at
pilot prices with independent final survivors.

**Next experiment.** A rational function can
single out a small dyadic ball with very few
coefficients. For example
\(2^{2h}/(2^{2h}+2(x-c)^2)\) is integral at two
and reduces to the indicator of \(x=c\bmod2^h\).
This example presupposes the desired address.
Try a rational trace on the local conic, locating
the exceptional balls from its coefficients alone.
Test whether residues from any regular parts
survive the trace, and whether the observed
denominator classes can be obtained from the
label without knowing the integer root. Charge
isolation of all close roots, including poles just
outside the dyadic domain, their coefficient heights
and any lifting to the real cut.





