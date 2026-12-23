# Sine signatures, the signs lost by folding and paired prefix sums

## Protocol · 2026-12-20

Use the [odd-carry calculation](prime_norm_half_lottery_toggles.md),
the [two packet plans](prime_norm_half_lottery_runs.md) and the
same charged screen. The target of this experiment is one
intermediate bit. Absolute correctness is required on the
prescribed inputs. An exact improvement must include the
cost of forming every index, crossing a real boundary and
computing any reference factor.

Let \(d\ge2,\ m=2^d,\ h=2d+1,\ N=2m,\ M=mN\). Put
\(a(v)=6v^2-v,\ g(t)=8t^2+3t,\ \Phi_T(t)=a^{-1}(T-g(t))\)
on the 2-adic integers. The working target is
\(T_h=(M/2-1)/3\), with other odd targets as controls.
For \(0\le r<m,\ t_r=-M/2+r\), define
\[
 \begin{split}
 b_r&=\left\lfloor(\Phi_T(t_r)+M/2)/m\right\rfloor\bmod2N,\\
 D_r&=-(16t_r+3)/(12\Phi_T(t_r)-1),\\
 a_r&=D_r+N\bmod2N,\qquad s_r=-1/a_r\bmod2N .
 \end{split}
\]
A floor by a dyadic factor on a 2-adic input removes
the least nonnegative residue before division.
Use least nonnegative residues for the indices.
The previous result for the calibration bit is
\[
 A_2=\sum_{r<m}\sum_{j=1}^{b_r}\lfloor s_r j/N\rfloor\bmod2
     =1_{\{\mathcal P<0\}},\qquad
 \mathcal P=\prod_{r<m}\prod_{j=1}^{b_r}2\sin((2s_rj+1)\theta),
 \quad\theta=\pi/(2N).                                        \tag{1}
\]
The slopes \(s_r\) run through all residues one modulo
four modulo \(2N\) and \(\sum b_r\) is odd.

1. Remove one known positive factor. Give the algorithm
   either the first positive angle or the best possible
   angle chosen after seeing all multiplicities. Test
   whether folding the odd angles, removing squares
   and using duplication allow descent of the sign data.
   Retain the reflection signs. Measure both the number
   of unpaired classes after the first step and the
   dimension of the space of cyclic translates of the
   conjugate signs. Compare with exact integer residues.
   Test whether keeping all the positive multiplicities
   suffices to distinguish the original signs.
2. Obtain the multiplicities directly from the conic
   instead of listing all factors. Fold to each smaller
   dyadic width. Compare with a direct root table and
   with a recursion using smaller targets. At the
   prescribed targets try to recover calibration bits
   for earlier depths from the same multiplicities.
   Test if a common choice of reference can match all
   central tests and also the noncentral ones. Check
   which steps still need the signs we set out to find.
3. Pair the prefixes \(r,r+m/2\) before taking floor
   sums. Keep the extra slope bit before division by
   two. Measure the number of distinct remaining
   endpoints, length after deleting complete periods,
   and any parity terms that can be obtained directly
   by the [analytic means](prime_norm_half_lottery_prefixes.md).
   Look for a further grouping. Require the actual
   scalar bit, with a count of calls and their precision.
4. Test the whole calculation against the discovery
   budget including the remaining calibration, final
   acquisition, proof and independent replay. A change
   to the per-candidate odds requires a separate prime
   experiment. No prime predictor or large label test.

### Local controls

Use one low-priority M4 thread. Test all \(T=1\bmod4\)
in \([0,M)\) for \(h=5,7,9,11\), then \(T_h\), 1, 5,
\(-7\), 13 and \(T_h+4\) at \(h=13,15,17\).
Use the vertical and horizontal centered cuts on
every input. Check (1), the paired formula and the
unfolded multiplicities before exploring normalizations.
Find the first collisions in the equal-depth data.
Use the prescribed targets through \(h=23\) for the
larger folded examples. Keep any extra cases separate.
Use no fitted corrections. Reject an exact shortcut
after a single failed check. Report the scaling
assumptions separately from the finite data.

### Supplement before the local replay

Treat the prescribed targets as successive approximations
to the single 2-adic target \(-1/3\). Test whether one
binary series for its root supplies the folded profiles and
isolates the calibration bit. Check complete small root
tables, the central cuts and all section masks at small
widths. Try to close the resulting family of subsequences
under repeated even and odd extraction. For a putative
finite recurrence, test independence of a finite set of
translated sections using complete additive sums. For
equal strides try an explicit derivative determinant
and bound its inverse using minors. Verify the determinant
and inverse bounds with exact integer arithmetic at small
depths. Check uniformity **within one fixed input** using
aligned blocks at the two actual depths, including the
effect of the centered origin. An exact missing-bit
predictor on a block fails if every pattern occurs.
This is a structural test of the intermediate carry word.
It cannot assign a probability of primality.

## What survives reflection and duplication?

Write \(u_r=(\Phi_T(t_r)+M/2)\bmod m\) and
\(X(t)=\lfloor(\Phi_T(t)+M/2)/M\rfloor\). The
[affine lift, equation (7)](prime_norm_half_lottery_toggles.md)
gives
\[
 X(t_r+mx)\equiv\lfloor(a_rx+b_r)/N\rfloor\pmod2.
\]
Let \(F_H(x)\) be the parity of the number of factors
with \(s_r j=x\bmod H\), for \(2\le H\mid 2N\).
Directly from \(j=-a_rx\bmod H\),
\[
 F_H(x)=\sum_{r<m}
 \left(\left\lfloor\frac{a_rx+b_r}H\right\rfloor
       -\left\lfloor\frac{a_rx}H\right\rfloor\right)\pmod2 .
                                                               \tag{2}
\]
The second sum vanishes for \(H\mid N\). Pair the
slopes \(a,a+N\), leaving \(m/2\) copies of
\(Nx/H\) modulo two. In particular \(F_N(x)\)
is the parity of the block of \(m\) consecutive
\(X\)'s starting at \(-M/2+mx\). Folding adds
all entries at the same residue. At \(2N\) retain
both sums. The upper half of that histogram
gives the original sign by summation.

Let \(w=\#\{r:b_r\ge N\}\). Moving \(T\) by \(M\)
moves its root by \(-M\bmod4M\), since the
derivative of \(a\) is \(-1\bmod4\). The slopes
stay fixed and \(b_r\) gains or loses \(N\).
Each complete ramp adds or removes one copy
of each absolute factor indexed modulo \(N\).
Their product is 2 by evaluating \(z^N+1\) at
one and taking absolute values. Meanwhile
\(\binom{X+1}2-\binom X2=X\) and the sum of
the \(X\)'s is odd by (2) and the odd factor count.
Thus
\[
          \mathcal P(T+M)=-2^{m-2w}\mathcal P(T).
                                                               \tag{3}
\]
At \(h=17,\ T=21845\), \(w=128=m/2\). The two
products have **132,731 factors each, identical
absolute multiplicities even before reflection,
and opposite signs**. This tests a decoder on lifted
targets. On the canonical \(T=1\bmod4\) panels
through \(h=11\) every binary reflected vector
within a depth was distinct. After one further
fold, \(h=5,\ T=5,17\) give the same vector
\(z\) and signs \(+,-\).

### The exact signature criterion

Put \(\zeta=\exp(i\theta)\), \(\sigma(\zeta)=\zeta^5\),
\(X_i=\sigma^i(2\sin\theta)\). In this section a
subscript on \(X\) denotes a conjugate. The real
field has cyclic degree \(N\), with a unique
subfield \(K_q\) of each degree \(q\mid N\).
Indeed \(5\) generates the units one modulo four
by successive doubling of the order, and complex
conjugation accounts for the other coset. Also
\(\sigma\) fixes \(i=\sqrt{-1}\) and \(X_{i+m}=-X_i\).
Index reflected magnitudes by \(0\le c<m\) and set
\[
 y_c=((5^c\bmod 2N)-1)/2,\qquad
 E_c=F_N(y_c)+F_N(-1-y_c),\qquad E=\sum_c E_c z^c
\]
using least nonnegative residues. The two arguments
give the same positive sine. Reduction of the
angle modulo \(2H\) gives the identical formula
for the fold to \(H/2\) classes using \(F_H\).

Let \(B=\sum b_r\) and choose any positive reference
\(|X_a|\). Divide by \(|X_a|^B\) to keep total exponent
zero while removing its class once modulo squares.
Write \(Q=\mathcal P/|X_a|^B\) and
\(v=\operatorname{ord}_{1+z}(E+z^a)\), capped at \(m\).
Use the binary cyclic word of negative signs over the
\(N\) real embeddings. Its rank means the dimension
of the span of its cyclic shifts.

* The word for \(X_0\) has order \(m-1\). Its half
  shift complements it, so multiplying by
  \(1+z^m=(1+z)^m\) gives the all-ones word of
  order \(N-1\). Conjugates shift the word and
  an overall minus sign adds the all-ones word.
  Thus for \(v<m\) the rank of \(Q\) is exactly
  \(m+1-v\). Reversing shift direction preserves
  order at one. For \(v=m\) the word is constant.
* For \(q\mid m,\ q<m\),
  \[
          Q\in K_q^\times (K_m^\times)^2
          \quad\Longleftrightarrow\quad v\ge m-q+1.           \tag{4}
  \]
  Necessity follows from sign period dividing \(q\).
  For sufficiency \(E+z^a\) consists of copies of
  a length-\(q\) block of even weight, since the
  repetition factor has order \(m-q\). Use its
  zero-one entries as integer exponents. The product
  is fixed by \(\sigma^q\), including the wrap sign.
  Subtracting these exponents from the normalized
  ones leaves \(2n_i\). The sum of the \(n_i\) is
  even since the block has even weight and repeats
  an even number of times. The square root is fixed
  by \(\sigma^m\). Include any global sign in \(K_q\).
* Duplication pairs classes \(c,c+m/2\) since their
  magnitudes are \(2|\sin u|,2|\cos u|\). After
  removing squares, the unpaired count is the weight
  of \(E+z^a\) folded to \(m/2\). The optimum is the
  folded weight of \(E\) minus one. Even when this is
  zero, (4) requires the extra block parity check.

Exact membership in \(K_q\) requires the **integer**
exponents of \(Q\) to be \(q\)-periodic. Indeed a
product of the first \(m\) conjugates equal to
\(\pm1\) has constant sign word and hence all
exponents even by the rank argument. Taking square
roots repeatedly forces all exponents to vanish.
Apply this to \(\sigma^q(Q)/Q\). Conversely a periodic
integer vector of sum zero has block sum zero.

At every prescribed depth \(d\ge2\), some \(b_r\ge3\),
so at least two magnitude classes occur. To prove this,
put \(v'=u_r+mb_r\). The centered substitution gives
\(a(v')+g(r)=T_h+M\bmod 2M\). If \(b_r\le2\)
then \(0\le v'<3m\), so for some \(0\le k\le15\)
\[
       (12v'-1)^2=(56+96k)4^d-7-24g(r).
\]
The bounds follow from nonnegativity and
\(a(v')+g(r)<62m^2\). In order of \(d\bmod30\)
starting at zero, take
~~~text
3 6 2 0 1 2 1 1 2 0 1 5 0 1 5 1 0 0 2 2 2 0 7 2 0 2 5 5 0 5
~~~
as \(r\). These fit even the first allowed depths.
For each of the 480 cases the right side is a
nonsquare modulo at least one of \(11,13,31,61\),
all with \(4^{30}=1\) in their residue fields.
Three successive \(j\)'s give distinct residues
modulo \(N\), and at most two per magnitude.
Consequently normalization leaves exactly one
negative exponent, ruling out every proper period.
The exact degree of \(Q\) is \(m\) for every choice
of reference. This degree statement allows a cheap
algorithm for a single sign in principle.

## Pairing two prefixes at a time

Use a prime on a row quantity for its sibling at
\(r+m/2\), \(0\le r<m/2\). Lift \(a_r=D_r+N\)
**modulo \(4N\)** before dividing by two. Set
\(e=1_{\{u_r\ge m/2\}}\). Then \(a'=a+N,\ s'=s+N\)
modulo \(2N\) by the exact valuation of slope
differences in (7) of the earlier note, and
\[
 \begin{split}
 \delta=b'-b&=(a-1)/2+m/2+2m(t_r\bmod2)+e\pmod{2N},\\
 s\delta&=((2e-1)s-1)/2+m/2\pmod N.                          \tag{5}
 \end{split}
\]
Indeed the root displacement divided by \(m/2\)
is odd, say \(w_0\). It equals
\(D_r-m(3w_0^2+4)/(12\Phi_T-1)\), hence equals
\(D_r+m(3+4(t_r\bmod2))\bmod8m\). Removing the
low digit adds the carry \(e\). The second identity
uses \(as=-1\bmod2N\) and \(s=1\bmod4\).

A full length \(2N\) sweep has even floor parity,
by permutation modulo \(2N\). The two rows in (1)
therefore cost one interval
\[
     \sum_{j=b+1}^{b+\delta}\lfloor sj/N\rfloor+
                         \binom{b'+1}2\pmod2,                  \tag{6}
\]
using \(0\le\delta<2N\). The last term pays for the
slope change. This halves the number of Euclidean
sums for (1) alone. The \(m/2\) slopes modulo \(N\)
are all three modulo four, so the \(\delta\bmod m\)
select one member per pair \(\{2j+1,2j+2\}\bmod m\).
Their total distances to \(m\mathbb Z\) lie within
\(m/2\) of \(m^2/8\) by averaging in each pair.
Even giving away all half sweeps, enumerating the
residual terms individually costs quadratic work.
The Euclidean implementation still takes \(m/2\)
prefix groups of \(O(h)\)-bit operations.

## One binary series for all prescribed targets

Use the 2-adic function \(f=\Phi_{-1/3}\), its bits
\(B_j(t)=\operatorname{bit}_j f(t)\) numbered from
zero, and the masks
\[
 \mu_p(t)=1+B_p(t),\quad 0\le t<2^p,\quad p\ge1.
\]
All mask sums below are binary. Both \(a\) and \(g\)
permute every dyadic residue ring by the odd
difference quotient. The inverse defining \(f\) has
a convergent integral Taylor expansion at every
integer, with coefficient valuations at least \(j-1\)
at degree \(j\ge1\). This follows by solving the
quadratic successively, since its linearized
denominator is odd, its quadratic coefficient even
and the input quadratic coefficient divisible by eight.
Also \(f' = -1\bmod4\). Hence
\(f(t+2^k)=f(t)-2^k\bmod2^{k+2}\) for \(k\ge1\).
Subtracting one unit at bit \(k\) shows that
\(\mu_{k+1}\) folds to \(\mu_k\). At \(p=1\) the
mask has odd weight. Thus the polynomials with
coefficients \(\mu_p(t)\) in \(z\) define one series
\[
    \mu=\sum_{i\ge0}e_i\tau^i,\qquad \tau=1+z,\qquad
    z^{2^p}+1=\tau^{2^p},\qquad e_0=1.                        \tag{7}
\]

Write \(P_j\) for the sum of \(B_{j+1}\) on
\([0,2^j)\), and \(C_j\) for the sum on the
centered interval \([-2^{j-1},2^{j-1})\). Then
\[
 P_j=1+e_{2^j},\qquad C_j=1+P_j+P_{j-1}
                      =1+e_{2^j}+e_{2^{j-1}}\quad(j\ge2).
                                                               \tag{8}
\]
The coefficient \(e_{2^j}\) sums the upper half
of \(\mu_{j+1}\) by Lucas' theorem. Replacing
negative inputs by their translates by \(2^j\)
changes the sum by the upper half of \(B_j\),
of parity \(1+P_{j-1}\).

At \(T_h\), Taylor expansion in the target gives
\[
 \Phi_{T_h}(t)+M/2=f(t)+
 \begin{cases}
       3M & f(t)\text{ even},\\
       M  & f(t)\text{ odd}
 \end{cases}\pmod{4M}.
\]
The linear displacement is \(M/(6(12f-1))\).
Consequently \(X\bmod2=1+B_h(t)\), while
\(\binom{X+1}2\bmod2=B_{h+1}(t)+(f(t)\bmod2)\).
The low parity sums to zero, giving
\[
  \boxed{A_2=C_h=1+e_{2^h}+e_{2^{h-1}}}.
                                                               \tag{9}
\]
The entire sibling correction in (6) is
\(e_{3m/2}\). Indeed \(b_r\bmod4=\lfloor f(r)/m\rfloor\bmod4\)
as \(m^2\) is a multiple of \(4m\).
On the upper half of \(r<m\) sum \(B_d+B_{d+1}\).
This equals the sum of \(1+B_{d+1}(r+m)\)
there, which is the upper quarter of \(\mu_{d+1}\).
Thus the correction is another isolated coefficient.

### Which profiles are determined?

For \(H=2^j\mid N,\ H\ge2\) group the mask
\(\mu_{d+j}\) into consecutive blocks of \(m\).
The polynomial of block parities in \(z\) equals
\(\sum_{i<H}e_{mi}\tau^i\), since
\(\binom{mx+r}{mi}=\binom xi\bmod2\). It gives
\(F_H\) after a cyclic shift of \(N/2\bmod H\).
Indeed centering the input shifts by half a period,
and wrapping a whole period complements all \(m\)
bits together. The sum of \(F_H\) on
\([-H/4,H/4)\bmod H\), for \(H\ge4\), is
\(C_{d+j-1}+1_{\{H=N\}}\). The set is reflection
invariant so this sum is available from \(E\).
These tests alone always match a unique single
reference. At each doubling of \(H\) the two lifts
of an angle differ by \(H/2\) in the position index
and exactly one lies in the central half. On the
seven prescribed panels through \(h=17\) the full
vector matched that reference only at 5 and 7.

There is also a recursion across depths. Write
\(F^{(h)}=F_N\), let \(c=2^\ell,\ c^2\mid N\),
\(h'=h-2\ell\ge5,\ N'=N/c\). Use \(T'=T-T_h+T_{h'}\)
at the smaller depth. Then
\[
 \bigoplus_{k<c^2} F^{(h)}(x+kN/c^2)=
 \bigoplus_{i<c}F^{(h')}(cx+N'/2+i)\qquad(\ell\ge1).          \tag{10}
\]
The preceding mask argument works with \(f\)
replaced by \(\Phi_{-1/3+T-T_h}\) for both targets.
Fold through \(2\ell\) successive bits. The larger
origin is zero in the smaller period and each old
block is \(c\) of the new ones. This proves (10).
It computes projections, leaving their separate
lifts unresolved.

### A limit on recurrences for the complete profiles

Define a section by taking the subsequence
\(e_{2^d j+a}\) as coefficients in \(\tau\), for
\(0\le a<2^d\). For each \(0\le r<2^d\) write
\[
 f_{d,r}(y)=
 \frac{f(r+2^d y)-(f(r)\bmod 2^d)}{2^d}.
\]
At precision \(\tau^{2^p}\) the coefficient of
\(z^y\) in this section is
\[
   \bigoplus_{r<2^d}\binom r a
                 (1+\operatorname{bit}_p f_{d,r}(y)).          \tag{11}
\]
This follows from Lucas' theorem as in the block
calculation. The matrix in \(a,r\) is invertible.

For any fixed finite set of distinct such sections,
their series are linearly independent over
\(\mathbb F_2(\tau)\). Here are details of the
limiting argument. Put
\(q(t)=(12f(t)-1)^2=-7-72t-192t^2\).
For any finite list of distinct affine arguments
\(t_i=r_i+2^{d_i}(y+b_i)\), \(b_i\) fixed integers,
the polynomials \(q(t_i)\) have disjoint pairs of
nonreal roots. The imaginary part fixes \(d_i\),
then the real part fixes \(r_i+2^{d_i}b_i\).
Their square classes over the rational function
field are independent by simple zeros. Thus no
nontrivial integer combination of \(1\) and
\(g_i=f'(t_i)=-(16t_i+3)/(12f(t_i)-1)\) vanishes
identically, by flipping one square root at a time.

Take \(y\) uniform modulo \(2^{p+1}\). The vector
of \(y\) and all the \(f_{d_i,r_i}(y+b_i)\), reduced
to least residues and scaled by \(2^{-(p+1)}\), tends
in distribution to uniform on the unit cube.
For each nonzero integer frequency, split the
complete character sum into low and high halves
of the input bits. Taylor expansion is linear in
the high part modulo \(2^{p+1}\). Its sum vanishes
unless the derivative of the phase is divisible
by \(2^{\lfloor(p+1)/2\rfloor}\). The exceptional
proportion tends to zero since the derivative is
a nonzero restricted analytic function on the
2-adic integers and has finitely many zeros.
Apply the Fourier criterion for equidistribution.
Conditioning on the first half of \(y\) is allowed
by the same limit.

Clear denominators in a putative relation and expand
the polynomial multipliers in \(z\). Their monomials
are fixed shifts of (11), with negligible boundary
wraps. The Pascal matrices at each depth and shift
make the resulting binary combination nonempty.
The preceding limit gives parity one on a proportion
tending to one half, contradicting vanishing. The
same reasoning gives all patterns for finitely many
distinct shifted section masks. In particular the
whole series has no finite binary section automaton
and is transcendental by Christol's theorem. This
leaves open a special recurrence just for (9).

## How much can nearby carry bits predict at the actual depths?

For one prescribed input choose an aligned block
uniformly in its centered address interval. For both
\(h=110730997\) and \(166096015\), the distribution
of the **4,096 consecutive low carry bits** in a
block of that length has total variation distance
below \(2^{-121}\) from uniform. Every 4,096-bit
pattern occurs. More generally, in blocks of 8,192
bits every pattern on any fixed 7,000 positions occurs
at the smaller depth, and every full pattern occurs
at the larger depth. These are statements about
varying the address within a fixed input. The
calibration bit is a sum over the whole input.

### A determinant with known valuation

Use \(s=2^d\) as a freely chosen block length in
this section. Take \(L\) distinct integer offsets
\(r_i\) and \(g_i(y)=f'(sy+r_i)\). Write \(\nu\)
for 2-adic valuation, \(w(j)\) for population count,
\(C=L(L-1)/2\) and \(S=\sum_{j<L}w(j)\) starting
at zero. For every 2-adic integer \(y\), the matrix
\(W_{ji}=g_i^{(j)}(y)/j!\), \(1\le j\le L\), satisfies
\[
 \nu(\det W)=d(C+L)+2L-\nu(L!)+4C+S+
                          \sum_{a<b}\nu(r_a-r_b).              \tag{12}
\]
Every inverse entry has valuation at least \(-K\), with
\[
 K=dL+2+4(L-1)+\max_{j<L}w(j)+
                    \max_i\sum_{k\ne i}\nu(r_i-r_k).
\]
For offsets in \([0,s)\) one may take
\(K=(d+4)L+s-3\), since the last sum is bounded by
\(\nu((s-1)!)=s-1-d\) by comparing with the full grid
and using integrality of the corresponding binomial.

To prove (12), differentiate to get
\(f''(t)=4q(t)^{-3/2}\) with the branch already fixed.
Fix \(t=sy\). Set
\[
 \phi(x)=(q(t+x/4)/q(t))^{-3/2}
        =(1-2ax-4cx^2)^{-3/2},\quad
 a=3(16t+3)/q(t),\quad c=3/q(t).
\]
Both parameters are units. Start with the coefficient
matrix of \(H(z,w)=\phi(z+w)\). In each variable
apply the triangular operation with diagonal one
\[
       A(z)\longmapsto (1+2az)^{-3/2}A(z/(1+2az)).
\]
It yields
\[
 G(z,w)=
 \left(1-4a^2zw-
 \frac{4c(z+w+4azw)^2}{(1+2az)(1+2aw)}\right)^{-3/2}.
\]
Using the first subtractand alone gives diagonal
valuation \(w(i)\) at index \(i\). For \(\alpha\)
copies of that term and \(k\ge1\) of the second,
the binomial and powers of four give valuation
\(w(\alpha)+w(k)\) by the factorial valuation
formula. Choose \(l,b,e\) copies of \(z,w,4azw\)
in the power \(2k\), and degrees \(u,v\) from
the two denominators. The new lower bound is
\[
 w(\alpha)+w(l)+w(b)+w(e)+2e+u+v
\]
since \(w(2k)=w(k)\). At \(i=\alpha+l+e+u\),
\(j=\alpha+b+e+v\), this is at least both \(w(i)\)
and \(w(j)\) by subadditivity. It strictly exceeds
their average since \(l+b+e>0\). Thus the leading
\(L\)-square determinant has valuation \(S\), with
a unique lowest term. Every minor has valuation at
least the sum of population counts of its row indices.

Pass to \(G(4z,4w)\). Minors gain twice the sum of
all row and column indices. Undo the triangular
operations with the factor \((1-8az)^{-3/2}\)
and argument \(z/(1-8az)\). Each downward step
of distance \(k>0\) in the coefficient matrix has
valuation \(2k-\nu(k!)>0\). By the minor product
formula the first \(L\) rows of \(H(4z,4w)\) have
leading minor of valuation \(4C+S\), with every
other column choice strictly higher. These valuations
grow with the column sum, since a downward step
also costs at least its distance.

Evaluate the second variable at the \(r_i\).
Every determinant of monomials is the Vandermonde
times an integral polynomial, and the leading set
of powers gives the Vandermonde itself. This proves
the valuation for the first \(L\) divided derivatives
of \(q^{-3/2}\) starting at order zero, since the
common scale is a unit. In \(W\) row \(j\) contributes
the additional factor \(4s^j/j\). This gives (12).
For a cofactor, the surviving rows under triangular
undo still come from \(0,\ldots,L-1\), losing at
most \(\max w(j)\) from \(S\). The two index sums
cost at least \(4\binom{L-1}2\), the Vandermonde
loses only the omitted differences, and the removed
row factor has valuation at most \(dL+2\).
Dividing by the determinant proves the inverse bound.

### Finite character sums

Take \(n=h-d+1,\ Q_0=2^n\). Use a phase
\[
 F(y)=k_0y+\sum_{i=1}^L k_i f_{d,r_i}(y),\qquad
 b=\left\lfloor\frac{n-K-2}{L+1}\right\rfloor ,
\]
with some section coefficient of valuation at most
one, and \(b\ge1\). The normalized complete character
sum modulo \(Q_0\) has magnitude at most
\[
                         (n+L)2^{-b}.                          \tag{13}
\]
A phase with only a nonzero linear frequency modulo
\(Q_0\) sums to zero directly.

Truncate \(F\) through degree \(n+L\), preserving
its values and divided derivatives modulo \(Q_0\)
by the Taylor bounds. Write \(P\) for the derivative
of the truncation. At every \(y\) some divided
derivative of \(P\) of order \(1,\ldots,L\) has
valuation at most \(K+1\) by (12) and the inverse
bound applied to the frequency vector. Remove for
each root \(\beta\) of \(P\) the ball
\(\nu(y-\beta)\ge b\), of measure at most \(2^{-b}\)
even for roots over an extension. On the rest put
\(t=\nu(P(y))\). The divided derivative of order
\(j\ge1\) has valuation strictly greater than
\(t-jb\), by expanding the product over roots.
Thus \(t<K+1+Lb\).

On each good stratum with this \(t\), translation
by \(2^u,\ u=n-1-t\ge b+1\), preserves all root
distances and permutes the stratum. Its linear
phase change is \(2^{n-1}\bmod2^n\). For \(j\ge2\)
the degree-\(j\) change has valuation strictly above
\(t+u+(j-1)(u-b)-\nu(j)\ge n-1\). Hence the
character flips sign. Only the removed balls
can contribute, proving (13).

### Aligned blocks and two quantitative tests

For \(0\le y<Q_0/2,\ 0\le r_i<s\) use
\(t_i=-M/2+sy+r_i\). Equations (7)–(9) and the
half-period translation give the actual carries
\[
 X(t_i)\bmod2=1+
    \operatorname{bit}_{n-1}\big(f_{d,r_i}(y)+Q_0/4\big).
                                                               \tag{14}
\]
The low residue of \(f(r_i)\) is smaller than \(s\)
and drops out. Each bit requirement is an interval
of length \(Q_0/2\) on the residue circle.

**Support.** On each desired half take four times
the normalized cyclic convolution of the indicator
of \([0,Q_0/4)\) with its reversal, translated to
the middle of the half. This nonnegative function
vanishes outside the half and has mean \(1/4\).
Its Fourier absolute sum is one because the
untranslated coefficients are nonnegative and the
peak is one. All nonzero frequencies have valuation
at most one by geometric summation. Include one
such factor for the required half of \(y\).
The average of the product is positive if
\(b-\lceil\log_2(n+L)\rceil-2(L+1)>0\) by (13).
The margins are 18,789 and 32,301 bits at
\(s=L=4096\), and 1,769 and 9,676 at
\(s=8192,L=7000\). For \(s=L=8192\) they are
\(-2916,3840\), leaving that stronger support
question open at the smaller depth.

**Total variation.** At \(s=L=4096\) add independent
shifts to the section values, with probabilities
\[
 \Pr(U=u)=\frac{1}{Q_0 J}
 \left|\sum_{j=0}^{J-1}\exp(2\pi i j u/Q_0)\right|^2,
                       \qquad J=2^{140}.
\]
For least absolute residues \(u\ne0\) the sine chord
gives probability at most \(Q_0/(4Ju^2)\).
Split at \(Q_0/J\) to obtain
\(\mathbb E|U|\le Q_0(1+\tfrac12\ln J)/J\).
On the conditioned half of \(y\), each section
permutes the residues modulo \(Q_0/2\) by the
odd difference quotient. The bit change indicator
is periodic modulo \(Q_0/2\), so the probability
of a change at fixed shift is \(2|u|/Q_0\).
Coupling costs at most \(L(2+\ln J)/J\) in total
variation.

The smoothed square-wave signs have only odd
frequencies of absolute value below \(J\).
For such \(k\), the unsmoothed absolute coefficient
is \(2/(Q_0|\sin(\pi k/Q_0)|)\), bounded by
\(2.002/(\pi |k|)\) at these depths. The smoothing
multipliers have magnitude at most one. Summing
over both signs of the odd frequencies gives
at most \(4.004(1+\tfrac12\ln J)/\pi<64\).
The conditional density of \(y\) has Fourier absolute
sum at most \(n+3<2^{28}\) by the sine chord.
Hence every nonempty Walsh coefficient of the
smoothed distribution is bounded by
\(2^{6L+28}(n+L)2^{-b}\) using (13). Cauchy–Schwarz
and Parseval cost at most \(2^{L/2}\) more for
total variation. With \(K=69629\), the respective
\(b\)'s are 27,010 and 40,523. The resulting bounds
are at most \(2^{-331}\) and \(2^{-13843}\).
Adding the coupling cost gives **less than
\(2^{-121}\)** for either plan.

Thus a predictor given just the other 4,095 bits
of a uniformly sampled aligned block has success
at most \(1/2+2^{-121}\) for a fixed missing bit.
Every assignment occurs, so there is also no exact
local completion rule for these blocks. An algorithm
using the address, or identities for whole sums,
has different information.

## Scalar follow-up protocol

Try an exact update for (8) by sending both coordinates
of the conic around a cycle with separate cubic maps.
This tests only the scalar left open by (11). Predict
that one initial root bit and two sums of cubic
quotients on parity classes suffice up to the parity
of the ordered pairs with an odd-indexed carry before
an even-indexed one. Check that deleting this last
term can fail. Use a direct inverse table at
\(j=2,\ldots,15\) for validation, with independent
integer formulas for the quotient totals. Require
each coordinate to traverse a single full cycle, test
the individual high transitions modulo four and
compare the scalar with (8). Count any work needed
to obtain the order, including the initial point.
A full cycle traversal would be more expensive than
the paired prefix method.

### Two cubic cycles and one ordered-pair parity

On the limiting conic put \(A=2(12v-1),\ B=16t+3\).
Then \(A^2+3B^2=-1\). Cube \(A+B\sqrt{-3}\) and
negate its real coordinate, so
\[
 A'=-A(4A^2+3),\qquad B'=-B(3+12B^2).
\]
In the original variables this gives separate maps
\[
 U(v)=5/3-51v+576v^2-2304v^3,\quad
 V(t)=-21-327t-1728t^2-3072t^3.
\]
The conic equation and uniqueness give \(U f=f V\).
Both maps translate by three modulo four and have
derivative one modulo four. Each has a single cycle
at every dyadic modulus. Indeed a full cycle modulo
two displaces by two modulo four after two steps.
An iterate with displacement of valuation \(k\ge1\)
doubles to one of valuation \(k+1\), by Taylor
expansion with even quadratic and higher coefficients.

Set \(R=2^j,\ j\ge2\). Traverse the two cycles
modulo \(R\) from \(v_0=f(0)\bmod R,\ t_0=0\),
using least nonnegative coordinates. Define
\[
 \begin{split}
 X_i^*&=\lfloor f(t_i)/R\rfloor\bmod4,\\
 D_i&=\lfloor U(v_i)/R\rfloor+\lfloor V(t_i)/R\rfloor,
 \qquad d_i=D_i\bmod2,\\
 \Omega_j&=\sum_{0\le 2b+1<2a<R}d_{2b+1}d_{2a}\bmod2 .
 \end{split}
\]
Then \(X_{i+1}^*=X_i^*+D_i\bmod4\), by the
derivatives of \(U\) and \(f\) at the two ends of
the conjugacy. For each even \(i\) the sum of the
second bits of \(X_i^*,X_{i+1}^*\) equals the
second bit of \(D_i\) plus \(d_i(X_i^*\bmod2)\).
Expand \(X_i^*\) by previous increments. Pairs of
even increments combine with the second bits of
the \(D_i\)'s to give the second bit of
\(S=\sum_{i\ \mathrm{even}}D_i\). What remains is
\(\Omega_j+(S\bmod2)B_j(0)\).

On even steps \(v_i\) runs over the odd residues
and \(t_i\) over the even ones. Subtracting their
output residues and summing cubics gives, with
\(k=R/2\),
\[
 S=\tfrac12\left[-5398/3-6140(k-1)
  -5376(k-1)(2k-1)-10752k(k-1)^2\right]=1\bmod4 .
\]
Here the equality before reduction uses the exact
2-adic constant \(5/3\). This proves the scalar formula
\[
                 P_j=B_j(0)+\Omega_j\pmod2.                   \tag{15}
\]
Only one lifted root at zero is required. Omitting
the ordered pairs fails already at \(j=3\). The
literal computation needs \(2^j\) simultaneous steps.

## Measurements and cost

[Replay](prime_norm_half_lottery_sines.py) with
~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_sines.py
~~~

The 698 control panels cover 2,150,656 addresses,
2,138,978 literal sine factors, 21,408 row pairs
including the target lifts, 4,008 floor folds,
4,008 angle folds, 13,942 cross-depth bits and 21,408
normalized signature ranks. On the complete canonical
panels the counts with a single reflected odd class
are 4/8, 6/32, 0/128 and 0/512. After one additional
fold the counts are 8/8, 24/32, 20/128 and 0/512.

The following are the prescribed targets. Distance
sums use (5). The two orders at one use the first
and best reference, and the final two columns count
unpaired classes with the first and best reference.
Different best columns allow separate optima.

| \(h\) | \(A_2\) | Distance | Weight of \(E\) | First order | Best order | First unpaired | Best unpaired |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 1 | 1 | 1 | 4 | 2 | 0 |
| 7 | 1 | 9 | 1 | 1 | 8 | 2 | 0 |
| 9 | 0 | 31 | 7 | 1 | 7 | 6 | 6 |
| 11 | 1 | 127 | 11 | 1 | 7 | 8 | 8 |
| 13 | 0 | 509 | 29 | 2 | 7 | 20 | 20 |
| 15 | 1 | 2,041 | 59 | 1 | 6 | 30 | 30 |
| 17 | 1 | 8,187 | 135 | 1 | 3 | 64 | 64 |
| 19 | 0 | 32,773 | 255 | 3 | 3 | 128 | 126 |
| 21 | 1 | 131,077 | 513 | 2 | 3 | 268 | 268 |
| 23 | 0 | 524,257 | 1,057 | 1 | 5 | 498 | 498 |

All ten bits agree with the earlier rotation method
using 4,092 prefixes and 69,564 moment floor sums.
There were 35 central tests, 560 section masks and
349,504 aligned carry checks. For aligned 8-bit
blocks at \(h=11,13,15,17\), respectively 166, 252,
256 and 256 patterns occurred. The measured total
variation distances were \(180/512,394/2048,822/8192\)
and \(1380/32768\). The finite proof at the two large
depths uses (12)–(14) directly. The integer checks
covered 270 determinants, 2,457 cofactors and seven
small bump kernels. All 65,532 cubic transitions
passed. Deleting \(\Omega_j\) failed at
\(j=3,4,6,7,9,10,11,12,13,14,15\).

Independent prime-researcher checks used in-memory
integer arithmetic. The angle checks covered 7,136
ranks and 361 folded comparisons. The prefix work
included 11,760 sibling pairs and 15,350 cross-depth
bits. For the determinant an independent
fraction-free elimination used the integer numerator
recursion \(P_0=1,\ P_{j+1}=qP_j'-(2j+3)(q'/2)P_j\)
and columns \(P_j(t_i)q(t_i)^{L-1-j}\). It checked
180 determinants through \(L=15\) and 2,448 cofactors.
Another implementation checked 288 determinants
and 7,344 cofactors using the Taylor recurrence,
including equality in the inverse bound. Both
confirmed the valuation formula.

An additional check lifted each root one bit at a
time using the defining polynomial multiplied by
three, then computed the cubed conic coordinates
directly. A first JavaScript Number version lost
integer precision at depth 10, step 19, multiplying
by the inverse of three. Reducing before multiplying
passed 8,188 transitions through depth 12. Replaying
the unreduced cubic products with BigInt passed all
65,532 transitions and all fourteen parities.

Five timed runs including development used **4.72 M4
CPU seconds**, 5.37 summed wall seconds and 99,778,560
bytes peak RSS. The final full replay used 1.04 CPU
and 1.12 wall seconds. Independent in-memory checks
were untimed. No GPU or cloud work. All large-depth
results above use symbolic bounds. No large label
or candidate was tested.

### Discovery model

Formula (6) uses \(2^{55365497}\) or \(2^{83048006}\)
pairs even for just \(A_2\). The complete calibration
still has the [previous cost](prime_norm_half_lottery_toggles.md)
of \(17m\) Euclidean sums, one initial lift, \(m-1\)
rotations and \(m\) slope inversions. The full
profiles, the masks and the ordered-pair walk each
need further compression. No prime ranking was
trained and there is no discovery-rate credit.

Keep two independent [packet draws](prime_norm_half_lottery_runs.md),
each with 1,024 rows of 32,767 positions, allowing
overlap between draws. Assume zero prior exclusions.
Charge the two and three conditions and the
[screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md)
including prime generation, reductions, 2,048 starts
per prime and strikes. Under Dirichlet GRH the
supply per slope and position exceeds \(2^{221461753}\)
or \(2^{166096735}\) proof-eligible prime starts.
The [same two budgets](prime_norm_half_lottery_strands.md)
charge 110,730,897 or 83,048,388 input bytes at 16–80 seconds
per 41,524,201 bytes rounded up, 10,800 seconds setup,
four .001-second actions per position, 4,194,176 bytes
of reusable bitmap, selection, output and 75 reserve
days. Charge a deterministic proof and independent
signed replay, each with 553,654,609 or 498,289,591
squares and 996,578,221 or 830,483,167 linear steps
at .0066899224 and 0–.001 T4 seconds respectively.
The .52667404 and .52470821 probability floors require
exact acquisition, including all screening, calibration,
memory, arithmetic, retries and handoff, within
15,375,589–17,368,916 or 16,448,608–18,109,703 seconds.
Neither demonstrated procedure fits.

The [direct model](prime_near_precision.md) gives
**139,017–159,354 years for 50%** on one M4 thread
and one T4 with independent final survivors, including
proof and replay. The range uses pilot prices. The
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 tier requires at least
100 million decimal digits, earliest verifiable UTC
proof of a distinct integer, a reproducible deterministic
proof, open methods and code, hardware and timing
details, unrestricted redistribution, independent
checking and a published citation after EFF-approved
refereed review. No qualifying discovery.

## Next decisive experiment

Compute \(\Omega_h+\Omega_{h-1}\) directly. The second
half of each coordinate cycle modulo \(2^h\) is the
first half shifted by \(2^{h-1}\). Its quotient bit
folds to the quotient bit at depth \(h-1\) by the
derivative congruence. Split the ordered-pair sum
at the midpoint and cancel both same-half terms
against the lower depth. Test if the remaining
cross terms can be evaluated from short segments
using cubic iterates at dyadic strides. Compare
identical low endpoints with different high carries.
Require the actual scalar and count all segment
constructions, including their ordering. Reject a
method that needs to generate a complete half.
