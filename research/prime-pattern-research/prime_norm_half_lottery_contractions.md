# Folding low residues before taking one coefficient

## Protocol · 2026-12-20

Continue the [order-three experiment](prime_norm_half_lottery_thirds.md)
at the prescribed origin. Test three possible savings.

* Sum all low outputs at each slope, then sum across
  slopes. Count surviving intercepts, nonzero words
  and nonzero upper-half sums for square splits
  through 512 and the shortest affine splits at odd
  depths 5 through 15. Check with direct inversion and
  the actual coefficient of the normalized mass.
  Check both the full section and its single scalar
  projection. Try to rule out a finite linear system
  for repeated zero sections with variable intercepts.
* Undo the residue weight by a change of stride.
  Check the three complete moments and the correction
  terms separately at both starts and both widths.
  Compare with the original two-branch results through
  depth 17. Test adjacent centers on those depths,
  including both odd corrections. Try to recover
  an irrational dyadic root from the paired outputs.
  The preliminary prime-researcher controls include
  the first 20 coefficients at powers of two and the
  two adjacent first-carry tests through 15.
* For the single coefficient use a Euclidean sum with
  geometric weights on both axes. Compare with signed
  direct enumeration on small rectangles and the
  two ordinary residue-class sums on the real graph.
  Check the dyadic coefficient sequence through at
  least index 27. Use its first 20 positions as a
  development prefix, attempt prediction by a shortest
  homogeneous linear recurrence, then recompute the
  Hankel ranks on the enlarged sample. Include the
  work of both complete untwisted terms, the original
  starts and the final binary outputs. Time three
  repetitions at depth 19 or 21 with input setup.
  Compare with the clipped reader on identical outputs.

Reject exact identities at the first disagreement.
A fitted recurrence needs a proof for extrapolation.
Only savings on the actual acquisition path qualify
for the discovery calculation. Retain the same draws,
sieve, overheads, proof and independent replay. Use
one low-priority M4 thread, small arrays and no
accelerator or cloud computation.

### Additional checks after the first timing

The one-descent board reduced the division count
but lost to ordinary residue classes on CPU time.
For the real binary trace, compute only the omitted
class, adding back the known total. Also compute
the same answer by one complete unweighted moment
per start after tripling. Include the full cost of
the two starts, the roots and the two widths in
both versions. Continue using the clipped prefix
as control.

For the neighboring centers measure whether all
four jumps permit a signed base-four expansion
with one symbol of look-ahead. Independently
lift the endpoints in the original two quadratics
through odd depth 255. Check every local digit
combination. Test the two weighted-period jumps
at both starts on widths 6 through 15 against a
different dyadic root. For the linear section
bound check the physical margin of an integer
determinant bound and a simultaneous-approximation
control. Use the exact indices of both packets.

## What survives the low-digit sum

Use \(C(s)=s-4s^2\), \(B(y)=48y^2+57y+17\),
\(w=B^{-1}C\) and \(u=w^{-1}\) over the dyadic
integers. These maps permute each binary precision.
Let \(\omega^2+\omega+1=0\) in the four-element
field. The [normalized series](prime_norm_half_lottery_thirds.md)
has residues at every dyadic \(q\)
\[
 G(X)=\sum_{y<q}\mu_q(y)(1+X)^y\bmod X^q,\qquad
 \mu_q(y)=\frac{1+\omega}{1+\omega^q}
          \omega^{u(y)\bmod q}.
\]
Represent \(0,1,\omega,\omega^2\) by \(0,1,2,3\).
Let \(S_0\) extract the even-indexed coefficients
and divide their indices by two. If \(q=HN\) and
\(H=2^d\), the mass of \(S_0^d G\bmod X^N\) at \(j\)
is \(\sum_{r<H}\mu_q(r+Hj)\), by Lucas's rule.
The desired coefficient of \(G\) at \(q/2\) is
the sum of this mass on \(N/2\le j<N\).

For \(H\ge N/8,\ N\ge32\), the rows before adding,
up to a common normalization, are
\[
 \lambda_r\eta^{(a_r j+b_r)\bmod N},\quad
 \lambda_r=\omega^{u(r)\bmod H},\quad\eta=\omega^H,\quad
 b_r=\lfloor u(r)/H\rfloor\bmod N.
\]
The quadratic Taylor coefficient of \(u\) is four
times an odd integer, and the cubic and higher terms
vanish at this precision by the [implicit expansion](prime_norm_half_lottery_thirds.md).
Thus \(a_r=u'(r)\) modulo \(N\) except at \(H=N/8\),
where it is \(u'(r)+N/2\) since \(j^2=j\bmod2\).
The derivative difference has valuation three plus
the input-gap valuation. Rows of equal slope are
exactly a residue class modulo \(L=N/8\).

### Every slope still has full cyclic rank

Collect \(\lambda_r\) at equal intercepts for one
slope. The low \(u\) values permute a complete
class \(s_0+Li\bmod H\), so the sum of all
coefficients of this intercept polynomial is
\[
                  \omega^{s_0}\frac{1+\omega^H}{1+\omega^L}
                  \ne0,\qquad 0\le s_0<L .
\]
The same proof works on any finer complete dyadic
class within it. The geometric word also has
nonzero sum. Thus after adding at this slope the
result is a cyclic unit, since the only root of
\(X^N-1\) in characteristic two is one. Its
translates span all \(N\) dimensions. The word of
moving half sums has rank \(N/2+1\) because the
half-window polynomial is \((1+X)^{N/2-1}\).
The sum across *all* slopes also has unit mass.

The actual exponents use odd \(h\), \(m=2^{(h-1)/2}\),
\(U=m^2,\ Q=2U,\ K=(Q+1)/3\). The required
widths \(p=4U,8U\) use \(q=2p\). At \(N=8m\),
the first split \(H=m\) has one row per slope.
At \(H=2m\) only a gap of \(m\) can collide.
The [secant calculation](prime_norm_half_lottery_thirds.md)
puts
\[
 u(r+l)-u(r)\equiv l\pmod {S},\qquad S=8\cdot2^{\nu_2 l}
\]
for even \(l\), and the difference runs bijectively
through its coset modulo \(HN\) on each period
\(HN/S\) of starts. Indeed the divided difference
is one modulo eight for even gaps and its change
has valuation three plus the start-gap valuation.
Equal intercepts require a signed difference of
least residues strictly between \(-H\) and \(H\).
Here only \(m\) qualifies and it occurs at most
once. Its two colors are unequal. Thus at least
\(2m-1\) intercepts survive the second split.

For \(H=N\ge16\) at least **\(H-16\)** intercept
coefficients survive. Write the positive gap as
\(l=dL,\ 1\le d\le7\). For odd \(d\) the possibilities
in units of \(L\) are \(d,d-8\), at most one start
per possibility. For \(d=2,6\) only \(d\) is possible
and there are at most two and one starts respectively,
by interval lengths \(6L,2L\) and period \(4L\).
For \(d=4\) there are at most two by period \(2L\).
This gives 13 unordered pairs. Equal colors additionally
require a multiple of three, at most one each for
\(d=3,5,6\). A group of size two loses one coefficient
plus one for equal colors. A larger group can lose
at most its size, bounded by its number of pairs.

### Cancellation on the fixed half

At \(H=N=32\) the four actual slope groups have
unnormalized upper-half sums \((\omega,0,\omega^2,
\omega^2)\). Two unrelated slopes cancel. Even
full cyclic rank on individual groups cannot
guarantee a nonzero contribution at one origin.

For comparison, two individual rows with the same
\(\eta\) have identical moving half sums only if
their slopes, intercepts and colors agree. In the
cyclic ring their polynomials, up to the same unit
scalar, are
\[
     \frac{\lambda X^t}{1+\eta X^b},\qquad
     b=a^{-1}\bmod N,\qquad t=-b\,b_r\bmod N .
\]
The kernel of the half sum is the ideal generated
by \((1+X)^{N/2+1}\). Equality modulo this power
first forces equal \(\lambda\) by evaluation at one.
Clear denominators and reduce modulo \(X^{N/2}+1\).
The coefficients \(1,\eta\) distinguish the two
monomials on each side, giving equal \(t,b\) modulo
\(N/2\). Write \(\delta_t,\delta_b\) for their
respective missing high-bit differences. Comparing
the next order gives
\((1+\eta)\delta_t=\eta\delta_b\). Both vanish by
binary independence.

## Independence even along the repeated zero section

The series \(S_0^i G,\ i\ge0\), are linearly
independent over the four-element field. The first
**22** are already independent using only coefficients
available at either physical width.

Suppose a relation holds for \(0\le i\le k\) through
the first \(N^2\) coefficients of each section,
\(N=2^n\), \(n>k+3\). Invert the triangular Pascal
transform and read the masses at \(1+Nj,\ j<N\).
Write \(H_i=2^i\). Each section now contributes one
row per \(s=H_i+r,\ 0\le r<H_i\). Taylor expansion
of \(u(s+H_iNj)\) modulo \(H_iN^2\) leaves slope
\(a_s=u'(s)\bmod N\) and an arbitrary high intercept.
The \(s\)'s are distinct integers in \(1,\ldots,m_*\),
where \(m_*=2^{k+1}-1\). Omitting zero terms gives
a relation with \(l\le m_*\) nonzero scalars
\[
   \sum_{i=1}^{l}\frac{c_i X^{t_i}}{1+\eta_i X^{b_i}}=0
            \pmod{X^N-1}.                                      \tag{1}
\]
Here \(b_i=a_s^{-1}\bmod N\), \(\eta_i\) is either
primitive cube root, and the \(t_i\)'s include the
offsets. Each \(b_i=1\bmod8\). Differences have
valuation at most \(k+3\) and sums have valuation one.

### Lifting a modular cancellation pattern

Clear the denominators in (1). Each monomial has
exponent \(t_i+\sum_{j\in T} b_j\) with \(i\notin T\).
Group by exponent modulo \(N\). Coefficients in each
group sum to zero. Form an integer matrix \(A\) whose
rows are differences of exponent vectors within each
group. Each row has at most \(l\) slope entries of
absolute value one, and at most two such shift entries.
The actual vector \(e=(b,t)\) satisfies \(Ae=0\bmod N\).

If the rational kernel contains a vector with nonzero
slopes of distinct absolute values, scale to integral
coordinates. Within each group the ordinary exponents
then agree, lifting (1) to an identity of rational
functions in \(X\), allowing Laurent monomials. This is
impossible. Take the largest absolute slope \(2^v d\),
\(d\) odd. Choose a primitive root of order \(3d\)
at which this denominator vanishes. Either orientation
of the cube root can be attained by inversion. The
pole has order \(2^v\). Any other denominator vanishing
there must have slope divisible by \(d\), hence strictly
smaller two-valuation and pole order. Multiplication
by a nonzero monomial cannot cancel the unique highest
pole.

A rational vector space cannot be covered by finitely
many proper linear subspaces. Thus the entire kernel
lies in some hyperplane \(b_i=0\) or \(b_i\pm b_j=0\).
Write its defining row as \(\lambda\), retaining zero
entries for all the shifts. It belongs to the rational
row span of \(A\). Choose a nonsingular minor of full
rank with determinant \(\Delta\). Solving on its pivot
columns by Cramer's rule gives \(\Delta\lambda\) in
the integral row span. Evaluation at the original \(e\)
now forces \(n\le\nu_2(\Delta)+k+3\).

Scale the shift columns of the minor by \(\sqrt{l/2}\).
Every row then has norm at most \(\sqrt{2l}\). At
most \(l\) slope columns and \(l-1\) shift columns
can occur since the shift columns sum to zero. Hadamard's
inequality gives
\[
             |\Delta|\le(2l)^{l/2}2^{l-1}.
\]
In particular \(n=\lceil(k+4)m_*/2\rceil+k+5\)
suffices to contradict the relation. At \(k=21\),
\(n=52,428,814\). The input series needs just
\(2n+k=104,857,649\) **bits of index**, below the
smallest physical precision of 110,730,999 bits.
The matrix here is used only in the proof.

### Independent bound by simultaneous approximation

Take \(B_*=2^{2k+2}\) and
\(n=(2k+2)m_*+k+5\). Partition the possible residues
of each \(\gamma b_i\bmod N\) into \(B_*\) equal bins.
There are more probes \(0\le\gamma\le N/2^{k+5}\)
than joint bins. A positive difference of two probes
makes all signed slope representatives smaller than
\(N/B_*\) in magnitude. They are nonzero and distinct
up to sign by the valuation bounds. Substitute
\(X\mapsto X^\gamma\) in the cyclic identity, using
this difference for \(\gamma\). After clearing
denominators, each term is supported on an arc of
length at most \((l-1)N/B_*\). The total length is
less than \(N\). Cut in an uncovered gap and rotate
all terms together to obtain an ordinary polynomial
identity. Each term retains its own product of
binomials up to its monomial shift. The same pole
argument applies. At \(k=19\) this proves independence
using 83,886,067 input index bits.

Both proofs concern whole repeated sections. They
exclude a fixed homogeneous linear recursion for
those sections. A recurrence just for \([X^{2^n}]G\)
would have a weaker specification.

## Computing the single coefficient

For \(p=2^n\), let \(f(s)=\lfloor w(s)/p\rfloor\bmod2\)
and \(W(p)=\sum_{s<p}\omega^s f(s)\). The two lifts
of the low residue give
\[
              [X^p]G=\frac{(1+\omega)W(p)+\omega^p}{1+\omega^p}.
\]
Use stride \(b=2^{\max(0,\lfloor(n-1)/2\rfloor)}\)
and \(L=p/b\). Modulo \(8b^2\),
\[
       w(r+bi)=w(r)+b(w'(r)+4b)i .
\]
Indeed the quadratic coefficient
\((-4-48w'^2)/(96w+57)\) is four times an odd
integer, so \(4b^2 i^2=4b^2 i\bmod8b^2\).
Higher terms vanish by implicit substitution.
One lift and one derivative per residue give
\(a=w'(r)+4b\bmod8b,\ B_0=\lfloor w(r)/b\rfloor\).
Each row needs a geometric sum of floor parities
with odd slope \(a\), multiplied by \(\omega^r\).

### A weighted Euclidean descent

For \(\eta\) a cube root of unity put
\(S_\eta(t)=\sum_{0\le j<t}\eta^j\), extended to
signed \(t\) by the geometric addition law. In
characteristic two the sign on reversed intervals
drops out. Compute
\[
 T(l,D,a,B_0;\xi,\eta)=
       \sum_{i<l}\xi^i S_\eta(\lfloor(ai+B_0)/D\rfloor).
\]
Start at \((L,L,a,B_0;\omega^b,1)\). Write
\(a=qD+r,\ B_0=cD+s,\ 0\le r,s<D\),
\(X=\xi\eta^q\), and \(rl+s=Dm'+t,\ 0\le t<D\).
The quotient strip contributes
\[
 \begin{cases}
 \big(S_\xi(l)+\eta^c S_X(l)\big)/(1+\eta),&\eta\ne1,\\
 (c\bmod2)S_\xi(l)+(q\bmod2)\xi S_{\xi^2}(\lfloor l/2\rfloor),
    &\eta=1 .
 \end{cases}
\]
If \(m'>0\), add
\[
  \eta^c X^{l-1}\eta^{m'-1}
        T(m',r,D,t;\eta^{-1},X^{-1}).
\]
After removing the strip, reverse the two indices
by \(u=l-1-i,\ v=m'-1-j\). The remaining cells
satisfy \(r(u+1)\le Dv+t\). This proves the transpose
step including the endpoint. A nonempty child requires
\(r>0\), so the descent terminates.

The ordinary comparison computes two of the three
residue sums modulo three. The sum of all heights
is \(B_0+(a-1)(L-1)/2\) since the low residues are
a permutation. This recovers the third parity. A
single binary trace needs just the omitted class
and the total.

### The real binary output

Let \(l(s)=\lfloor w(s)/p\rfloor\), \(B_2(z)=\binom z2\bmod2\),
\(e(s)=1_{3\nmid s+p}\). At \(p=4U,8U\) put
\[
 \begin{aligned}
 A(a)&=\sum_{x<p} B_2(l(a+x)),&
 F(a)&=\sum_{x<p} f(a+x),\\
 J(a)&=A(a)+\sum_{x<p}e(a+x)f(a+x),&
 M_j(a)&=\sum_{i<p} B_2(l(a+3i+j)).
 \end{aligned}
\]
These sums are binary. The desired bit of \(R_h\)
is \(J(0)+J(Q)+\sum_{s<Q}e(s+p)\), by the
[period difference](prime_norm_half_lottery_thirds.md).
We have \(F(a)=1+(a\bmod2)\). At \(p=2\) this
follows from \(w(s)=s-1\bmod4\). Pairing lifts
preserves \(F(0)\) from one precision to the next
since \(w(s+p)=w(s)+p\bmod4p\). Each unit
translation of the start toggles one endpoint.

Let \(N_c\) be the parity of the count of \(x<p\)
in class \(c\bmod3\). For \(j=0,1,2\), write
\(3i+j=x+dp\) with \(d\in\{0,1,2\}\). Each \(x<p\)
occurs once. The two nonzero shifts change the
second moment by \(f(a+x)\) or one. Thus
\[
 M_j(a)=A(a)+\sum_{x\equiv j-p\bmod3} f(a+x)+N_{j-2p},
 \qquad J(a)=M_{-a\bmod3}(a)+F(a)+N_{-a-2p}.
\]
The second formula selects the omitted class.
The two moments in the actual answer start at
\(0,Q+1=3K\) on the tripled scale. All constants
combine to one. Equivalently \(v(t)=w(3t)\)
has derivative minus one modulo four and \(K\)
is odd. The unweighted periods telescope to the
same bit plus one. For either implementation
of the whole periods use stride \(2m\) so that
the affine formula retains precision through \(4p\)
at both widths. The [short prefix](prime_norm_half_lottery_thirds.py)
uses only \(m\) residues with its extra bend correction.

## What the neighboring answers reveal

### Both starts of the binary moment

Replace \(w(s)\) by \(w(s)+c\), \(c=0,1\). Let
\(\beta=u(-1)\), so \(4\beta^2-\beta+8=0\) with
discriminant \(-127\). Take \(r_n=\beta\bmod p\),
\(b_n=\operatorname{bit}_n\beta\), and
\(\delta_n=1_{r_n<a}\) at \(a=0\) or \(a=Q_n\).
The moving start \(Q_n\) is \(2^{n-1}\) for even
\(n\) and \(2^{n-2}\) for odd \(n\). Only
\(s=r_n+p\delta_n\) changes. Its old quotient
parity is \(1+b_n+\delta_n\) since \(w'=1\bmod8\).
Thus the jump is
\[
 J(a;0)+J(a;1)=1+b_n+\delta_n+
           1_{r_n+p(\delta_n+1)\ne0\bmod3}.
\]
The residue \(r_n2^{-n}\bmod3\) updates by negating
it and subtracting \(b_n\). The zero start can use
three decoder states. The moving start can use
24, retaining the last two bits and the parity of
\(n\). The two jumps combined reduce to just
\(1_{r_n<Q_n,\ 3\mid r_n}\). This projection loses
the recovered high bit.

For either start separately an autonomous generator
with \(S\) states producing both neighboring answers
on \(L\) consecutive widths from \(n_0=6\) would
produce a matching root prefix of length \(6+L\).
Its periodic extension, including the decoder with
\(s=3,24\) states respectively, gives a rational
\(a/b\) with odd denominator and
\(|a|,|b|\le2^{6+sS}\), since preperiod plus period
of the decoded bits is at most \(6+sS\). Hence
\(2^{6+L}\le|4a^2-ab+8b^2|\le13\cdot2^{2(6+sS)}\).
This forces \(L<10+2sS\). At either physical
depth the paired generators need at least 25 bits
at zero and 22 at the moving start.

### All four actual calibration outputs

Take the two [branch windows](prime_norm_half_lottery_thirds.md)
\(\mathcal A_h(-1),\mathcal A_h(0)\), each including
the odd corrections at the prescribed target.
Let \(x=f_*(y)\) solve \(18x^2+3x+24y^2+9y+1=0\),
\(\alpha=f_*(0)\), \(M=2^h\), \(h=5+2i\).
Then \(\alpha=15\bmod32\) and
\(f_*'(0)=-3/(12\alpha+1)=9\bmod16\).
Increasing the center parameter from \(-1\) to zero
inserts \(y=-M/2\) and removes \(M/2\).
Both inverse values are three modulo four, so the
two odd gates vanish and the low phase is zero.
Taylor expansion gives \(f_*(-M/2)=\alpha-9M/2\bmod8M\).
Subtracting one from the odd low residue does not
cross a half boundary. The four jumps are therefore
\(\binom{D_i}{j}\bmod2,\ j=1,2,3,4\), with
\[
 D_i=-\lfloor(f_*(-M/2)-1)/M\rfloor
       =5-e_i-\lfloor\alpha/M\rfloor\bmod8,\qquad
 e_i=\operatorname{bit}_{h-1}\alpha .
\]
The first, second and fourth jumps read the three
bits of \(D_i\). Given \(e_i\), the first two give
\(d_i=\lfloor\alpha/M\rfloor\bmod4=(1-e_i-D_i)\bmod4\),
whose high bit is \(e_{i+1}\).

The carry in this decoder can be removed with one
symbol of look-ahead. Set \(z_i=d_i+e_i-4e_{i+1}\).
For \(D_i\bmod4=0,1,2\) the signed digit is respectively
\(1,0,-1\). At residue three it is \(4e_i-2\), where
\(e_i=\operatorname{bit}_2 D_i\mathbin{\oplus}
\operatorname{bit}_0 D_{i+1}\). These follow by
substitution of the four possible \(d_i\)'s.
Telescoping and \(e_0=0\) give
\[
                  \alpha=15+32\sum_{i\ge0} z_i4^i .
\]
Suppose \(L\) successive jump labels from \(h=5\)
match a sequence with preperiod \(A\) and period
\(P\). The signed digits of its periodic extension
have the same bounds on preperiod and period. At
the final observed symbol a wrong sign changes
the digit by four, still matching all \(5+2L\)
low bits. Write the extension as \(a/b\) with
\(b=4^P-1,\ x=4^A\). Summing the two geometric
bounds for prefix and tail gives
\[
 |a|\le(128x-19)b/3,\quad
 2^{5+2L}\le |18a^2+3ab+b^2|
 \le (32768x^2-9600x+704)b^2 < 2^{15+4(A+P)}.
\]
The middle expression is nonzero by discriminant
\(-63\). Hence **\(L\le4+2(A+P)\)**. For a fixed
transition system without an external clock,
\(A+P\) is at most its state count. The panels
ending at \(h=110730997,166096015\) require at
least 27,682,747 and 41,524,001 states respectively
(25 and 26 bits). This concerns both windows jointly,
and permits direct large-index arithmetic.

Even the purely symbolic implication can fail for
one bit. Encode each consecutive pair of root bits
as \(x_i=e_i+2\operatorname{bit}_h\alpha\). Then
\(D_i=5-\operatorname{popcount}(x_i)-2x_{i+1}\bmod8\).
Any single binary label of \(D_i\) colors the edges
of a complete four-state graph. From a fixed starting
state there are 16 three-edge return paths but at
most eight label words. Arbitrary concatenations of
two paths with identical labels include irrational
digit streams with periodic output. Such a construction
does not identify the stream of this particular
quadratic root.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_contractions.py
~~~

The [replay](prime_norm_half_lottery_contractions.py)
uses the actual conic, with separate direct inverse
tables and Newton lifts. Two prime-researcher reviews
contributed the collision and section bounds, the
period reindexing, neighboring-root checks and the
proof audits. The tests are deterministic. They use
no prime labels or statistical extrapolation.

| Square width | Intercepts left | Slopes | Nonzero half sums |
|---:|---:|---:|---:|
| 16 | 14 | 2 | 1 |
| 32 | 27 | 4 | 3 |
| 64 | 60 | 8 | 6 |
| 128 | 124 | 16 | 15 |
| 256 | 254 | 32 | 22 |
| 512 | 511 | 64 | 41 |

All twelve shorter splits at \(h=5,\ldots,15\) odd
agreed with the direct Pascal transform. At depth
15 the two splits retained 128 and 256 intercepts,
with 98 and 99 nonzero half sums on the 128 slopes.
At depth 9 the first split had ten nonzero groups
but coefficient zero. The first 16 sections restricted
to 32 mass entries had rank 16.

All 72 stride-change identities passed. Six of the
24 matched starts needed the binary correction to
their tripled moment. The adjacent \(J\)'s matched
20 predictions. The unshifted strings in increasing
width from six were 1001110110 and 1101011111,
also obtained by independent inversion. The
paired-window checks included 126 actual endpoint
jumps through \(h=255\), both signs of the last
unknown digit, all 64 local patterns and 252
decoded bits. The full window control ran through
\(h=17\) in the first run. The final replay uses
full windows through 15 and direct endpoints above.

The weighted board passed 12,960 signed rectangles,
including zero lengths and all nine weight pairs.
The two methods agreed on the following field
coefficients for \(n=0,\ldots,27\), with direct
normalized masses through 16.
~~~
2 0 1 3 0 2 2 1 3 2 0 1 1 1 2 1 2 2 0 2 0 3 2 2 1 1 3 2
~~~
The leading Hankel ranks through size 14 were
\(1,2,3,4,4,6,7,7,9,10,10,12,13,14\).
The nonsingular size-ten matrix gives a unique
shortest recurrence on the first 20 symbols.
The weights in increasing lag-window index were
\(1,3,0,0,1,3,3,1,3,3\). With the true previous
ten inputs it predicted index 20 correctly and
failed at **every index from 21 through 27**.
The size-14 rank also rules out every homogeneous
linear recurrence of order below 14 starting from
the initial terms. This finite comparison cannot
decide eventual recurrences.

Counting Euclidean floor divisions only, the
28 coefficients took 667,737 divisions on the
weighted boards versus 1,217,655 using residue
classes. For the complete \(R_h\) calculations
all methods agreed through odd depth 21 with
the [earlier split](prime_norm_half_lottery_primitives.py)
and with the two-branch relation
\(P_{h+2}=2\mathbin{\oplus}C_h\mathbin{\oplus}R_h\)
through output depth 17. CPU times below include
row preparation and the roots, with imports complete.
The first four methods use the same Newton lifts.
The clipped prefix uses the existing rotation.

| Both residual bits at depth 21 | Floor divisions | Median CPU ms, three runs |
|---|---:|---:|
| Weighted boards and ordinary terms | 403,137 | 48.573 |
| Two color classes and ordinary terms | 565,017 | 40.260 |
| Only the omitted class and ordinary terms | 383,670 | 28.164 |
| Two unweighted tripled moments | 202,098 | 16.395 |
| Clipped prefix | 44,280 | 3.376 |

The first run also favored the clipped prefix
(4.598 ms versus 54.811 for the weighted method).
The final run took 2.01 CPU seconds, 2.10 wall
seconds and 134,168,576 bytes peak RSS. Together
the two timed runs took **3.95 M4 CPU seconds**,
4.19 summed wall seconds, peak RSS 167,149,568
bytes. Independent small controls were untimed.
One low-priority thread, no GPU or cloud use.

## Discovery accounting

The shorter actual twisted split still has
\(m=2^{55365498}\) or \(2^{83048007}\) different
slopes. The fastest full [six-moment reader](prime_norm_half_lottery_primitives.md)
already includes both correction bits in \(m/2\)
paired descents. No measured end-to-end saving
or enrichment. The direct [50% projection](prime_near_precision.md)
is **139,017–159,354 years** on an M4 thread
and a T4 at pilot prices, including independent
final survivors, proof and signed replay. The
range is sensitivity to linear-operation cost.

Retain the two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 rows by 32,767 distinct positions each,
possible overlap across draws, zero prior exclusions,
the conditions at two and three and the [screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\) including prime generation,
reductions, 2,048 row starts per prime and all
strikes. Under Dirichlet GRH each slope and
position admits more than \(2^{221461753}\) or
\(2^{166096735}\) eligible prime starts. The
[budget](prime_norm_half_lottery_strands.md) charges
110,730,897 or 83,048,388 input bytes, 10,800 seconds
setup, four .001-second actions per position, the
4,194,176-byte reusable bitmap, selection, output
and 75 reserve days. Each deterministic proof and
each independent signed replay uses 553,654,609
or 498,289,591 squares plus 996,578,221 or
830,483,167 linear steps priced respectively at
.0066899224 and 0–.001 T4 seconds. The conditional
.52667404 or .52470821 floors require all acquisition,
screening, calibration, exact marks, retries and
handoff within 15,375,589–17,368,916 or
16,448,608–18,109,703 seconds. These experiments
do not give an acquisition method within budget.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 tier requires a distinct
prime with at least 100 million decimal digits,
earliest verifiable UTC proof, deterministic
verification, open reproducible methods and code,
hardware and timing records, unrestricted
redistribution, independent checking and publication
in a refereed journal with EFF-approved review.
No qualifying discovery.

## Next decisive experiment

Try bypassing shared unknown initial values by
recovering the **final integer parities** from
differences across the 32,767 slots of a row.
At valuation one at five the true signed-site
count is zero. The [divisor identity](prime_norm_half_lottery_trace.md)
gives more certified zeros, but a screened composite
can have odd parity if it is a prime times a square.
Use only proven parity zeros as anchors. For the
order-\(r\) forward differences the lost data are
the first \(r\) binary binomial coefficients.
Determine the maximum recoverable \(r\) from
the Pascal submatrix on the certified rows. Test
worst alignments, a cheap decoder, and ambiguities
with a single surviving mark. Then price acquiring
the differences themselves after both branches,
all masks, final clipping and screening. A zero
at full precision need not be zero at the eight-bin
calibration stage.
