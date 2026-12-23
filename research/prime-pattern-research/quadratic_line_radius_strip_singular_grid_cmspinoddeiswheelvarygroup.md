# Paired angular moments, exact scaling and false marks

## Question · 2026-12-19

For the [172-start plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) use the
positive odd solutions to \(r^2+6z^2=N=h^2-2t^2\).
Can an inexpensive nonconstant mask on the paired slopes
recover the ordinary parity? Try a new mask at every dyadic
period, and allow it to depend on the next several bits of
the known norm. Test both loss of primes and new composite
marks. If a scaling restores the exact ordinary bit, charge
the scaled input, any extra congruences and all calls to
the reader. All proofs of algebraic identities below are
unconditional. The finite-band false-mark estimates specify
their additional analytic hypotheses.

## The intrinsic additive coordinate

Write \(P=2^m\ge4,\ H=P/4,\ w=\sqrt{-6}\). On units of
\(\mathbb Z[w]/P\) modulo rational scalars take the coordinate
\(v=z/r\), where \(r\) is odd. The group law is
\[
                 v\oplus v'=(v+v')/(1-6vv').
\]
Doubling a nonzero coordinate raises its two-adic valuation
by exactly one until it vanishes. Hence \(v=1\), the class of
\(1+w\), generates the whole group of order \(P\). Its
\(i\)-th multiple has valuation \(\nu_2(i)\) when nonzero.
Conjugation negates \(i\). Equivalently the unit
\((r+zw)/(r-zw)\) in the norm-one group modulo \(2P\)
gives the same coordinate, since equality of two such
fractions is exactly equality of the \(v\)'s modulo \(P\)
by cross multiplication.

Every representation in the reader has odd \(v\). Choose the
sign of the index giving \(i=1+4k,\ 0\le k<H\). This is a
bijection from the paired slopes \(\pm r/z\) onto \(k\bmod H\).
On doubling \(P\) its two children have indices \(k,k+H\).
All these maps require only dyadic arithmetic on a supplied
pair. For instance, to recover \(i\) start at the parity of
\(v\), then at precision \(2^{a+1}\) correct by the \(2^a\)-th
multiple of the generator if the new bit disagrees. That
multiple is \(2^a\bmod 2^{a+1}\). This simple implementation
takes \(O(m)\) group steps. It presupposes a pair or a slope.

### Multiplicative count with both ideal classes

For each ideal \(A\) of odd norm prime to three, multiply by
\(\mathfrak p=(2,w)\) if nonprincipal, then take a generator.
In the nonprincipal case divide the generator \(2a+bw\)
by \(w\) to get the local unit \(b-aw/3\), with \(b\) odd.
This defines a projective index \(i(A)\). Indeed the
[class number and norm-form argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
gives class number two and \(\mathfrak p^2=(2)\).
Two class corrections together therefore introduce only
a rational scalar \(2/w^2\). The indices add on products
of ideals and change sign under conjugation.

Over \(\mathbb F_2[x]/(x^P-1)\) set
\[
 B_N=\sum_{\mathrm N A=N}x^{i(A)},\qquad
 C=x+x^{-1}=(x+1)^2/x .
\]
Here and below all norm indices are prime to six. An inert
prime with odd exponent gives zero, and even inert powers
have neutral index. Each split prime \(p^e\Vert N\) contributes
\[
 A_e(i_p)=\sum_{a=0}^e x^{(2a-e)i_p},\qquad
 B_N=\prod_{\text{split }p^e\Vert N} A_e(i_p),               \tag{1}
\]
where \(i_p\) is either index at \(p\). For \(N=7\bmod24\)
every ideal is principal since its norm is one modulo three.
Its generators have odd coordinates by reduction modulo
eight, both nonzero. The units are the two signs. Thus each
positive pair contributes \(D_i=x^i+x^{-i}\) to (1).

The powers of \(C\) below \(P/2\) are independent, with
distinct orders in \(x+1\), and \(C^{P/2}=0\). For the
symmetric powers in (1), the first possible surviving
degree in \(C\) is precisely
\[
 V(N)=\sum_{\substack{p^e\Vert N\ \text{split}\\e\ \text{odd}}}
       \big(2^{\nu_2(e+1)}-1\big)\,2^{\nu_2(i_p)} .           \tag{2}
\]
An odd exponent at \(i_p=0\bmod P\) gives an infinite
contribution. If \(V\ge P/2\), the series vanishes in this
ring. To prove (2), first work with integer index lifts and
a formal Laurent indeterminate before truncation. Then
\(A_e(i)=D_{(e+1)i}/D_i\) for \(i\ne0\).
The recurrence \(D_{a+1}=C D_a+D_{a-1}\) shows that
\(D_a\) for odd \(a\) starts with \(C\), and squaring
doubles the degree. At \(i=0\) the direct sum suffices.
These are counting identities. Obtaining the unknown
decomposition of \(N\) would already exceed the information
supplied to the reader.

## Exact moment masks at every period

Write \(M_j(N)=[C^{2j+1}]B_N\) on \(N=7\bmod24\), and
zero off this class. For a positive pair of index \(1+4k\)
its weight is exactly
\[
 m_j(k)=\binom{k+\lfloor j/2\rfloor}{j}\pmod2,
                        \qquad 0\le j<H .                    \tag{3}
\]
Indeed \(D_{2a+1}/C\) has coefficient
\(\binom{a+j}{2j}\) at \(C^{2j}\) by the two-step recurrence
\(F_{a+1}=C^2F_a+F_{a-1},\ F_0=1,\ F_1=1+C^2\).
Use Pascal's rule twice and then set \(a=2k\) and take the
even binomial coefficient modulo two. In particular \(M_0\)
is exactly the ordinary parity, already the desired answer.

The shifts in (3) give a unit triangular change from the
basis \(p_j(k)=\binom{k}{j}\) by Vandermonde's identity.
Both bases span all binary masks. At the next period, the
low rows are identical on the two children. The row \(H+s\)
has exact difference
\[
 m_{H+s}(k)+m_{H+s}(k+H)
       =\binom{k+\lfloor(H+s)/2\rfloor}{s}\pmod2,\quad s<H,    \tag{4}
\]
by \((1+u)^H=1+u^H\). For the unshifted basis the difference
is \(p_s(k)\). In (4) a shift by \(H/2\) matters when
\(H\ge2,\ s\ge H/2\). At \(H=2,s=1,k=0\) the true difference
is one and the unshifted difference zero.

A single row of either basis has fraction
\(2^{-\operatorname{popcount}(j)}\) of ones by Lucas's
theorem and translation of the uniform residue. For any
nonconstant binary combination of highest active index \(J\)
both its density \(f\) and \(1-f\) are at least
\(2^{-\operatorname{popcount}(J)}\). Reduce to the Pascal
basis. Take the difference at the highest set bit \(2^a\)
of \(J\). The result on \(2^a\) inputs has largest index
\(J-2^a\). For each parental one, the children include
one of each value. Induction from the constant one proves
both bounds. Thus every individual nonconstant row retains
at most half the slopes. For the period range in the
[conditional prime pivot argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md)
that is already insufficient for half odds with a mask
chosen before each draw. Complementing a sparse row avoids
this particular loss, with a new false-mark cost below.

## Recovering the exact bit at altered inputs

Let \(W=\sum_{j\le J}c_j M_j,\ c_J=1\), or any mask of
that order in the Pascal basis. A multiplier of (1) starting
at \(C^{2J}\) makes this whole linear functional return
\(M_0(N)\), because \(B_N\) has no constant term on these
norms. The following constructions do not need a list of the
solutions or a decomposition of \(N\).

### A repeated prime in the existing wheel

Write \(T_p a(N)=a(pN)+[p\mid N]a(N/p)\). At a split prime,
multiplication by \(D_{i_p}\) on the full ideal series is
exactly \(T_p\) by the recurrence of the symmetric powers.
Seven is the norm of \(1+w\), so \(T_7^2 M_j=M_{j-1}\)
for \(j>0\) and \(T_7^2 M_0=0\). The square of the operator
returns to the same residue modulo 24, so the middle
index need not be in the selected class. Since \(7\nmid N\)
on the physical wheel, one obtains
\[
 M_0(N)=T_7^{2J}W(N)=
       \sum_{\ell=0}^J \binom{2J+1}{J-\ell} W(7^{2\ell}N)
       \pmod2.                                               \tag{5}
\]
Indeed expand \(C^{2J}\) into the basis
\(A_{2\ell}(1)=\sum_{u=-\ell}^{\ell}x^{2u}\) by taking
neighboring coefficient differences. The lower half of
binomial row \(2J+1\) has exactly
\(2^{\operatorname{popcount}(J)}\) odd entries. For \(J\)
a power of two the only scales are \(7^{2J}\) and
\(7^{2J-2}\). Each applies to the entire mask simultaneously.

For \(J=2^a\), one composite multiplier \(31\cdot7^{2J-1}\)
also works. Indeed \(A_{2J-1}(1)=C^{2J-1}\) by Frobenius,
and the prime \(31=5^2+6\) has odd index. Both primes are
in the wheel. This shape is short to specify but adds
\(\Theta(J)\) bits to a materialized norm.

### A single scalar from smaller prime multipliers

For each occupied bit \(a\) of \(J\) choose a distinct prime
\(p_a=r_a^2+6 z_a^2\) with \(\nu_2(z_a)=a+1\).
It is one modulo 24 and \(D_{i_{p_a}}\) has valuation
\(2^{a+1}\). Examples at bits 0, 1, 2 are
\(73=7^2+6\cdot2^2,\ 97=1+6\cdot4^2,\ 409=5^2+6\cdot8^2\).
Then \(L=\prod p_a\) gives \(W(LN)=M_0(N)\) when
\((L,N)=1\), in particular for factors in the split wheel
through \(2^{23}\). A prime of the proposed shape at \(a\ge10\)
is outside that wheel. At a smaller bit the actual prime
still needs to be checked. Charge generating and proving
every auxiliary prime.

For external primes the exact formula is
\[
             M_0(N)=\sum_{d\mid (L,N)} W(LN/d^2) .           \tag{6}
\]
This follows from the product of the distinct Hecke operators.
For each \(p_a>2^{23}\) the address stride \(S\) is a unit
modulo \(p_a\) and every row has fewer than \(p_a\) positions.
The two classes \(t_0+iS=\pm h/\sqrt2\bmod p_a\) suffice
since \(p_a=1\bmod8\). Precompute the two roots and the
inverse stride, then reduce the actual \(h,t_0\) and apply
the clip. Count these reductions for every prime and row.
With \(r_*\) external primes, at most \(2r_*\) indices per
row can be affected. If \(g_i\) of the primes hit index \(i\),
then \(\sum_i g_i\le2r_*\) and \(g_i\le r_*\). Convexity
bounds the extra terms by \(2(2^{r_*}-1)\) per row. This
charges all cases of simultaneous divisibility.

There is a size limitation if all multiplier primes must
come from the current wheel and the exact shift \(2J\) is
required. For an active principal split prime in the wheel,
\(a=\nu_2(i_p)\le10\) at sufficient precision, as
\(p\ge1+6\cdot4^a\). Then \(2^a/\log_2p<46\), using
\(2^{10}/(20+\log_2 6)<46\). Nonprincipal split primes
of \(\mathbb Q(\sqrt{-6})\) are \(5,11\bmod24\), hence inert
in \(\mathbb Q(\sqrt2)\) and at most 1,024 in the wheel.
Their form \(2a'^2+3b'^2\) gives \(\nu_2(a')\le4\).
The contribution in (2) is at most \(e\,2^{\nu_2(i_p)}\).
Thus any such wheel-supported multiplier with \(V(L)=2J\)
requires \(\log_2L>J/23\) for \(J>0\).

### Short deterministic shape with additional linear selectors

Take \(J>0\), write \(E\) for its occupied bit positions and
\(B\) for its bit length. Use the positive differences
\(\Delta=\{a-b:a,b\in E,\ a>b\}\), and put
\[
 c=\prod_{k\in\Delta}(4^k-1),\quad u_a=c\,2^{a+1},\quad
 \lambda_a=1+u_aw,\quad L_a=1+6u_a^2,\quad L=\prod_{a\in E}L_a.
\]
All \(L_a=1\bmod24\) are pairwise coprime. A common prime
at bits \(a>b\) would divide \(4^{a-b}-1\) and therefore
\(c\), contradicting \(L_a=1\bmod c\).

On positive pairs \(r,z\) of norm \(LN\) include in the
weight \(W\) the additional multiplier
\[
 \prod_{a\in E}\left([z=u_a r\bmod L_a]+[z=-u_a r\bmod L_a]\right)
             \quad\text{in }\mathbb F_2 .                    \tag{7}
\]
The two indicators test divisibility of \(r+zw\) by
\(\lambda_a\) and its conjugate. For example the quotient
by \(\lambda_a\) has coordinates
\((r+6u_a z,z-u_a r)/L_a\), and the second congruence
implies integrality of the first coordinate as well.
Expand (7) conceptually over signs. Pairwise coprimality
implies divisibility by the chosen product. Dividing by
that product bijects all selected oriented principal ideals
with those of norm \(N\), even when \(N\) shares factors
with \(L\). Conjugating the input permutes the sign choices,
so the positive-pair weight is valid. The gated ideal
polynomial is exactly
\[
                     B_N\prod_{a\in E}D_{i(\lambda_a)}.
\]
Since \(\nu_2(i(\lambda_a))=a+1\), the gated answer is
\(M_0(N)\). This requires no auxiliary primality proof.
For \(r_*=|E|\) the scale adds
\(O(r_* B\min(B,1+r_*^2))\) bits. For a single bit,
\(c=1\) and \(L=1+6\cdot4^{a+1}\). Even this case requires
an engine which sums the two additional congruences.

For \(J=1,\ W=M_1,\ N=31\), the positive pairs of
\(775=25\cdot31\) are \((7,11),(17,9),(25,5)\).
Their weights are \(1,0,1\). The gate modulo 25 keeps
the first two, restoring \(M_0(31)=1\). An initial hand
control at \(N=7\) failed to distinguish the gates,
since \((11,3)\) at 175 has paired index one.

## False marks of an uncorrected mask

The old composite charge uses the cancellation of *all*
directions of a semiprime. For example \(511=7\cdot73\)
has pairs \((5,9),(19,5)\) with paired indices 5 and 1
modulo eight. Thus \(M_1=1,\ M_0=0\). Its two centered
positions are \((31,-15),(23,-3)\). This small example
precedes the production wheel. The next estimate constructs
semiprimes clearing that wheel at the actual sizes.

Write \(P=2^b,\ R=2^s\), \(s\ge0\), and use the
[pooled parameters](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
\(K=166490646,\ D=2^{111490646},\ X_0=T'^2/2\) for
each row width. Allow a predetermined mask of density \(f_j\)
for each class \(N=D-1+2Dj\bmod 2DR\), \(0\le j<R\).
Continue to impose \(N=1\bmod3\). Define
\(v=R^{-1}\sum_j f_j(1-f_j)\). Fix integers
\[
 2b+512\le A<B=110000000-2(b+s)-512 .
\]
Assume GRH for the Dedekind zeta functions of the two ray
quotient fields below. These are additional assumptions
beyond the ordinary pooled price. For the 172 preassigned
draws the expected number of falsely marked composite
positions is at least
\[
                       1.02\log(B/A)\,v .                    \tag{8}
\]
The estimate uses only products of two distinct rational
primes and holds before any false marks cancel in a query.
The natural logarithm appears in (8).

### Counting the smaller and larger factors

Choose the smaller prime \(p\) in \([2^A,2^B)\) and the larger
prime \(q\) in \([2^{-128}X_0/p,X_0/p)\). Both exceed the
wheel cutoff and \(q>p\) since \(X_0>2^{2K-5}\). Require
both to split into principal ideals in \(\mathbb Z[w]\).
Give a rational prime half weight in each of its two oriented
ideal classes, or weight one if they agree modulo \(P\).

Use the [ray class calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md).
For \(p\) impose only the projective index \(u\bmod P\).
The principal scalar subgroup modulo \(P\) has index \(P\)
among principal classes, so the field has rational degree
\(4P\) including the class number and the quadratic base.
For \(q\) prescribe the index \(v'\bmod P\) and the norm
class \(N_j/p\bmod 6DR\), where \(N_j\) incorporates the
selector at three. The scalar kernel with norm one modulo
\(6DR\) gives rational degree \(DRP\). In fact the norm
image on the scalar subgroup consists of the \(DR/4\)
units one modulo eight and one modulo three. These fields
are Galois over the rationals since both kernels are stable
under conjugation. A signed index and compatible norm
specify a relative class. Conjugation exchanges the two
indices \(u,-u\), with orbit size one or two. The weighting
above makes the main terms per signed index exactly
\(\operatorname{Li}(y)/(4P)\) and
\(\operatorname{Li}(y)/(DRP)\), respectively.

Compatibility is precisely opposite parity of \(u,v'\).
An even projective index gives norm one modulo eight and
an odd one gives seven. Every prescribed index can be
realized by a local representative \(1+tw\) and multiplying
by rational unit squares supplies every compatible norm.
CRT imposes the condition at three. No other restrictions
on \(u,v'\) are needed.

For each weighted class, the [explicit Chebotarev
bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md) gives endpoint error at
most \(\sqrt y\log y\). Indeed the normalized log discriminant
is at most \(\tfrac12\log24+\log m_0\) with modulus \(m_0=P\)
or \(6DR\), below \(\log y\) throughout. Partial summation
at the smaller primes gives
\[
 \sum_{p\text{ at }u}\frac{\mathrm{weight}}p
       \ge (1-2^{-170})\frac{\log(B/A)}{4P}.
\]
The absolute error is at most \((4\log(2^A)+4)2^{-A/2}\),
and \(\log(B/A)>2^{-27}\). At the larger primes
\(X_0/p>2^{2(111490646+b+s)+507}\).
The two endpoint errors total at most
\(2\sqrt{X_0/p}\log X_0\), giving the lower
\[
          (1-2^{-127})\frac{X_0}{pDRP\log X_0}
\]
for the weighted count after allowing the lower endpoint
loss \(2^{-128}\).

### Actual marks in centered positions

For \(N=pq\) the four ideals give two positive pairs indexed
by \(\pm(u+v')\) and \(\pm(u-v')\). This includes coinciding
residues with multiplicity. Over the \(P^2/2\) ordered
opposite-parity input indices, the output signed indices
are uniformly distributed over *all* pairs of odd residues:
each has exactly two preimages, differing by \(P/2\) in
both coordinates. Hence a fraction \(2f_j(1-f_j)\) of
these index choices marks the composite. This equality
counts index choices; the analytic bounds give the lower
number of primes in each. Reversing either orientation
leaves the test unchanged, so the weighting counts each
product once.

Each factor is one or seven modulo eight, hence splits in
\(\mathbb Z[\sqrt2]\). The four ideals there have exactly
two centered signed positions in total. Indeed the ring is
norm-Euclidean, the norm-minus-one unit allows the positive
norm choice, and multiplication by the totally positive
units selects one centered point per ideal with \(h>0\).
Conjugation pairs the positions and \(t=1\bmod4\) picks
one of each pair. No boundary or zero coordinate occurs
for a nonsquare odd \(N\) in this class. The low congruences
give \(h=\pm1\bmod8\), and the [signed strips](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
place each position at one start and index for this width.

Multiplying the two prime counts, summing the indices and
classes and counting the two positions gives at least
\((1-2^{-126})X_0\log(B/A)v/(2D\log X_0)\) false positions
in the population at each width. Divide by its actual size
\(\delta C_0 T'^2/(9Dn)\), with \(C_0=20928507/33554432\)
and \(\delta=.12715188082853607\ldots\). The coefficient
of \(\log(B/A)v\) summed over the 172 widths exceeds 1.02,
using \(\sum n=8388518,\ C_0<.624,\ \delta<.128\),
\(\log X_0<333000000\cdot.694\). This proves (8).
The same calculation shows that the expected missed prime
positions are at least \(1.02\,R^{-1}\sum_j(1-f_j)\), by
applying just the larger field to prime \(N\) and counting
one centered position per prime. Both are first moments.

### Probability and effect on the prior price

For \(b+s\le1000000\), take \(A=40000000\). Then
\(\log(B/A)>.99\) and the mean \(\mu\) of just the false
semiprime count \(F\) in this subrange satisfies \(\mu\ge v\).
All such marks survive the [ordered-pair upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
with \(J_{\rm sieve}=40000000\). Only avoidance of the split
primes through the sieve level was used for that upper.
Its discrepancy exponents decrease at this reduced level.
Thus for the separate counts \(F_i\) within rows,
\[
 \sum_i\mathbb E F_i(F_i-1)
 \le 2\left(\frac{1.198}{.12715\cdot.2159\cdot39999960}\right)^2
                  \sum_i n_i(n_i-1)+172\cdot2^{-256}<1 .
\]
The stated width list gives \(\sum_i n_i^2<4.14\cdot10^{11}\).
Use masks fixed in advance as functions of the norm class,
so different draws are independent. Cauchy gives
\[
       \Pr(F>0)\ \ge\frac{\mu^2}{\mu^2+\mu+1}
                     \ \ge \frac{v^2}{v^2+v+1}.              \tag{9}
\]
For a common \(f=1/2\) this is at least \(1/21\). If each
mask is nonconstant and the highest active index in each has
at most six set bits, then \(v\ge63/4096\) and (9) exceeds
.00023. For \(b+s\le1024\) use instead \(A=2560\) in (8);
\(\log(B/A)>10\). Each nonconstant mask with at most
15 set bits in its highest index then gives, when used
across all classes, a mean exceeding .00030.

The [old calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
charges every false mark across all preassigned starts.
Its capacity above half is below .000156 and its entire
previous false debit is below .000071, or below .0000702
using \(\sum U_n<1.04\). Using the actual .00015544
margin, less than .000226 is available for a replacement
debit if all other terms are fixed. Thus the six-bit-order
case fails even with an exact all-false-event charge, and
the 15-bit-order case fails when charging the first moment.
A false mark can cancel or occur off the realized path.
These statements concern that pricing rule. They neither
lower-bound the probability that the decoder actually
returns a composite nor cover masks chosen from arbitrary
additional information about the current signed row.

## Cost and checks

The exact transformations (5)–(7) act on each retained
norm, hence commute with summing the full clipped mask.
Mask selection and scaling use known integers. They do
not confer a measured speedup. For example, two separate
calls per ordinary answer in (5) allow only
\(15612801/46\) to \(17612443/46\) T4 seconds per call
on average, before all scaling, reader validation and
retries. A single scaled call needs a coefficient procedure
covering its new norm class and additional selectors.
Enumerating the conic first would supply the very data
sought. None of these calculations reduces the deterministic
proof or independent replay costs.

For independent finite replay compare (1)–(4) with all
positive pairs, including nonprincipal split factors, zero
series, delayed carries and repeated prime powers. On
clipped toy strips test both choices of orientation, (5),
small proved prime multipliers and (7). Drop the gate at
five and the \(T_p\) correction on a multiple of \(p\).
Reject an identity on its first discrepancy. This is a
paper analysis with hand checks only, no new production
labels, arithmetic jobs or fitted model.
