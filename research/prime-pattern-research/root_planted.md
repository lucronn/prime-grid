# Planting the numerator before solving for the denominator

## Protocol · 2026-12-16

Use the [mixed-carry solver](root_mixed.md), \(m=2^{20}\),
\(n=332192807,\ k\le2^{28}\), 128-bit signed digits,
\(2^{159}<\ell<2^{192}\) and \(d=\pm\ell\).
Try prescribing the numerator and recovering the word
without computing the first field root. Test whether
the second root and the exact identity are automatic.
Demand a unit denominator on every prime. Any fallback
is charged at the previous price of 2.156382 seconds
per reached request, including all work.

1. Invert the cyclic carry equations modulo \(\ell\).
   Compare to solving at a supplied word on the reused
   TF64 grid. Test every monomial and binomial in the
   signed ternary alphabet at degrees two and four, on
   the first five filtered probes starting at 17.
   Use centered carries and denominator digits through
   \((\ell-1)/2\). Check every hit by direct
   substitution. Include the agent's counterexamples
   at 127 and 8191, testing both finite roots and
   positivity separately. Use no ranking labels for
   fitting and no untouched holdout.
2. With two opposite-parity carries test for a sparse
   numerator even when its coefficients are chosen after
   seeing the probe. Deform powers of the field generator
   by a formal variable while preserving all collisions
   in the square identity. A nonconstant deformation of
   the linear factor should force the other factor to
   vanish at exactly the same points. Check the
   determinant bound, predecessor, successor and wrap
   cases by field calculations at small degrees with
   many roots. Charge exceptional primes in the entire
   1,024-draw stream before any filtering.
3. With arbitrary carries examine runs void of numerator
   square terms. The scaled carries are congruent modulo
   \(\ell\). Bound contiguous Hankel determinants by
   Hadamard after removing powers of two and
   \(\ell^{r-1}\). Test whether condensation forces
   the 2-adic valuations to have a constant integer
   slope too far from \(rn/m\) for runs of 10,000
   cells. Check the argument at the boundary and seam.
   Test it by exhaustive short modular runs and direct
   determinants. If valid, quantify the restrictions on
   monomials, binomials and fixed templates. Distinguish
   adaptive from prespecified coefficients. The Mac
   tests use only small fields and exact size bounds.

### Additional checks before the run-length census

The prime-researcher agent suggested bounding the
characteristic polynomials on a plateau by using
all exterior powers of its rational companion.
Check the count at 128 and 144 steps and the effect
of allowing *every* pair of adaptive coefficients of
magnitude through \(2^{81}\) for binomials, testing
the original 32 eligible probes per candidate.
For the numerical audit, use odd primes through
127 and slopes \(n/m\) at \(m=4,8\) in the range
\(3m<n<4m\) with odd \(n\). Enumerate the nonzero
residue of each plateau and recover its unique
centered vector. Compare small contiguous minors to
direct determinants, including singular matrices.
Test the constant companion and the replaced-column
identity on guaranteed low-rank controls as well as
the modular sequences. Check the seam and sign
logic by constructing two spikes in each of the
same grids with \(\ell\le31,\ k=1,4\) and a
coefficient chosen modulo \(\ell\) to close the
cluster. No target-sized arrays.

## What a planted numerator determines

Let \(C=k2^n,\ N=C-1,\ z^m=1/C,\ T_i=2^{s_i}\),
\(s_i=\lfloor ni/m\rfloor\). Work in the radical
field and reduce at the [irreducible probe](root_mixed.md)
\(\ell\equiv1\bmod4,\ (C/\ell)=-1\). Write
\(A_*=\sum a_i T_i z^i,\ B_*=\sum b_i T_i z^i\).
The scaled carry \(y_i=T_iH_i\) satisfies
\[
 y_{i+1}-y_i=[z^i]\,2k(A_*^2-dB_*^2),\quad y_m=C y_0 .
\]
If \(P_i=[z^i]\,2k A_*^2\), then modulo \(\ell\)
\[
 y_0=N^{-1}\sum_i P_i,\qquad y_{i+1}=y_i+P_i .
\]
The [carry bound](root_radix.md) gives
\[
 \max|H_i|\le
 \frac{2^{305}(1+\ell)}{2^{316}-1}<\ell/2 .
\]
Thus centering \(y_i/T_i\bmod\ell\) specifies the
only possible **integer** word for the target box.
For a sparse square, a constant run of \(y_i\bmod\ell\)
can even be accessed by index. Still check every
coefficient needed to certify the full answer.

Without this bound, changing any lift \(J=\sum H_iT_i z^i\)
by \(\ell L\) changes the requested second square
\((A_*^2-(z^{-1}-1)J/(2k))/d\) by an invertible
multiple of \(L\) in the residue field. Its residue
can be prescribed freely. Exact squareness still
needs a separate check. Likewise, taking
\(J=2k(z^{-1}-1)U^2\) and parametrizing the resulting
square \(W^2,\ W=(z^{-1}-1)U\), gives
\(B_*=2Wt/(1-dt^2)\). For \(U\) integral at the
place \(z=1\) over prime \(N\), a unit denominator
requires \(t\) a unit with \(dt^2=1\bmod N\).
This parametrization needs the desired orientation.

Two examples from the prime-researcher agent take
\(k=1,\ m=2,\ u=T_1 z,\ u^2=1/2,\ A_*=1\).

* At \(n=13,\ d=13,\ H=(2,-4)\) even the centered
  word asks for \(B_*^2=10-10u\), positive at both
  embeddings but of norm \(50\), a nonsquare modulo 13.
* At \(n=7,\ d=-5,\ H=(1,6)\) the requested square
  is \(9/2+u\). Both embeddings are positive and the
  finite root is \(\pm(2-u)\). Its rational norm
  \(79/4\) is nonsquare modulo 11. No exact root
  exists. This example uses a noncentered lift.

The [planted solver](root_planted.py) used the 25
previous TF64 inputs and 125 requests. It tried each
ternary numerator with one or two nonzero digits up
to global sign, at degrees two and four. On the tiny
grid the carry bound need not hold. The protocol
selects the centered word alone. Of 2,500 attempts,
1,169 passed the second finite square and seven
verified, serving five requests. All 2,500 agreed
with reconstruction from the word alone. All hits
had exponent seven. At 127 the three identities are
\(8^2+29\cdot9^2=19N,\ 7^2+29\cdot8^2=15N\)
and \(15^2+29=2N\). The remaining four have
\(64d=N+(32\pm1)^2\). These small answers also
have sparse denominators, already excluded at size
by the [joint sparse proof](quotient_lift.md).

| Rule | Kept | Primes of 19 | Time through replay, ms |
| --- | ---: | ---: | ---: |
| Uniform | 25 | 19 | 0.135 |
| TF997 | 19 | 19 | 0.218 |
| Literal | 19 | 19 | 0.319 |
| Planted | 0 | 0 | 9.773 |
| Planted then literal | 19 | 19 | 41.952 |

Fallback paid for 96 of 101 powers. TF997, literal
and fallback had descriptive lift \(25/19\). Every
prime failed the full planted screen. A failed
attempt cannot certify a composite.

## Two carries force more than 19 numerator digits

Here \(N\) is a prime in the TF28 population.
Use \(H_i=\pm2\) at odd \(i\) and \(H_j=\pm1\)
at even \(j\), including zero, with no other carries.
The following obstruction allows the numerator
and both indices to depend arbitrarily on the
probe. It imposes no support bound on the denominator.

Modulo \(\ell\) in the degree-\(m\) field the first
square is
\[
 A_*^2=c z^{i-1}(1-z)(1+\rho z^{j-i}),
 \quad c=H_i T_i/(2k),\qquad \rho=H_j T_j/(H_i T_i).
\]
If the original equation has a common nonzero
square factor in this field it can first be canceled.
The statements about bounded integer lifts below
apply to the original mixed word and original digits.

### Lifting the collisions

Give each of the \(t\) occupied slots of \(A_*\)
a formal integer weight \(a'_l\), and the monomials
\(z^{i-1},z^{j-1}\) in the second factor after
distribution weights \(h_i,h_j\). Give the \(z\)
in \(1-z\) weight \(s\). Demand that terms reaching
the same slot modulo \(m\) have equal weight.
Multiplying each term by \(X\) to its weight then
preserves the identity over the Laurent polynomial
ring of the finite field. Anchoring one numerator
weight at zero leaves a solution modulo \(m\)
with \(s=1\) by taking actual exponents and
subtracting the anchor, twice on the right.

Eliminate the two \(h\)'s first. Within each slot,
equate its numerator pair sums. The two right-side
edges each join consecutive slots. If all four
endpoints touch numerator pairs, each edge adds
one pair-sum difference equal to \(s\). A slot
with a single right term has nonzero coefficient
and must touch a pair. The only other case is a
shared endpoint with no pair. The two outer slots
then give one difference equal to \(2s\).
There are at most \(t\) variables including \(s\).

Each row away from the \(s\)-column is a sum of
two oriented incidence differences. Multilinearity
and total unimodularity bound order-\(r\) minors
there by \(2^r\). The \(s\)-column has total
absolute mass at most two, giving the same bound by
expansion. If \(s\) were forced zero over the rationals,
it would be a pivot independent of the other columns.
A maximal independent square minor including this
column, chosen on a column basis, would be divisible
by \(m\) by the modular solution and the adjugate.
Thus \(2^t<m\) permits \(s\ne0\). In particular
\(t\le19\) suffices. Clear a Cramer solution for
\(s=1\), setting free variables to zero. The
numerator weights and \(s\) are bounded by \(2^t\)
and \(|h_j-h_i|\le6\cdot2^t<\ell\).

The two binomials in the lifted right side are now
\(1-zX^s\) and \(1+\rho z^{j-i}X^{h_j-h_i}\).
A constant second factor cannot absorb a simple
zero of the first. Both are separable away from
zero, so their nonzero roots must coincide.
Consequently \(h_j-h_i=\pm s\) and
\(\rho z^{j-i}=-z^{\pm1}\) with the same sign.
In the inverse case the right side at \(X=1\)
is \(-c z^{i-2}(1-z)^2\). Every nonzero scalar
is square in even degree and \(z\) is nonsquare
by its norm \(-1/C\). Odd \(i-2\) rules this out.

### The exact obstruction in the direct case

We must have \(j=i+1\bmod m\). Write
\(g_l=s_{l+1}-s_l\) and
\[
 \lambda=\begin{cases}
  \pm2^{g_i-1}& i<m-1,\\
  \pm k2^{316}& i=m-1 .
 \end{cases}
\]
Then \(\rho z^{j-i}=\lambda z\) in characteristic
zero and \(\lambda=-1\bmod\ell\). The first field
root has the form \(a z^L(1-z)\) with \(a\) a
scalar and \(L=(i-1)/2\) or \((i-1+m)/2\), since
\(z^{m/2}\) supplies the nonsquare scalar class.
All other digits vanish exactly by the box bound.
The ratio of the two integer digits must be
\[
 \frac{a_{(L+1)\bmod m}}{a_L}
  \equiv \frac{\lambda}{2^{g_L}k^{[L=m-1]}}\pmod\ell .
\]
After cancellation, numerator and denominator on
the right are bounded by \(\max(4,k)\). Hence
cross-multiplication gives equality over the
integers since \(2\max(4,k)2^{128}<\ell\).
Thus \(A_*\) contains the exact factor \(1+\lambda z\).

Its norm is \((C-\lambda^m)/C\). After removing
factors supported on \(2k\), the numerator comes
from
\[
 E=\begin{cases}
  k2^{n-m(g_i-1)}-1 & i<m-1,\\
  2^{842791}-k^{m-1} & i=m-1 .
 \end{cases}
\]
In the ordinary case \(E=7\bmod8\). At the seam
this holds for \(k=1\) too. For odd \(k>1\) in
the mask the seam value is negative and
\(|E|=2\bmod3\) since \(k=1\bmod3\).
For even \(k\), \(|E|/2^{842791}=7\bmod8\).
In all cases an odd prime \(p\nmid k\) divides
\(E\) to odd order. We have \(|E|<N\),
and \(\ell\nmid E\) from \(\lambda=-1\bmod\ell\)
and \(\ell\nmid N\). At some place over \(p\)
the valuation of \(1+\lambda z\) is positive
odd. The factor \(1-z\) is a unit there by its
norm \(N/C\). The exact right side has this odd
valuation while \(A_*^2\) has at least twice as
much. Their difference cannot equal \(d B_*^2\).
This completes the contradiction.

The agent supplied the elimination refinement,
inverse test and exact norm obstruction. The
[field audit](root_planted_sparse.py) checked 818
cases at degrees 8 through 64, including 394 roots,
16 inverse rejections, 38 ordinary direct cases and
four seams. Of 122 systems tested, 57 forced zero
and 65 lifted. The initial test missed 23 lifts
in small characteristic with unequal inseparable
multiplicities. For example \(m=8,\ell=5,C=2\bmod5\)
admits slope \(1/5\) at \(i=1,j=6,\rho=2\).
The corrected check allows powers of the characteristic
and checks the corresponding Frobenius relation.
The target Cramer bound avoids this issue.
The coefficient ratios and auxiliary odd parts
passed 24,838 ordinary and 1,034 seam checks.

Even before the exact obstruction, a direct case
would require \(\ell\) dividing one of
\(2^{315}\pm1,\ 2^{316}\pm1,\ k2^{316}\pm1\).
The first four supply at most one prime above
\(2^{159}\) each, the remaining two at most two
each per input. The [raw atom bound](root_power.md)
gives a union below \(2.12\cdot10^{-45}\) over
the 1,024 draws and all 7,766,338 candidates.
The exact contradiction at a prime requires no
randomness or prime-density model.

## Arbitrary carries and gaps in the numerator square

Let \(a=n/m\). For any interval of consecutive
indices \(j\) in \(0,\ldots,m\) where \(y_j\)
is constant modulo \(\ell\), either all carries
are zero or the common residue is nonzero.
Restrict to the latter case. Changing signs of
individual \(y_j\)'s is allowed if the new
residues agree. The only size information needed is
\[
 v_2(y_j)>aj-1,\qquad
 |y_j|<2^{aj-11.803}\ell .
\]
Indeed \(y_j\) is a multiple of \(T_j\). For the
second bound write \(y_j=T_{j-1}(F_{j-1}+H_{j-1})\)
using the [folded coefficients](root_radix.md).
Their sum in absolute value at a single slot
is bounded by \((1+2^{-150})2^{305}\ell\)
including the incoming carry. Use \(a-305>11.8037\)
and \(y_0=y_m/C\) at zero.

### An unconditional maximum length

For \(D_{r,t}=\det(y_{t+i+j})_{0\le i,j<r}\)
put \(B=a(rt+r(r-1))\). Every product in the
determinant has 2-adic valuation above \(B-r\).
Subtracting the first column from all others shows
that \(\ell^{r-1}\) divides the determinant.
Scale out the real powers of two by rows and
columns and use Hadamard to obtain
\[
 |D_{r,t}|\le
 \ell^{r-1}2^{B-r+W_r},\qquad
 W_r=192+r\bigl(\tfrac12\log_2 r-10.803\bigr).
\]
The same statements hold with distinct arbitrary
column offsets \(b_j\) in place of \(j\), adding
\(a\sum_j(b_j-j)\) to \(B\). Repeated columns
give zero. For nonzero minors it follows that
\(B-r<v_2 D_{r,t}\le B-r+W_r\).
In particular \(W_{23}<0\) and every order-23
minor of this form vanishes.

On an interval of length \(L\ge45\), start at
\(r=22\). If all order-\(r\) contiguous determinants
strictly inside the list are zero, trim one entry
of the sequence at either end and decrease \(r\).
Then all contiguous order-\((r+1)\) determinants
on the new interval vanish. At every step the
order-\(r\) list has length \(L-42\). By \(r=1\)
there must be an interior nonzero value. At this
first successful rank the condensation identity
\[
 D_{r,t}D_{r,t+2}-D_{r,t+1}^2
       =D_{r+1,t}D_{r-1,t+2}=0
\]
propagates nonvanishing both ways, including the
endpoints. Thus valuations are an arithmetic
progression of integer step. The narrow interval
above forces
\[
 (L-43)\,\operatorname{dist}(ra,\mathbb Z)\le W_r .
\]
The largest allowed \(L\) is **7,715** at \(r=5\),
followed by 2,726 at \(r=10\). The computation
uses rational upper bounds for \(\log_2\) via bit
lengths of integer powers. No independence
assumption on the carries is needed.

### A bound common to all positions in the probe stream

The prime-researcher agent suggested using all
exterior powers of the shift. The following bound
prices a single universal exceptional set for the
whole bank. For \(L\ge s+43\) choose \(s\) successive
shifts on the nonzero list just obtained. Write
\(H_t=(y_{t+i+j})_{i,j<r}\) for the Hankel matrix,
locally reindexing the start. There is one rational
companion matrix \(T\) with \(H_{t+1}=H_tT\).
Indeed consecutive matrices share \(r-1\) columns.
The final column solves a unique linear recurrence,
and the vanishing next-order determinant extends
the recurrence by one equation. The next invertible
matrix then determines the same coefficients.
Thus \(T^s=H_0^{-1}H_s\).

Each minor with row set \(I\), column set \(J\)
of size \(j\) in \(T^s\) is a determinant ratio.
Replace columns \(I\) of \(H_0\) with columns \(J\)
of \(H_s\). The change in \(B\) is
\(b=a(js+\sum J-\sum I)\). Put
\(w=192-17r/2\ge W_r\) for \(r\le22\). Then
the minor has magnitude at most \(2^{b+w}\)
and valuation at two at least \(b-w\).
Its reduced odd denominator divides the odd part
of \(D_{r,0}/\ell^{r-1}\), at most \(2^w\).
The statements follow by applying the mixed
column bounds to numerator and denominator.

Write the characteristic polynomial as
\(P(Z)=Z^r+c_1 Z^{r-1}+\cdots+c_r\).
On exterior power \(j\), conjugate by the diagonal
of \(2^{a\sum I}\) to cancel the index dependence
at the real and 2-adic places, working in an
algebraic closure at two. The ultrametric bound
on eigenvalues of this matrix gives
\(v_2(c_j)\ge B_j=\lceil ja-w/s\rceil\), since
its eigenvalues are the \(s\)-th powers of all
\(j\)-fold products of eigenvalues of \(T\).
At an odd prime \(p\) the same argument without
scaling gives \(v_p(c_j)\ge-w/(s\log_2 p)\).
The real row sum at \(j=1\) bounds every eigenvalue
in modulus by \(2^{a+(w+5)/s}\).

At \(s=128,144\) all coefficients are integral.
For the refinement \(s=80\), \(2^{w/s}<5\)
and the only possible denominator is three, to
exponent at most one. Set \(q=1\) when \(2w<3s\)
and \(q=3\) otherwise. Then \(q c_j\) is divisible
by \(2^{B_j}\). For each prefix \(c_1,\ldots,c_{j-1}\),
Newton's identity makes \(\operatorname{tr}(T^j)\)
vary in steps of \(j2^{B_j}/q\). Its magnitude is
at most \(r2^{A_j}\), with
\(A_j=\lceil j(a+(w+5)/s)\rceil\).
This bounds the number of possible polynomials by
\[
 \sum_{r=1}^{22}\prod_{j=1}^r
 \left(1+\left\lfloor\frac{2qr\,2^{A_j-B_j}}{j}
                    \right\rfloor\right).
\]
The recurrence applied to the common nonzero
residue forces \(\ell\mid qP(1)\). This integer
is odd, and its magnitude is below \(2^{7042}\)
by the real bound. The [weighted prime law](root_power.md)
charges at most \(3.14\log|qP(1)|/2^{192}\) for
all prime divisors of one value. The union includes
every \(k\), starting position, numerator and
denominator. No union over those choices is needed.

| Steps | Maximum length outside event | Polynomial count below | 1,024-draw event below |
| ---: | ---: | ---: | ---: |
| 80 | 122 | \(2^{153}\) | \(1.666\cdot10^{-5}\) |
| 128 | 170 | \(2^{110}\) | \(1.874\cdot10^{-18}\) |
| 144 | 186 | \(2^{102}\) | \(9.55\cdot10^{-21}\) |

### Consequences for one or two occupied slots

A single numerator term gives one nonzero jump in
the cyclic residue sequence. On either side it is
constant. At least one side exceeds 7,715 and must
be zero. Since \(y_m=C y_0\) with \(C\) a unit,
the other side is zero as well, a contradiction.
This excludes a monomial with **any carry word**.

For two terms take the shorter separation \(h\le m/2\),
slots \(t,\ u=t+h-wm,\ w\in\{0,1\}\), digits \(A,B\)
in the numerator alone. Unwrap by \(y_{i+m}=C y_i\).
At \(2t,2t+h,2t+2h\) the three jumps are proportional
to \(1,2x,x^2\), with
\[
          x=(B/A) k^w 2^{s_u+wn-s_t}\bmod\ell .
\]
If \(h=m/2\), the two different cyclic jumps are
both nonzero by nonsquareness of \(C\) and squareness
of minus one. Both intervening gaps are too long
even after a split at the seam, an impossibility.
Otherwise, if \(h\) exceeds twice the length limit,
the first two gaps must both be zero, contradicting
the middle jump. So \(h\) is at most twice the limit
and the remaining gap of length \(m-2h\) must vanish.
The sum of the jumps then yields \((1+x)^2=0\).
The two \(h\)-entry plateaux have opposite nonzero
residues. Negate the second and split the resulting
\(2h\) entries at the seam if needed, undoing any
common wrap factor on each piece. Thus \(h\) is at
most the length limit, halved if there is no split.

For digits up to \(2^b\), after a common sign there
are at most \(2\cdot2^{2b}\) ordered coefficient
pairs. The congruence
\[
              \ell\mid A+B k^w 2^{s_u+wn-s_t}
\]
has a nonzero right side for \(b\le128\), with at
most four choices of the weight at any given \(h\).
The logarithm of its magnitude is bounded by
\((317h+b+29)\log2\). For the 122 limit, divide
out common powers of two and three before counting
pairs. With \(D=2^b\), this replaces \(D^2\) by
\(D^2-\lfloor D/2\rfloor^2-\lfloor D/3\rfloor^2+
\lfloor D/6\rfloor^2\).

For one fixed candidate divide the resulting raw
weight bound by \(1/4-10^{-19}\), the [eligibility
floor](root_mixed.md) under Dirichlet GRH. At a
fixed position a random permutation of independent
draws still gives independent draws. Extend it with
fresh draws for the bound. The first 32 eligible
values in the extension are i.i.d. with this
conditional law. Finite success requires the full
32 in the original stream. Use the single-draw
necessary event alone in this product, then union
over 7,766,338 positions and add the universal
exception once. This avoids conditioning on the
absence of an exceptional polynomial.

* At 81 bits and length 170, the per-eligible bound
  is 0.300083 and the whole-mask probability is below
  \(1.452\cdot10^{-10}\). The agent independently
  reproduced the probability.
* At 82 bits and length 122 the per-eligible bound
  is 0.413748. The union costs \(4.225\cdot10^{-6}\)
  plus the exceptional bank. The probability that
  **any** position can answer all 32 this way is
  below **0.00002089**. The [setup risk](root_mixed.md)
  below \(1.52\cdot10^{-14}\) fits the rounding.
  An independent agent bound using a sharper prime
  mass and length 170 also falls below 0.000115.
* At 83 bits the current 122-length divisor bound
  exceeds one per eligible request. Arbitrary 128-bit
  binomials remain open at short separation. These
  limits concern a solver required to answer the
  whole bank. They grant no credit for discarding
  primes on an incomplete search.

### Reproduction and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_planted.py
/usr/bin/time -l nice -n 15 python3 -B root_planted_sparse.py
/usr/bin/time -l nice -n 15 python3 -B root_planted_gap.py
~~~

The [gap audit](root_planted_gap.py) checked 10,128
short modular sequences and 152,352 direct minors,
including 12,864 singular cases, 240 companion
steps and 300 exterior minors. The binomial audit
checked 1,560 ordinary and 520 wrapped pairs, with
1,040 clusters reaching or passing a square seam.
Apple M4, Python 3.14.6 and NumPy. Final runs
used 0.34, 0.51 and 1.09 CPU seconds respectively,
2.05 summed wall seconds and below 35 MiB peak RSS.
Earlier completed runs used 1.99 CPU seconds plus the aborted
small-characteristic checks, scratch and agent work.
No GPU, Colab, large modular powers or new holdouts.

The uniform projection is still 4,617,173 paths and
one replay for 50%, about **325,150 T4-years** before
overhead. Try the remaining short separations by
finding small rational representatives for the forced
ratio modulo \(\ell\), then check whether the
remaining exact denominator square is possible.
Include all costs of choosing the common multiplier.
The two-carry obstruction leaves dense and more
general carry constructions open.
