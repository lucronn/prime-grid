# Finite ranks after removing the common dyadic digits

## Question and scope · 2026-12-19

Can a short exact linear state generate the primitive norm
coefficients after dividing out the low power of two, or
after fixing the remaining low multiplier? Test a fixed
transition with linear output, including a singular transition,
on the whole finite section it claims to generate. Separately
test a representation as a sum of products of independent
functions of the low and high digits. Each test uses the
primitive coefficient **after** all representations have
been counted and canceled.

Use the [near-square law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
and [one-wrap population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.md).
Put
\[
 \begin{split}
 d&=166094357,\quad D=2^d,\quad J=D/4,\quad T=2^{2048},\\
 X&=2^{332192808},\quad Z=X/D=2^{166098451},\\
 b_u&=7\cdot2^{2045}+3+6u,\qquad 0\le u<Q,\\
 Q&=(2^{204}-125\cdot 2^{103}+1)^{10},\quad
                2^{2039}<Q<2^{2040}.
 \end{split}
\]
For \(Z/2\le c<Z,\ c=1\bmod6\), let \(W(c)\) be the
parity of the primitive positive \(x^2+3y^2=Dc-1\) count.
The [prime-power argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
applies to this full interval. The label is seven modulo
24 and below \(X\). An odd count requires a split prime
power \(p^e\) with \(e\) odd. Then \(p=-1\bmod D\),
since odd powering is bijective on the dyadic units.
But \((D-1)^3>X\). Thus
\[
              W(c)=[Dc-1\text{ is prime}].
\]
In particular even a single forced small divisor erases
the coefficient. The physical addresses satisfy
\[
              c_u=b_u+Jb_u^2 .
\]
They use only one high value per low digit. In a full
section the two digits can be varied independently.

## A finite test for one ordinary progression

Let \(w_0,\ldots,w_{B-1}\) be \(W\) on consecutive
members of an arithmetic progression of \(c\)'s in this
interval and residue class. Suppose its step has no prime
factor above three. Use the rectangular Hankel matrix
\[
     \mathcal H=(w_{i+j})_{0\le i<F,\ 0\le j\le B-F},
                   \qquad F=\lfloor B/2\rfloor .
\]
For a prime cutoff \(Y\) let \(s\) be the number of primes
\(5\le q<Y\). For any integer \(l\ge1\) with
\[
        Yl\le F,\quad 2^s>l,\quad
        w_i=1\text{ for some }l\le i<B-l,                    \tag{1}
\]
the Hankel rank and homogeneous recurrence order both
exceed \(l\) over any field of characteristic two. The
rank lower bound holds over characteristic zero for
both the bits and the original **integer** primitive
counts, by lifting an odd minor.

Here is the specialization of the earlier
[zero-progression argument](quadratic_line_radius_recurrence.md).
Each \(q\) forces one zero class of indices modulo \(q\),
since \(Dc-1\) is affine of unit slope there. Suppose the
first \(l+1\) columns are dependent over \(\mathbb F_2\).
Using the last nonzero coefficient gives a recurrence of
order \(e\le l\) on the first \(F+e\) terms. If \(e=0\)
the first \(F\) terms vanish. Otherwise extend the
recurrence indefinitely. Each zero progression has at
least \(e\) consecutive samples in the original prefix.
The subsequence has a transition of dimension \(e\)
given by the \(q\)-th power, so Cayley–Hamilton extends
all those zero progressions indefinitely.

Beyond index \(e-1\), zero eigenvalues are gone. Over the
algebraic closure, on each fixed phase modulo a power of
two \(E\ge e\), the sequence is a sum of distinct nonzero
exponentials \(\lambda^i\) with fixed coefficients. This
follows by raising each unipotent part to \(E\). If the
tail is nonzero, fix a phase with nonempty support of size
at most \(e\). For each \(q\), intersect the phase and its
zero class by CRT. Vandermonde independence at stride
\(Eq\) forces cancellation within each fiber of
\(\lambda\mapsto\lambda^q\), since \(E\)-th powering is
injective. No occupied fiber can be a singleton.

In one occupied coset of the roots of unity of order
dividing \(\prod q\), write frequencies relative to a
common base as a product of \(q\)-th roots. These
coordinates are unique by coprimality. Holding the other
coordinates fixed, each occupied coordinate line contains
at least two points. Splitting successively on coordinates
therefore gives at least \(2^s\) support points, impossible.
Thus the prefix vanishes from index \(l\) through \(F-1\).
If the rank is at most \(l\), apply the same argument to
the reversed matrix, whose first columns correspond to
the reversed stream. For odd \(B\), include the middle
term by taking the transpose on the forward side so that
the row count there is \(B-F+1\). This excludes every
index in (1). Hankel rank is unchanged by extending the
field, and a recurrence of order \(l\) makes every later
column dependent on the preceding \(l\).

The [Rosser–Schoenfeld bound](https://doi.org/10.1215/ijm/1255631807)
\(\pi(x)>x/\log x\) for \(x\ge17\) gives more than
190 million available primes for \(Y=2^{32}\) and more
than 5,800 for \(Y=2^{16}\). Both endpoints are composite.
Only counts of primes are needed.

## Three choices of digit length

The table gives strict lower bounds on rank and order
if there is a prime label in \(5X/8<Dc-1\le7X/8\) on
the specified line. This inner interval puts the witness
well inside the range in (1).

| Consecutive inputs on the line | Number \(B\) exceeds | \(Y\) | Rank exceeds |
| --- | ---: | ---: | ---: |
| \(c=1\bmod6\) | \(2^{166098447}\) | \(2^{32}\) | \(2^{166098414}\) |
| \(c=b_u+Tt,\ t=2\bmod3\) at fixed \(u\) | \(2^{166096400}\) | \(2^{32}\) | \(2^{166096367}\) |
| \(c=b_u+Jt,\ t=1\bmod3\) at fixed \(u\) | \(2^{4093}\) | \(2^{16}\) | \(2^{4076}\) |
| \(c=b_u+Jt,\ t=1\bmod24\) at fixed \(u\) | \(2^{4090}\) | \(2^{16}\) | \(2^{4073}\) |

Indeed \(B\) is \(Z/(2\Delta c)\) within one for
\(\Delta c=6,3T,3J,24J\) respectively. One has
\(Z/J=2^{4096}\). The high digit \(t=b_u^2\) belongs
to both of the last two lines. The second line uses
\(t=(J/T)b_u^2\) at that same point. The residue
requirements follow from \(b_u=5\bmod6,\ T=4\bmod6,\)
\(J=2\bmod6\). Also \(7/8<b_u/T<.899\), so every
physical label lies in the stated inner interval.
Thus one physical prime suffices for all four conclusions
on its own lines, without an analytic distribution
assumption. Fixing every low digit through the long gap
of zeros still leaves high-digit rank above \(2^{4073}\)
on an occupied line even after the square class modulo
24 is imposed. This is the rank of a line allowing all
those high digits. Sampling only their one prescribed
square does not give a Hankel matrix of that line.

## Simultaneous prime supply under Dirichlet GRH

The first two rows also admit a conditional conclusion
without assuming any physical prime. Take \(j\ge1\),
an odd residue \(r\bmod2^j\), and require \(c=r\bmod2^j\)
and \(c=1\bmod6\). This is one reduced label class modulo
\[
          m=3D\,2^j,\qquad \varphi(m)=D\,2^j .
\]
The classes for different odd \(r\) are distinct.
Apply the [sharp simultaneous character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
under Dirichlet GRH with the common interval
\((5X/8,7X/8]\). The proof there applies with
\(K=\log_2(\sqrt X)=166096404\) in place of 166490646.
In particular for \(m\le X\) its dyadic-band bound
\(\log(2X(3+|t|))<2^{30}(1+i/K)\) on
\(2^i\le1+|t|<2^{i+1}\) still holds, and the kernel
sum uses \(2(K+1)+4\) with the smaller \(K\). The
endpoints lie in its range. Thus the sum over classes
of squared errors in the prime log weights is below
\(2^{210}X\), with main term \(X/(4\varphi(m))\) per
reduced class.

Call a class deficient if it has less than half that
main term. The number of deficient classes is below
\[
       2^{216}\frac{\varphi(m)^2}{X}
          =2^{\,2j-3878},                                   \tag{2}
\]
since \(X/D^2=2^{4094}\). In every other class there
are at least \(X/(8D2^j\log X)\) primes in the interval.
For \(j\le1939\) there are no deficient classes.
In particular \(j=1\) gives the first rank claim.
For \(j=2048\) fewer than \(2^{218}\) low digits are
exceptional. Every other actual \(b_u\) has more than
\(2^{166096372}\) prime witnesses on its **unrestricted**
second line, using \(\log X<2^{28}\). The estimate is
simultaneous even if the exceptional set is chosen
after inspecting the prime positions. At \(j=d-2\)
the error budget alone gives no such guarantee.

## A cut across the actual multiplier and square

Consider the finite binary matrix
\[
      M_{u,v}=W(b_u+Jb_v^2),\qquad 0\le u,v<Q .
\]
The low digits, the intervening zeros and the high
squares all occur in the physical family. The diagonal
is precisely its indicator. This tests a proposed
factorization valid at all cross combinations of the
two digits. Let \(\delta\) be its true fraction of
nonzero diagonal entries. The following implication
uses only that fraction. For any \(s\) distinct
primes \(5\le q<X/2\) with product \(R\),
\[
        \boxed{\displaystyle
        \operatorname{rank}M\ \ge\
           \frac{\delta(3/2)^s}{1+R/Q}.}                      \tag{3}
\]
The proof adapts the [CRT minor](quadratic_line_radius_strip_singular_grid_cmspinoddeisminor.md)
to a nonlinear relation between the two digits.
For each prime the wrong row for column \(v\) is
\[
        u=f_q(v)=\frac{D^{-1}-7\cdot2^{2045}-3-Jb_v^2}{6}
                       \pmod q.
\]
It makes the cross label divisible by \(q\). Here take
\(q<X/2\) to ensure compositeness. This is a quadratic
map with indegree \(d_q(v)\le2\). A prime diagonal
cannot be a fixed point.

Choose a random set at this coordinate. Give each
directed edge \(v\to f_q(v)\) probability \(1/(2q)\),
selecting its two endpoints or just one at a loop.
Give a singleton \(v\) the additional probability
\((2-d_q(v))/(2q)\). The probabilities sum to one
since \(\sum_v d_q(v)=q\). Each nonfixed vertex is
included with probability
\((1+d_q(v)+2-d_q(v))/(2q)=3/(2q)\).
Choose independently across primes. At least
\(\delta Q/\lceil Q/R\rceil\) distinct residue
tuples contain a prime diagonal. Their expected
number in this product of sets is therefore at
least the right side of (3).

Fix a box attaining the average. In each two-point
set put the image first, then the preimage. Order
the surviving tuples lexicographically and keep one
prime diagonal index per tuple. In an earlier row
and later column their first differing coordinate
forces the small divisor in that cross label. All
these entries vanish and the diagonal entries are
one. This gives a triangular minor over every field.

For example take **any** 184 distinct primes through
2048 prime to six. The same elementary prime count
supplies more than enough, and \(R<2^{2024}\).
At \(\delta>2^{-26}\) equation (3) exceeds \(2^{81}\).
For a sharper choice take the first 230 primes at
least five, ending at 1459. Their product has 2034
bits, as can be checked by multiplying the primes
through 1459 after omitting two and three. Hence
\[
       \operatorname{rank}M>
       \frac{2^{-26}(3/2)^{230}}{1+2^{-5}}>2^{108}.
\]
The [modeled global density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md)
implies this premise even after the tiny endpoint loss
in the one-wrap population. Dirichlet GRH on the
ordinary progressions above does not supply it.

## The earlier cut has large rank under GRH alone

If the proposed factorization accepts **all** high
digits after the first 2048 bits, use \(W(b_u+Tt)\)
with \(t=2\bmod3\) as the matrix instead. Its rank
exceeds \(2^{205}\) under Dirichlet GRH alone.

Choose the first 206 primes at least five. The last
24 omitted from the 230-prime list all exceed 512,
so \(R=\prod q<2^{2034-24\cdot9}=2^{1818}\).
Apply the proof of (2) at
\(j=2048\) with the modulus enlarged by \(R\).
For each \(u\) and each unit label residue \(\rho\bmod R\)
there is one reduced class. These pairs give distinct
classes. The number of deficient pairs is below
\(2^{218}\varphi(R)^2\), so for some common \(\rho\)
fewer than \(2^{218}\varphi(R)<2^{2036}\) indices
are deficient. In every other row \(u\) choose a
high digit \(t_u\) with a prime in the inner interval
congruent to \(\rho\) modulo \(R\). All cross entries
stay in the outer band since changing the low digit
moves a label by less than \(DT<X/8\).

At each \(q\mid R\) choose a uniform translate of
\(\{0,\rho/(6D)\}\bmod q\), independently. At least
\((Q-2^{2036})/\lceil Q/R\rceil\) distinct residue
tuples have an eligible row. The expected number
in the translated box is at least
\[
        2^{206}\frac{1-2^{2036}/Q}{1+R/Q}>2^{205}.
\]
Order each pair with its translated zero first.
For an earlier row \(u\) and a later row \(v\), at
their first differing coordinate
\(D(b_u+Tt_v)-1=\rho+6D(u-v)=0\bmod q\).
The prime diagonal and forced zeros give the rank
claim. In particular the chosen columns cannot
coincide.

## Cost and unresolved step

The bounds charge an explicit linear transition or
a separated sum by its dimension. Even one bit per
coordinate of a materialized state of dimension
\(2^{108}\) exceeds the \(2^{74}\) idealized operation
allowance if each coordinate must be visited. A
factored arithmetic rule can still have very high
linear rank. The actual requested moments use only
the matched pairs \(u=v\), and a rule correct just
there can ignore every forced cross entry. A useful
next test is an evaluator exploiting \(t=b_u^2\)
throughout the calculation, including the primitive
gcd filter and both terminal weights. The preceding
paper bounds provide no measured speedup or change
to proof and replay costs. No timing or arithmetic
job was used.
