# Exact recurrence order of a fixed rational slope

## Statement · 2026-12-19

Take coprime positive odd \(s,t\), viewed at every dyadic period
\(P\ge4\) as the paired slope \(\rho=\pm s/t\bmod P\). Set
\[
 g=\gcd(s,3),\quad u=s/g,\quad L=g u^2+(6/g)t^2,\quad
 h=(L-1)/2,\quad P_n=4\cdot2^n.
\]
The [terminal trace](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
gives the ordinary \(7\bmod24\) series
\[
 H_{\rho,P}^{(1)}=X^7 P_{\rho,P}(y),\qquad
 X=q E(q^{24})=\sum_{\substack{j>0\ \mathrm{odd}\\3\nmid j}}q^{j^2},
 \qquad y=X^{24}.
\]
Write \(a_n=P_{\rho,P_n}(y)\) and put \(b_n=a_n\) for \(g=3\),
\(b_n=a_n+a_{n+1}\) for \(g=1\).

The first \(2h\) polynomials \(b_n\) determine a fourth-power
recurrence of **minimal order \(h\)**. For rational functions
\(C_i\in\mathbb F_2(y)\) it takes the form
\[
 b_{n+h}=\sum_{i=0}^{h-1} C_i^{\,4^{n-h+1}} b_{n+i},
 \qquad n\ge h-1.                                           \tag{1}
\]
The minimal order for \(a_n\) itself is \(h\) for \(g=3\)
and \(h+1\) for \(g=1\). Equation (1) uses at most \(2h\)
original seed polynomials for \(g=3\) or \(2h+1\) for \(g=1\).
All slopes with the same \(g,L\) share its coefficients.
The [two small slopes](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.md)
have \(h=2\) for \(3/1\) and \(h=3\) for \(1/1\).

## Rotate the conic, retaining the exceptional line

The series counts positive odd \(r,z\) with
\(r/z=\pm s/t\bmod P\), \(3\nmid r\) and energy \(N=r^2+6z^2\).
Choose signs with \(tr-sz=Pk\). Exactly one relative sign works
since \(2sz\ne0\bmod P\). Simultaneous sign chooses \(k>0\)
uniquely off the line \(k=0\). On that line the positive pair is
\((sj,tj)\) with \(j>0\) odd, so its contribution is
\[
 Z=\begin{cases}
 X(q^{s^2+6t^2}) & g=1,\\
 0 & g=3.
 \end{cases}                                               \tag{2}
\]
Here \(X(q^m)\) means substitution of \(q^m\) in \(X(q)\).
This term is independent of the period.

For \(k>0\) use \(w=(sr+6tz)/g\) and
\(\lambda=u t^{-1}\bmod L\). Both \(t\) and \(u\) are units
modulo \(L\) by coprimality, oddness and the definition of \(g\).
Also \(L\) is coprime to six. The transformed conditions are
\[
 \begin{aligned}
 N&=\big(gw^2+(6/g)P^2 k^2\big)/L,\qquad
 w\equiv\lambda Pk\bmod L,\qquad w\ \mathrm{odd},\\
 3&\nmid w\quad(g=1),\qquad 3\nmid k\quad(g=3).
 \end{aligned}                                             \tag{3}
\]
Indeed \(w\equiv sr\bmod3\) when \(g=1\), whereas
\(Pk\equiv tr\bmod3\) when \(g=3\). The inverse
\[
 r=\frac{s w+(6/g)tPk}{L},\qquad z=\frac{t w-uPk}{L}
\]
gives odd signed integers from exactly the indicated congruence.
For \(k=0\bmod L\), \(w\mapsto-w\) pairs the terms with no
fixed odd \(w\), so that whole class disappears modulo two.

Let \(I\) consist of all nonzero classes modulo \(L\) up to
sign, including nonunits. It has size \(h\). In the Laurent
field \(\mathbb F_2((q^{1/L}))\), use column vectors
\[
 A_i=\sum_{\substack{w\in\mathbb Z\ \mathrm{odd},\ w=i\bmod L\\
                       3\nmid w\ \mathrm{if}\ g=1}}
                     q^{g w^2/L},
 \qquad
 K_i=\sum_{\substack{k>0,\ k=\pm i\bmod L\\
                       3\nmid k\ \mathrm{if}\ g=3}}
                     q^{(6/g)k^2/L}.
\]
In \(A_i\) choose one representative of the paired class.
Negation of \(w\) proves independence of that choice. In \(K_i\)
use **both** residues with positive \(k\). For a unit \(v\) let
\((\Pi_v B)_j=B_{v^{-1}j}\). Then (2)–(3) give the exact identity
\[
 H_{\rho,P}^{(1)}=Z+A^{\mathsf T}\Pi_{\lambda P} K^{P^2},     \tag{4}
\]
with componentwise powers. Each matched product has integral
energy by (3).

## Remove the exceptional line

Write \(\sigma(x)=x^4\) and set
\[
 \Phi(v)=\Pi_2\sigma(v),\qquad B_0=K^{16},\qquad
 \ell(v)=X^{-7} A^{\mathsf T}\Pi_{4\lambda}v .
\]
Thus \(a_n=Z/X^7+\ell(\Phi^n B_0)\). For \(g=3\) take
\(B=B_0\), and for \(g=1\) take \(B=B_0+\Phi B_0\). Then
\[
 b_n=\ell(\Phi^n B).                                       \tag{5}
\]
For \(g=1\), recover \(a_n\) by adding \(b_0,\ldots,b_{n-1}\)
to \(a_0\). This avoids having to evaluate the separate series
in (2). Equivalently the difference \(a_n+a_{n+1}\) keeps odd
\(k\) in (3), since even \(k\) is exactly the specified lift.
By the two-child partition this difference is also the sibling
polynomial \(P_{\rho+P_n,2P_n}(y)\) for a fixed signed lift
\(\rho=s/t\). The sibling identity holds for either \(g\).

## Two invertible Moore matrices

Extend the Laurent field by finite constants as needed.
On a cycle \(i_j=2^j i_0\) of length \(m\) in \(I\), take a
basis \(\theta_1,\ldots,\theta_m\) of \(\mathbb F_{4^m}\)
over \(\mathbb F_4\). Form the block
\(U_{r,i_j}=\theta_r^{4^j}\) with \(0\le j<m\), using
separate rows for each cycle and zeros off the blocks. Then
\[
 U\Pi_2=\sigma(U),\qquad U\Phi(v)=\sigma(Uv).
\]
The wrap around the cycle follows from \(\theta_r^{4^m}=\theta_r\).
Each block is an invertible Moore matrix. In general for a
prime power \(Q\), the square matrix of \(x_r^{Q^j}\),
\(0\le j<m\), is invertible if the \(x_r\) are independent
over \(\mathbb F_Q\). Otherwise a column dependence would give
a nonzero polynomial \(\sum_{j<m}c_j T^{Q^j}\) vanishing on
their entire \(Q^m\)-element span, exceeding its degree.

Put \(\alpha=UB\) and \(\beta=\ell U^{-1}\), viewing \(\ell\)
as a row. Then \(b_n=\beta\,\sigma^n(\alpha)\). Within each
of \(\alpha,\beta\) the \(h\) entries are independent over
all finite constants.

* The \(K_i^{16}\) have disjoint nonempty supports since
  positive \(k\) fixes its paired class. For \(g=1\) the
  second term \(\Pi_2 K^{64}\) in \(B\) removes exactly the
  even \(k\) in every class. Odd representatives exist because
  \(L\) is odd. For \(g=3\) every class has representatives
  coprime to three since \(3\nmid L\).
* The \(A_i\) have disjoint nonempty supports as well. A
  signed square index has only one of its two signs in the
  chosen residue since \(L\) is odd and \(i\ne0\). The
  parity and three-conditions are compatible with every
  class by \(\gcd(L,6)=1\).

Disjoint supports prove independence before the invertible
constant changes of basis. The common nonzero row multiplier
\(X^{-7}\) preserves it. In particular the matrix
\[
 M_{n,i}=b_{n+i}^{\,4^{h-1-n}},\qquad 0\le n,i<h             \tag{6}
\]
is invertible. Its row-column factorization is
\[
 M_{n,i}=
    \sigma^{h-1-n}(\beta)\,\sigma^{h-1+i}(\alpha).
\]
The first factor is a transposed Moore matrix with reversed
rows. The second is a Moore matrix with every entry raised
to \(4^{h-1}\).
Both determinants are nonzero. Only nonnegative fourth powers
occur in this proof.

## Minimality and finite recovery

The first \(h\) columns \(\sigma^i(\alpha)\) form a basis.
Write \(\sigma^h(\alpha)=\sum_{i<h}c_i\sigma^i(\alpha)\).
Applying \(\sigma^n\) and then \(\beta\) gives
\(b_{n+h}=\sum_{i<h} c_i^{4^n} b_{n+i}\). A shorter relation
of this form would make the corresponding leading columns of
(6) dependent, by raising row \(n\) to \(4^{h-1-n}\). The
same proof works on any tail by replacing \(\alpha\) with
\(\sigma^j(\alpha)\) for the starting index \(j\). Thus
allowing a finite exceptional prefix cannot lower the order.

For \(C_i=c_i^{4^{h-1}}\) the first \(h\) equations become
\[
 \sum_{i<h} b_{n+i}^{\,4^{h-1-n}} C_i
       =b_{n+h}^{\,4^{h-1-n}},\qquad 0\le n<h.               \tag{7}
\]
All entries are polynomials in \(y\), transcendental over
the finite field by positive valuation. Invertibility puts
each \(C_i\) in \(\mathbb F_2(y)\) and proves (1).
Equations (6)–(7) use only \(b_0,\ldots,b_{2h-1}\). For
fixed \(g,L\) the column \(\alpha\) is independent of the
slope, so a single slope determines their common recurrence.

## Raw series, finite filters and arithmetic subsequences

For \(g=1\) the undifferenced sequence \(a_n\) uses
\(UB_0\) with an extra entry 1 and \(\beta\) with an extra
entry \(Z/X^7\). The constant 1 is independent of the
positive-order entries. After removing the common multiplier
\(X^{-7}\), the new row entry is \(X(q^L)\), supported at
\(w^2/L\) for \(w=Lj\) with \(j>0\) odd and \(3\nmid j\).
This is precisely the missing zero residue, disjoint from all
the \(A_i\). The two Moore factors therefore have full size
\(h+1\). For \(g=3\) the original series is already \(b_n\).

More generally, let \(e_j\in\mathbb F_4\) be finitely supported
for \(j\ge0\), with some \(e_j\ne0\). The exact order of
\(\sum_j e_j a_{n+j}\) is
\[
 h+\mathbf 1_{\{g=1,\ \sum_j e_j\ne0\}} .
\]
The input before applying \(U\) is now
\(\sum_j e_j\Phi^j B_0\), since \(\sigma\) fixes \(e_j\).
In the \(j\)-th term the square index \(k\) becomes \(2^j k\)
and the paired class changes by exactly the same multiplier.
Supports between distinct coordinates stay disjoint. For the
least \(j_0\) with \(e_{j_0}\ne0\), every paired class contains
positive indices of two-adic valuation \(j_0\), also coprime
to three when required. Only that term can supply them. Thus
all \(h\) coordinates survive, and (2) contributes the extra
dimension precisely when its multiplier is nonzero.

For any such sequence, restricting to \(n=n_0+mr\) with
\(m\ge1,\ n_0\ge0\) preserves its exact order under the
natural \(4^m\)-power recurrence in \(r\). Replace the column
by its \(4^{n_0}\)-th power and use the Moore argument over
\(\mathbb F_{4^m}\). Independence over all finite constants
ensures both factors remain invertible.

## Combining slopes with the same parameters

For fixed \(g,L\), combine the \(b_n\) at several slopes
with weights \(e_\lambda\in\mathbb F_4\). Put
\[
 D=\sum_\lambda e_\lambda\Pi_\lambda,\qquad J=UDU^{-1}.
\]
The exact order of the combination is \(\operatorname{rank}D\).
Indeed \(\sigma(J)=J\) because \(D\) commutes with \(\Pi_2\)
and \(U\Pi_2=\sigma(U)\). With
\(\beta_0=X^{-7}A^{\mathsf T}\Pi_4 U^{-1}\), the combined
sequence is \(\beta_0 J\sigma^n(\alpha)\). Thus its matrix
(6) has \(J\) between two invertible Moore factors. For a
direct recurrence of order \(r=\operatorname{rank}J>0\),
factor \(J=RS\) over \(\mathbb F_4\) with \(R\) of full
column rank \(r\) and \(S\) of full row rank \(r\). The
entries of \(\beta_0R\) and of \(S\alpha\) are respectively
independent over all finite constants. Apply the previous
proof at size \(r\). Rank zero gives the zero sequence.
For raw \(a_n\) the same argument with \(B_0\) adds one
dimension if \(g=1\) and the weights sum to a nonzero value.

For the binary sum of two distinct slopes in this system put
\(\delta=\lambda_2/\lambda_1\bmod L\),
\(L_\pm=\gcd(L,\delta\pm1)\). Since
\((g\lambda_i)^2=-6\bmod L\), the ratio squares to one
and \(L_-L_+=L\) by oddness. Its permutation on paired
classes fixes \((L_-+L_+-2)/2\) points by counting the
nonzero solutions to \((\delta\pm1)i=0\bmod L\) up to sign.
Each remaining two-cycle contributes rank one to
\(I_h+\Pi_\delta\). The order of the sum is therefore
\[
 \operatorname{rank}D=(L_--1)(L_+-1)/4 .
\]

## How many slopes have a small recurrence order?

For fixed \(g,L\), each representation
\(g u^2+(6/g)t^2=L\) supplies a root
\((g\lambda)^2=-6\bmod L\), taken up to sign. Distinct
positive primitive representations give distinct paired
roots. In fact equality would give \(L\mid ut'\pm u't\),
where Cauchy–Schwarz bounds \(ut'+u't\le L/\sqrt6<L\).
Only equality of the two fractions is possible. Since
\(\gcd(L,6)=1\), each prime power dividing \(L\) has at most
two roots, which are units. Thus at most
\(2^{\omega(L)-1}\) slopes share these parameters, with
\(\omega\) the number of distinct prime divisors. For example
\(7^2+6\cdot1^2=1^2+6\cdot3^2=55\) gives slopes \(7\) and
\(1/3\) in one system.

For \(h\le H\), put \(R=2H+1\). Count the positive odd
primitive points in the two ellipses
\[
 \begin{array}{ll}
 u^2+6t^2\le R, & 3\nmid u\quad(g=1),\\
 3u^2+2t^2\le R, & 3\nmid t\quad(g=3).
 \end{array}
\]
Each has first-quadrant area \(\pi R/(4\sqrt6)\) and the same
admissible density
\[
 \frac14\cdot\frac23\prod_{p\ge5}(1-p^{-2})
   =\frac{3}{2\pi^2},
\]
where the product runs over primes. Indeed the parity and
three-conditions specify residue classes modulo six.
Möbius inversion for common divisors coprime to six adds
a boundary error \(O(1+\sqrt R/j)\) for each divisor
\(j\le\sqrt R\), and the omitted density tail costs
\(O(\sqrt R)\). Together the two ellipses give
\[
 \frac{3R}{4\pi\sqrt6}+O(\sqrt R\log R)                      \tag{8}
\]
distinct rational slopes. Reduction to paired slopes modulo
\(P\) can only decrease the count. It is injective when
\(P>3R/\sqrt6\), since
\[
 st'+s't\le
 \sqrt{(s^2+6t^2)(s'^2+6t'^2)}/\sqrt6\le3R/\sqrt6
\]
and a coincidence would force \(P\mid st'\pm s't\).
Thus these rational slopes occupy \(O(H/P)\) of the \(P/4\)
paired classes for large \(P\). Including their one-bit
siblings at most doubles the count. By the exact rank theorem,
this counts the fixed rational lifts of order at most \(H\)
for (1). Combinations of different slopes can have smaller
order as above. The result concerns a sequence across periods,
so it gives no lower bound on work at one supplied period.

## Cost and falsification

The degree theorem makes each seed exact by triangular
extraction through energy \(7+24(P^2-16)/48=P^2/2-1\).
The last sufficient period is \(4\cdot2^{2h-1}\) for
\(g=3\) or \(4\cdot2^{2h}\) for \(g=1\). Thus generic seed
recovery already grows exponentially in \(h\). The recurrence
also leaves the cost of extracting one query from the resulting
powers of \(X\) open.

A finite check should reconstruct the rank and coefficients
from the stipulated seeds, predict the next unseen period and
compare all its coefficients with direct positive pairs. For
\(g=1\), retain the exceptional line in a direct check of (4)
and omit it as a negative control. A single discrepancy
rejects the relevant identity. No primary candidate tests,
training, proof timings or production speedup enter this
paper calculation.
