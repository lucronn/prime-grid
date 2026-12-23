# Exact Hecke contractions of the isolated square term

## Protocol · 2026-12-19

For the [scaled mask](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryscale.md)
try to discard **every** lower term before reading a coefficient at a
different input. Check whether the resulting section is the ordinary
parity, an angular mask, or outside the angular family. Compare with the
full mask and with direct positive pairs at clean inputs. Reject an
all-slot identity if one admissible position disagrees. A reduction in
the number of terms is useful only if the remaining scalar has a priced
algorithm. The theorems below concern exact binary coefficients.
The [finite checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.py)
include the repeated-seven and single-prime controls.

Work over the binary field. Use the notation of the
[degree calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydegree.md)
and the [angular moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md).
Thus
\[
 X=\sum_{r>0,\,(r,6)=1}q^{r^2},\quad G=X^3,\quad Y=X^{24},
 \quad B(j)=\sum j_i4^i,\qquad H_J=X^7Y^{B(J)}.
\]
Here \(G=\sum_{s>0\ {\rm odd}}q^{3s^2}\). Write \(O=X^7=M_0\)
for the ordinary parity and \(T_p=U_p+V_p\) with
\(U_p f(n)=f(pn)\) and \(V_p f(n)=f(n/p)\), taking zero on
nonintegral arguments. In this note \(A=T_7,\ B_*=T_{13}\).
At every input prime to \(p\), \(T_p\) gives exactly the section.
It also specifies the correction at multiples of \(p\).

## The lower terms do cancel at selected scales

For every integer \(J\ge0\),
\[
                     A^{2J}H_J=O.                            \tag{1}
\]
For \(J=2^a\), \(H_J=X^7Y^{J^2}\) is the isolated high term
of **any** one-child mask at period \(8J\). At \(7\nmid N\),
\[
 O(N)=H_J(7^{2J}N)+H_J(7^{2J-2}N).
\]
At \((N,217)=1\) there is also a single call
\[
                    O(N)=H_J(31\cdot7^{2J-1}N).              \tag{2}
\]
Both factors are in the physical wheel. These formulas return the
ordinary bit on arbitrary subintervals and pooled masks by linearity.
They make the same lower block disappear that survives at many
individual prime multipliers. In these two identities the input grows
by \(\Theta(J)\) bits.

### Filtration on powers congruent to one modulo six

Set \(E_j=X^{1+6j}\) and write \([a,b]=E_{B(a)+2B(b)}\),
of height \(a+b\). Order by height, then \(b\), both increasing.
The powers are independent by their first exponents. By
[Monsky, Theorem 2.17 and Lemma 2.19](https://arxiv.org/pdf/1508.07523v2#page=6)
each \(T_p,\ p>3\), on \(X^k,\ (k,6)=1\), returns a sum
of powers \(X^l\) with \(l\le k,\ l=pk\bmod24\), and
\(A_j=A E_j\) obeys
\[
 A_{j+8}=X^{48} A_j+X^{12} A_{j+2}+X^6 A_{j+1}.
\]
The first eight entries, starting at zero, are
\[
             0,\ E_0,\ 0,\ E_2,\ E_1,\ E_4,\ E_3,\ E_6 .
\]
These can be obtained by comparing the allowed output coefficients
through degree \(1+6j\) using \(X=q+q^{25}+q^{49}+\cdots\).
The indices differ from those for powers five modulo six.
Write \(A_j=X^{-2}C_{2j+1}(G)\), so \(E_j=X^{-2}G^{2j+1}\).
The starting polynomials \(C_n\) are
\(0,t,0,t^5,t^3,t^9,t^7,t^{13}\), and the recurrence is
\(C_{n+16}=t^{16}C_n+t^4 C_{n+4}+t^2 C_{n+2}\).
They satisfy condition (1α) through \(n<16\), so
[Monsky's general recurrence theorem, Theorem 4.1](https://arxiv.org/pdf/1604.02622v2#page=8)
gives the following rule at all indices. The operator \(A\) lowers
height by at least one. At \(a>0\) the result on \([a,b]\)
starts with \([a-1,b]\) and has only earlier terms.

The same height bound holds for \(B_*\). Here are details since
the monomial basis differs from the one used in the reference.
Let \(S_m\) denote the span of height below \(m\).
A nonzero element of \(\ker A\) has leading term \([0,b]\)
in the above order. Indeed all earlier terms under \(A\) would
miss the predicted leading \([a-1,b]\) if \(a>0\). Its degree
in \(X\) is exactly \(1+12B(b)\), since \(B\) is increasing
and superadditive. Thus the kernel on \(S_{m+1}\) has dimension
at most \(m+1\). Dimension counting gives \(A S_{m+1}=S_m\).
Assume inductively that \(B_* S_m\subset S_{m-1}\). For
\(f\in S_{m+1}\) choose \(h\in S_m\) with \(Ah=B_*Af\).
Then \(B_*f+h\in\ker A\). Its degree is strictly below
\(1+12B(m)\) since \(B_*\) strictly lowers ordinary degree
by the residue rule. Thus \(B_*f+h\in S_m\), proving the
induction. The initial case is \(B_*X=0\).

Now \(H_J=[2J+1,0]\). Applying \(A\) repeatedly gives the next
pure term plus terms of strictly smaller height at each step,
since \(b=0\) is first among terms of that height. After \(2J\)
steps the only possible error is \(X\), excluded by the residue
modulo 24. This proves (1). After \(2J-1\) steps the result is
\(X^{25}+cX\) by height and residue. We have \(T_{31}X=0\)
and \(T_{31}X^{25}=X^7\). Indeed the only possible output degree
in the latter case is seven and \(217=r^2+24s^2\) has the single
admissible pair \((1,3)\).

For the coefficient formulas use \(T_{p^e}=P_e(T_p)\) with
\(P_0=1,\ P_1=x,\ P_{e+1}=xP_e+P_{e-1}\).
It takes a clean coefficient at \(N\) to the one at \(p^eN\),
as is also seen by iteration of \(U_p+V_p\).
Over the binary field \(P_{2^k-1}=x^{2^k-1}\) and
\(P_{2^k}+P_{2^k-2}=x^{2^k}\) for \(k\ge1\), by substituting
\(x=z+z^{-1}\). This proves both clean formulas. For general
\(J\), expansion of \(x^{2J}\) in the \(P_e\) gives the same
\(2^{\operatorname{popcount}(J)}\) terms as in equation (5)
of the angular calculation.

## An exact test for any proposed angular interpretation

On polynomials in the \(E_j\) supported in residue seven modulo 24,
\[
      \ker B_*=\operatorname{span}\{M_0,M_1,\ldots\}.          \tag{3}
\]
Indeed 13 is inert in \(\mathbb Q(\sqrt{-6})\).
At a norm divisible by 13 both coordinates are divisible by 13,
and dividing them by 13 preserves the paired slope. This gives
\(B_* M_j=0\). The moment recurrence gives \(A^2 M_j=M_{j-1}\)
for \(j>0\), and \(A^2 M_0=0\).

The common kernel of \(A,B_*\) on the \(E_j\) is the span of \(X\).
This follows by transporting the common kernel on powers five
modulo six via the isomorphism \(T_5\) in
[Monsky, Theorems 4.6 and 4.20](https://arxiv.org/pdf/1508.07523v2#page=13).
Alternatively \(\ker A\cap S_m\) has dimension \(m\), and the
transported common kernel identifies its only \(B_*\)-zero
direction. For \(f\in\ker B_*\) supported at seven, recursively
expand \(A^2 f\) in the moments. Subtract their lifts \(M_{j+1}\)
from \(f\). The remainder \(g\) has \(Ag\) in the common kernel,
so subtracting a multiple of \(M_0\) leaves a common-kernel
element supported at seven, necessarily zero. This proves (3),
since \(A\) is locally nilpotent.

Consequently \(T_p H_J\), \(p=1\bmod24\), has a dyadic angular
interpretation precisely when \(B_*T_p H_J=0\). If the test
passes, the same descent reads out the unique mask in moments.
Below we give a finite-band distinction for the physical wheel.

## Which single primes work at the first nontrivial level?

For any prime \(p=1\bmod24\), put
\[
 u=[p=r^2+24s^2],\quad v=[p=r^2+96s^2],\quad
 w=[p=r^2+48s^2],
\]
requiring positive odd \(r,s\). Then
\[
             T_p X^{103}=uX^{31}+(u+v+w)X^7.                 \tag{4}
\]
Thus \(97=1+96=49+48\) gives zero, while \(937=29^2+96\)
gives the ordinary bit. The prime \(409=19^2+48\) also gives
the ordinary bit even though its angular shift differs from
the one prescribed for the full mask. No comparison of prime
densities is involved.

By [Monsky, Theorems 4.15, 4.20 and 5.5](https://arxiv.org/pdf/1508.07523v2#page=19),
\(T_p\) is a power series in \(A,B_*\) without constant term,
with faithful action on the full span of the \(E_j\). Splitting
by the two exponent parities splits the output into the four
residues obtained by multiplication by \(1,7,13,19\bmod24\).
Only the matching part is present. Thus at \(p=1\bmod24\) write
\[
  T_p=c_{20}A^2+c_{02}B_*^2+c_{40}A^4+
        c_{22}A^2B_*^2+c_{04}B_*^4+\text{terms of order at least six}.
\]
On angular moments the pure \(A\) part has coefficients from
\(D_{i_p}=x^{i_p}+x^{-i_p}\) in the parameter \(C=x+x^{-1}\).
The prime has a unique positive representation \(r^2+6z^2\)
by the principal form criterion and unique ideal factorization.
The angle index has valuation \(\nu_2(z)\). For an odd integer
\(k\), \(D_k\) starts with \(C\) and has only odd powers of \(C\).
Squaring gives \(c_{20}=u,\ c_{40}=v\), using \(z=2s,4s\)
respectively. The coefficient of \(q\) in \(T_p X^{49}\)
is \(w\), with at most one admissible pair by uniqueness in
the Eisenstein integers. In detail a prime one modulo three
has one pair up to signs of the form \(r^2+3b^2\).
Among the six associates of a factor in the Eisenstein ring
exactly two are one modulo two, hence inside
\(\mathbb Z[\sqrt{-3}]\). Here \(b=4s\).
Now \(A^2 X^{49}=B_*^2 X^{49}=X\) by the recurrence and
the coefficient at \(13^2=11^2+48\). Its height is two,
so \(c_{02}=w+u\).

Finally put \(H=X^{103}\), of height five.
By the recurrence and residue, \(A^2H=X^{31}+c X^7\).
The candidate error is zero since \(343-96=247=13\cdot19\)
has no representation by \(r^2+6z^2\). Also \(A^4H=X^7\)
and \(B_*X^{31}=0\) by (3) or the period-eight slope.
We have \(B_*^4 H=0\). Indeed it is a multiple of \(X^7\),
so apply \(A\) and read the coefficient at one.
In \(AH=X^{97}+\) terms of height below four, only \(X^{97}\)
could survive. Its representations \(r^2+96s^2\) at \(13^4\)
and \(13^2\) are impossible by inertness and descent.
It follows that \(B_*^2 H\) is killed by both \(A^2\)
and \(B_*^2\). Its image under \(B_*\) lies in \(\ker B_*\)
in residue 19. That part of the kernel is zero, since a last
nonzero \(A\)-iterate would be in the common kernel but have
residue 19 or 13. By (3), \(B_*^2 H\) is a multiple of \(X^7\).
At \(7\cdot13^2=1183\) the three pairs with their last coordinate
in \(r^2+6z^2+96s^2\) are \((19,11,1),(13,5,3),(5,7,3)\).
Thus \(B_*^2 H=X^7\). This proves (4).

## Every nonzero small defect reaches the actual signed grid

Let \(f\) be a nonzero binary polynomial in \(X\), with exponents
seven modulo 24 and height at most 2,047 in the above code.
For **each** width in the
[172-start schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
there is a retained slot at which \(f\) has coefficient one.
In particular this tests exact agreement of \(T_pH_J\) for
wheel \(p=1\bmod24,\ J=1,2,\ldots,512\) a power of two,
against **any** angular mask of period \(8J\). Indeed \(H_J\)
has height \(2J+1\), while \(M_j\) has height \(2j+1\).
For the latter, its successive nonzero \(A\)-iterates end
with \(A^{2j+1}M_j=X\), and \(B_*M_j=0\). To see the height
equality, \(S_m\) is the kernel of all words of length \(m\)
in \(A,B_*\). The inclusion follows from both height bounds,
and equality follows from the dimension \(m(m+1)/2\) via
[Monsky's adapted basis and the \(T_5\) isomorphism](https://arxiv.org/pdf/1508.07523v2#page=15).
At period \(8J\) one needs just \(j<2J\).

The same test applies to sums of \(T_l H_J\) with
\(l=1\bmod24\). In each monomial in the prime-operator expansion
of \(T_l\), primes five modulo six occur an even number of times
counting multiplicity. Each such operator has a factor \(T_5\)
times a series in \(A,B_*\), and \(T_5^2\) is itself a series
in them by [Monsky, Corollary 4.21 and Theorem 5.5](https://arxiv.org/pdf/1508.07523v2#page=19).
Hence the height cannot increase. For \(l\) supported on the wheel
this also tests the uncorrected section on the physical slots.

Choose a longest nonzero word \(A^iB_*^j f\). Its value is
\(X\) by the common kernel. Thus \(i\) is odd and \(j\) even
by residue. Replace its \(i\) copies of \(A\) by operators
at distinct primes seven modulo 24. Each acts as \(A\) plus
terms of order at least three. This follows from the parity
of the series exponents and \(T_\ell X^7=X\) at such primes
by the principal norm representation. Replace each pair of
\(B_*\)'s by one prime one modulo 24 with \(u=0,w=1\).
The proof of (4) shows that its operator is \(B_*^2\) plus
terms of order at least four. All errors vanish by maximality.
The [supply census](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.py)
in \([2^{23},2^{23}+2^{19})\) found 4,142 primes of the first
kind and 1,057 of the second, sufficient since \(i\le2047\)
and \(j/2\le1023\). Every selected prime splits in
\(\mathbb Q(\sqrt2)\).

Write \(L\) for their squarefree product. Then
\(L=7\bmod24,\ \log_2 L<24\cdot2047\), and
\[
                f(Lm^2)=1\qquad ((m,6L)=1),
\]
where the left denotes a coefficient. This follows by applying
the distinct operators at \(m^2\), where \(X\) has coefficient
one. Choose \(m=1\bmod 3ML\), with \(M\) the physical wheel,
and \(m^2=(D-1)/L\bmod2D\). The latter target is one modulo
eight, so choose any square root and combine by CRT.
There is a lift with
\[
           \sqrt{X_0/(8L)}\le m<\sqrt{X_0/(4L)}.
\]
Indeed the interval has length above \(2^{K-25000}\) by
\(X_0>2^{2K-5}\), whereas the combined modulus \(6DML\)
is below \(2^{d+6300000}\) by the [wheel bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md).
Here \(K-d=55000000\).

Take a generator of norm \(L\) in \(\mathbb Z[\sqrt2]\)
using its norm Euclidean property and the unit of norm
minus one. Center the positive generator by powers of
\(3+2\sqrt2\) and multiply by \(m\). This gives
\(Lm^2=h^2-2t^2\) with \(h>0,\ |2t|<h\), since equality
would give an even norm. The norm modulo 16 forces \(t\)
odd and \(h=\pm1\bmod8\). Orient by conjugation to get
\(t=1\bmod4\). The norm and wheel conditions now hold.
The actual covering rectangles contain this point, and
division by the slice stride puts it into a signed start and
slot. This proves the finite-band assertion. The constructed
counterexamples have square content. Existence gives no
useful lower bound on their probability and does not address
a modified sampler that removes such content.

## Existence and size of an exact single prime at every power of two

For \(J=2^a\) there are infinitely many primes \(p=1\bmod24\)
such that \(T_p=A^{2J}\) on **every** power \(X^k\),
\(1\le k\le h=7+24J^2,\ (k,6)=1\). In particular they
simultaneously work for the isolated term and the full
one-child masks. Their angular valuation is
\(\nu_2(z)=a+1\) in \(p=r^2+6z^2\), by applying them to all
\(M_j,\ j\le J\), whose degrees fit the cap. This gives
\(p\ge1+24J^2\). The following argument gives a coarse
upper on the field needed to impose these conditions.

### A finite trace quotient

Let \(V\) be the span of those powers, and \(R\) the unital
binary algebra generated on it by all \(T_p,\ p>3\).
By the degree rule this is well defined. The pairing
\(r\mapsto(f\mapsto [q]rf)\) embeds \(R\) in \(V^*\).
Indeed all coefficients at \(n\) prime to six are obtained
by first applying \(T_n=\prod P_{v_p(n)}(T_p)\) over
\(p\mid n\) and reading the first coefficient. The remaining
coefficients vanish. Thus
\[
                 \dim R\le\dim V=8J^2+3.
\]
All \(T_p\) are nilpotent on this finite space by
[Monsky, Section 5](https://arxiv.org/pdf/1508.07523v2#page=19).
They generate a nilpotent ideal since they commute and a finite
subset spans their linear span.

There is a continuous trace \(t\) from the Galois group
unramified outside \(2,3,\infty\) to \(R\) with
\(t(\mathrm{Frob}_p)=T_p\). We give the construction to specify
the reduction at two. In characteristic zero lift \(X^k\) to
\[
          (\Delta(z)+\Delta(9z))^k E_4(z)^{3(h-k)}
\]
of common weight \(12h\) and level nine. The lifts reduce as
claimed because the discriminant series reduces to the odd
square series and \(E_4=1\bmod2\). In the characteristic-zero
cusp space use a simultaneous eigenbasis away from six,
including oldform copies. For each eigenpacket use
[Deligne's Galois representations of eigenforms](https://www.numdam.org/item/SB_1968-1969__11__139_0/)
at two. The diagonal matrix of traces, conjugated back to the
cusp space, agrees at Frobenius with the classical \(T_p\).
By continuity and Chebotarev density the entire matrix-valued
trace preserves the lattice of forms with integral expansions
over a finite extension of \(\mathbb Q_2\). Its reduction
modulo the maximal ideal on \(V\) takes values in the finite
set of reductions of these prime operators. This uses the
lattice **after** changing back from the eigenbasis, so no
integral eigenbasis is assumed. The determinant reduces to
one. In particular
\[
      t(1)=0,\qquad t(g)t(k)=t(gk)+t(gk^{-1}).
\]

Factor this continuous trace through a finite group and take
the group algebra over \(R\) modulo the ideal of all \(x\)
with \(t(xy)=0\) for every \(y\), extending \(t\) linearly.
This is a two-sided ideal by cyclicity. In this quotient
\(g+g^{-1}=t(g)\) by the trace identity. The finite image
group is a two-group since \(g^2+1=t(g)g\) and every \(t(g)\)
is nilpotent. It needs at most three generators by the
Frattini quotient, as the rational square classes unramified
outside \(2,3,\infty\) are generated by \(-1,2,3\).
Its algebra is spanned by at most eight ordered squarefree
products of those generators. Squares reduce by the quadratic
relation, and reversed pairs reduce by
\[
  kg+gk=t(gk)+t(k)t(g)+t(k)g+t(g)k.
\]
Thus the image has order at most \(|R|^8\) and the trace still
factors through it. After adjoining the 24th roots of unity
the field degree is at most \(2^{64J^2+27}\).

### Applying the trace identity

In this compositum take the conjugacy class of
\(\mathrm{Frob}_7^{\,2J}\). Chebotarev gives a positive density
of primes in it. They are one modulo 24, and repeated squaring
in the trace identity gives
\(T_p=t(\mathrm{Frob}_7)^{2J}=A^{2J}\).
For a Galois extension of degree \(n\) ramified only at two
and three at finite places, the normalized logarithmic
discriminant is at most \(\log 6+\log n\), by the local
different bound \(v_{\mathfrak p}(\mathfrak D)\le e-1+e v_p(e)\)
and \(e\mid n\). Under the corresponding Dedekind zeta GRH
the [explicit Chebotarev estimate](quadratic_line_radius_strip_grh.md)
therefore gives \(\log_2 p=O(J^2)\) for a least such prime.
Indeed the main term is at least \(\operatorname{Li}(x)/n\)
for a singleton and the error per conjugate is bounded by
\(O(\sqrt{x}(\log n+\log x))\). Taking \(x\) a sufficiently
large fixed power of \(2n\) suffices.

This proves existence without locating a cheap prime. The
guaranteed composite in (2) has a better bit bound. Checking
a trial \(p\) by the finite polynomial rule requires coefficients
through the possible output degrees, with inputs up to \(ph\).
Generating and proving \(p\), handling any wheel overlap and
extracting the surviving ternary coefficient all require separate
pricing. Neither (1) nor (2) evaluates that scalar. The direct
time estimate and the conditional pooled odds therefore receive
no improvement from these identities alone.
