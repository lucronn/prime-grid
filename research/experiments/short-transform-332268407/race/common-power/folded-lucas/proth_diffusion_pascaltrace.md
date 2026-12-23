# Two polynomials for every reflected triangular selection

The [reflected groups](proth_diffusion_pascaldual.md) have a joint
formula. Each selection gives two ordinary binary polynomials multiplying
the same two series. One polynomial disappears only on the empty and
full selections. The other survives **every nonempty selection**, with
a distinct leading degree on each row of a natural basis.

The full selection has the shortest formula. Its sparse shifts in the
inverse theta coordinate turn out to be exactly the separate levels of
the even square coordinate. This still leaves **83,048,197** levels with
unexamined contributions at the prize exponent. The two evaluations
agreed on 3,840 class and label combinations. Direct Proth testing was
faster on every reduced grid. [Replay](proth_diffusion_pascaltrace.py)

## Reflections and a simultaneous trace

Work in characteristic two. Use \(z=q^{24}\) and write
\[
 \begin{gathered}
 E(z)=\prod_{n\ge1}(1+z^n),\qquad
 P(z)=1/E(z)=\sum_i p(i)z^i,\qquad
 T(z)=E(z)^3=\sum_{h\ge0}z^{h(h+1)/2},\\
 F(z)=T(z^6)P(z),\quad D=4^r,\quad e_a=2(4^a-1)/3,\quad e=e_r,\\
 m=2r+3,\quad n_t=Dt+e,\quad N_t=17+24n_t=1+2^m(2+3t).
 \end{gathered}
\]
Then \(H_t=[z^{n_t}]F\) is the parity of positive representations
\(X^2+16Y^2=N_t\). At prize size \(r=166096402\),
\(m=332192807\) and \(0\le t<T_*=2^{26}\).
The [40-bit calculation](proth_diffusion_pascalcubic.md) wants
\(\sum_{t<T_*}\alpha^t H_t\). A candidate still needs a Proth proof
and an independent repeat.

Use the [simultaneous theta field](proth_eta_field.md), with
\[
 W=\sum_{x>0,\ 3\nmid x}q^{x^2},\quad
 U=W+W^4=qE(z),\quad t_i=\sum_{x>0\ {\rm odd}}q^{ix^2}.
\]
In particular \(t_3=U^3,\ t_1=U(1+W)^8,\ t_9=UW^8\) and
\(J=q^{17}F=t_9^2/U=UW^{16}\).

Fix \(L=2^s\mid D,\ s\ge1,\ d=L/2\). Each pair of triangular
residues \(h\equiv a,-1-a\bmod L\), \(0\le a<d\), has a unique label
\[
              17+24u\equiv(2a+1)^{-2}\pmod{4L},\qquad 0\le u<d.
\]
The odd squares modulo \(4L\) are exactly the classes \(1\bmod8\).
Two odd roots give the same square precisely when they agree up to
sign modulo \(2L\), so this is a permutation. The two children at
width \(2L\) have representatives \(a,L-1-a\).

Extend the classification to every term of \(J\). For
\(b=h(h+1)/2,\ N=17+24(i+6b)\), assign \(p(i)q^N\) to the label
\[
             u=\frac{i+b/3}{1+8b}\pmod d .
\]
Indeed \(N\equiv(17+24u)(1+8b)\bmod 4L\).
At \(N=N_t\) this recovers the desired pair. Denote the complete
series for this moving label by \(C_u\). Each parent is the XOR of
its children.

Let \(\Pi_M\) select exponents \(1\bmod 8M\) while retaining their
original powers. Use any dyadic \(M\) divisible by \(L\). Then
\(\Pi_M C_u\) belongs to the simultaneous field of level
\(\log_2 M+2\) over \(k(W)\), \(k=\overline{\mathbf F}_2\).
To see this, split \(t_9^2\) by residue using the primed theta
classes one level below. For the other factor write
\(1/U=U^{M-1}/U^M\). The denominator has only powers
\(M\bmod 8M\). Split the dyadic factors of the numerator as in
the [partition row calculation](proth_diffusion_pascaldual.md).
Both the exponent \(N\) and the odd square \(1+8b\) are multiplied
modulo their respective moduli by the same odd square under a field
automorphism. The label therefore stays fixed. The conjugates visit
all \(M\) residues \(1\bmod8\) exactly once, so
\[
                   {\rm Tr}(\Pi_M C_u)=C_u\in k(W).               \tag{1}
\]

## Two polynomials and their exact degrees

For \(0\le j<d\) take the binary moment
\(C^{(j)}=\sum_{u:\,u\,\&\,j=0} C_u\).
The weight is the product of the zero-bit indicators in the positions
of \(j\). These moments form a basis of masks and are independent
of the chosen \(d>j\). Put
\[
 \mu(j)=\sum_{\ell:\,j_\ell=1}4^\ell,\qquad
 \Delta=zE(z)^{24}=U^{24},\qquad Y=W^{24},\qquad M(X)=X(1+X)^3.
\]
Here \(M(Y)=\Delta\). The following identity holds for the entire
series, with monic nonzero polynomials over the binary field.
\[
 \boxed{C^{(j)}=U^{17} A_j(\Delta)+UW^{16} B_j(\Delta)
                      =J K_j(Y)}                                 \tag{2}
\]
\[
 \begin{aligned}
 &B_0=1,\quad A_0=0,\qquad \deg B_j=\mu(j),\qquad
                  \deg A_j=\mu(j-1)\quad(j>0),\\
 &K_j(X)=B_j(M(X))+(1+X^2)A_j(M(X)),\qquad
                  \deg K_j=4\mu(j).
 \end{aligned}
\]
For example \(K_1=1+X+X^3+X^4\). A nonzero constant combination has
the leading degrees of its largest included moment. In particular
the \(C_u\) are linearly independent over constants. The indicator of
any one class has coefficient one at \(j=d-1\), by multiplying the
individual bit conditions. Thus the polynomial \(g_u\) in \(C_u=J g_u(Y)\)
has degree exactly \((L^2-4)/3\).

### Translating the theta classes

Write \(x=3(2h+1)\) in \(t_9^2\), and put \(v=(x^2-1)/8\).
For the term with exponent \(N=2x^2-1+24i\), the selector is
\(9N\equiv(17+24u)x^2\bmod 4L\), or
\[
                     u=\frac{9i+(v-1)/3}{1+8v}\pmod d .          \tag{3}
\]
Write \(Z^{(j)}\) for the same moment and selector, using instead the
odd \(x\) prime to three in \(U^2\). The [four cusp translations](proth_diffusion_cusps.md)
\(W\mapsto W+c\), \(c\in\mathbf F_4\), fix all odd residue pieces of
\(U\). A residue part of \(t_9\) gains \(c^2\) times the matching
part of \(U\). Squaring changes the multiplier to \(c\).
Consequently the translates of \(C^{(j)}\) are
\(C^{(j)}+c Z^{(j)}\). It follows that
\[
           \frac{Z^{(j)}}{U},\qquad
           \frac{C^{(j)}+W^{16} Z^{(j)}}{U^{17}}                 \tag{4}
\]
belong to \(k(U)\), the fixed field of these four translations.
They will be \(B_j(\Delta)\) and \(A_j(\Delta)\) respectively.

### Marking the two coordinates

By the binary binomial rule the moment mask is
\(\binom{-1-u}{j}\bmod 2\). In the basis
\(\binom{i}{p}\binom{v}{b}\) its coefficients \(\lambda_{pb}\)
vanish unless \(p+b\le j\), and \(\lambda_{0j}=1\).
To prove this, expand \((1+w)^{-1-u}\) with (3) and
\((1+8v)^{-1}=\sum_{\ell\ge0}(-8v)^\ell\) over the 2-adics.
For \(\ell>0\), the factor has base \(1+w^{8^\ell}\) after reduction
and exponent a polynomial of degree at most \(\ell+1\). At cost
\(b'8^\ell\) its binomial has total degree at most \(b'(\ell+1)\),
strictly smaller for \(b'>0\). Binomial-basis coefficients are
2-adic integers by finite differences. At \(\ell=0\) the exponent
is affine with slope \(-1/3\) in \(v\). The top pure \(v\) coefficient
is therefore \((-1/3)^j=1\bmod 2\).

Use the marking series
\[
 \begin{aligned}
 P_*(w)&=E(z)/E(z(1+w)),\\
 H_U(w)&=E(z^2(1+w)^3)/E(z^2),\\
 H_9(w)&=(1+w)\,T(z^6(1+w)^9)/T(z^6).
 \end{aligned}
\]
They mark \(i\) and the two versions of \(v\) respectively.
Write \(P_p,H_{U,b},H_{9,b}\) for their coefficients. Dividing the
two moments by their unmarked sums gives
\[
 Z^{(j)}/U=\sum\lambda_{pb}P_p H_{U,b},\qquad
 C^{(j)}/J=\sum\lambda_{pb}P_p H_{9,b}.                         \tag{5}
\]

Normalize the pole order \(\pi\) at infinity by \(\pi(W)=1\),
with \(\pi(0)=-\infty\).
The [triangular moment lemma](proth_diffusion_moments.md) gives
integrality of \([w^b]T(x(1+w))/T(x)\) over the polynomial ring in
\(xT(x)^8\), with pole order \(\mu(b)/2\) in that parameter.
At \(x=z,z^2,z^6\) the parameters are \(U^{24},U^{48},t_9^{16}\),
of pole orders 96, 192, 192. A unit with constant one passes these
upper bounds to its inverse and cube root by triangular coefficient
recursions, since \(\mu(i)+\mu(j)\le\mu(i+j)\) by binary carrying.
For the cube root the leading order is exact at positive indices,
as the coefficient of \(H^3=H H^2\) from positive index \(l\)
of the squared factor costs \(2\mu(l)<\mu(2l)\).
Changing the marker by a series \(w+O(w^2)\) with constant-field
coefficients preserves the leading orders. Hence
\[
             \pi(P_p)\le48\mu(p),\qquad
             \pi(H_{U,b})=\pi(H_{9,b})=96\mu(b).
\]
All are integral at finite \(W\). The unique top contribution in
the first equation (5) is \((p,b)=(0,j)\). This proves the pole
order \(96\mu(j)\) for the first expression of (4).

### The cancellation in the second polynomial

Put \(O=(W/U)^{16}\), of pole order \(-48\), and
\(R=1+H_9/H_U\). Then
\[
              O R+(1+O)R^4=(1+w)H_U^8+1 .                    \tag{6}
\]
Indeed introduce \(q'=q(1+w)^{1/16}\) formally with a sixteenth
root of \(w\). The two marking series are ratios of squared
theta series with the common multiplier \((1+w)^{-1/8}\).
Thus \(1+R=(W(q')/W(q))^{16}\), while
\((U(q')/U(q))^{16}=(1+w)H_U^8\). Use \(U=W+W^4\).

Here \(R_0=0,\ R_1=O^{-1}\), and for \(n>1\)
\[
                       \pi(R_n)<48+96\mu(n-1).
\]
Induct in (6). At \(n=4l\) the fourth power contributes at most
\(48+4(48+96\mu(l-1))\), strictly below the bound by
\(\mu(4l-1)=16\mu(l-1)+5\). At \(n=8l,8l+1\) with \(l>0\),
the other source costs at most \(48+768\mu(l)\).
Use \(\mu(8l-1)=64\mu(l-1)+21\) and
\(\mu(l)\le3\mu(l-1)+1\). This proves the strict inequality.
The unique largest term at index \(b>0\) of \(H_9+H_U=H_U R\)
comes from \(R_1\). It has pole order \(48+96\mu(b-1)\).
At index zero the difference vanishes.

The second expression of (4) is \(O\sum\lambda_{pb}P_p(H_{9,b}+H_{U,b})\).
For \(j>0\) the unique top term is again \((0,j)\), now giving
\(96\mu(j-1)\). At \(W=0\) both terms of its numerator have order
at least 17. Translation invariance gives regularity at all four
zeros of \(U\), and (5) gives regularity at every other finite
place. Both expressions of (4) are therefore polynomials in \(U\).
Their expansions contain only powers of \(q^{24}\). Removing the
lowest term successively using \(U=qE(q^{24})\) gives binary
polynomials in \(\Delta\). This proves (2), since
\(U^{16}/W^{16}=1+Y^2\).

## Limits of merging groups

For any nonzero mask, (1) and (2) give a nonzero trace of its
projection to \(1\bmod8M\). All \(M\) conjugates of that projection
form a basis over \(k(W)\). Indeed for a generator \(\sigma\),
\((\sigma+1)^M=0\) and \((\sigma+1)^{M-1}\) is the trace.
The cyclic span has dimension \(M\).

There is a finite version before the last stages of thinning.
For \(M=L\), multiply the projection by \(U^L\). Each projected
part of \(U^{L-1}\) has pole order below \(32L^2\) by the
[partition bound](proth_diffusion_pascaldual.md). The squared
primed theta parts at level \(s+1\) have order below \(8L^2\)
by the [pole formula](proth_diffusion_cusps.md). All are regular
at finite places. The common pole divisor has degree below \(40L^3\)
in the degree-\(L\) extension. A nonzero combination must appear
below that exponent at the branch \(W=q+\cdots\). Removing \(U^L\)
only decreases its order. At \(s=110730943\), \(3s=m+22\) and
\(40\cdot2^{22}<3T_*-1\). Thus **\(2^{110730942}\)** branches
are independent within the prize precision at this intermediate
modulus. At \(s=110730934\) the bound even fits below \(N_0\).
Further projection to the requested \(T_*\) positions can destroy
finite independence.

### A sharp bound for sums of square-coordinate products

Measure a representation by the largest number of factors in any
product, allowing sums with constant coefficients. Each factor is
one dyadic power of a listed series. Among nonempty binary masks
supported on at most \(2^p\) classes, \(0\le p\le s-1\), the minima are

| Allowed series | Minimum |
|---|---:|
| \(U,W\) | \(2(s-p)\) |
| \(U,W,t_1,t_3,t_9\) | \(s+1-p\) |

Let \(j\) be the largest moment present in the mask and
\(w=\operatorname{wt}(j)\). For every fixed choice of bits outside
\(j\), summing over the bits inside \(j\) returns one, since no
strict superset of \(j\) occurs. Hence the support is at least
\(d/2^w\). The leading exponent in \(W\) is \(20+96\mu(j)\).
Its set bits are at 2 and 4, plus pairs \(2\ell+5,2\ell+6\)
for the set bits of \(j\). That forces \(2+2w\) factors using
only \(U,W\). In the larger list each monomial contributes at
most two bits. Two-bit terms have one even and one odd position.
Reaching the required weight with \(w+1\) factors would require
every term to give two bits and no carries. The two excess even
positions rule this out.

For the upper bounds, merge all descendants of a single class
at width \(2^{s-p}\). At width \(2^s\) every monomial needed has
form \(UW^{8a}\), \(0\le a\le4^s-2\). Direct binary expansion costs
at most \(2s\) factors. For the larger list use the low base-four
digit of \(a\) to select \(U,t_9,UW^{16},t_9W^{16}\), respectively.
At place \(b=4^i,\ i\ge1\), digits one and two use a dyadic power
of \(W\). For digit three use \(t_9^{2b}=W^{24b}+W^{18b}\).
All additional terms have the form \(UW^{8a'}\) with \(a'<a\).
Induction removes them at a cost of at most \(s+1\) factors per
product. Apply this construction at the merged width.

The bounds hold also for equality of the entire projections to
\(1\bmod8D\). Tracing back gives the projection to \(1\bmod8\)
of each product by the same simultaneous action. To take this
last projection, split each \(W=U+U^4+W^{16}\) before powering.
Each resulting factor has a fixed residue and retains its cost.
A singleton at \(s=r\) needs at least 166,096,403 factors with the
larger list. The full sum uses two. This measures representations
of series, leaving open the cost of an isolated coefficient.

## Two ways of applying the formula

For a mask write \(A,B,f\) for its combinations of \(A_j,B_j,K_j\).
Let \(\mathcal S R=\sum_{t\ge0}[z^{n_t}]R(z)\,z^t\).
Put \(S(z)=\sum_{x>0,\,3\nmid x} z^{(x^2-1)/3}\).
Then \(Y=zS^3,\ 1+Y=E^8/S,\ F=E S^2\). Define the series \(I\)
by \(I(Y)=E/(1+Y)\). The masked answer is
\[
 H_f(z)=\mathcal S(F f(Y))
       = S(z)^2(1+Y(z))\,(\mathcal S(I f))(Y(z)).              \tag{7}
\]
Indeed \(zY'/Y=1+Y\) follows from \(\Delta=Y(1+Y)^3\).
Substitute \(X=Y(z)\) in the coefficient residue at \(n_t\).
The integrand after removing \(X^{-n_t}dX/X\) is \(I(X) f(X)\)
times \(S(z(X))^{3n_t+2}\), where \(z(X)\) is the inverse of \(Y\).
Since \(3n_t+2=D(3t+2)\), taking the section pulls out the
\(D\)-th power. Substituting back gives (7).

For \(s\le r\) each selected coefficient reads a separate window
of \(I\) of length at most \(1+(D-4)/3\). The replay inverts
composition by splitting into binary sections \(\Lambda_0,\Lambda_1\).
For \(R=g(Y)=g_0(Y)^2+Yg_1(Y)^2\) one gets
\[
 g_1(Y)=\Lambda_1 R/\Lambda_1Y,\qquad
 g_0(Y)=\Lambda_0 R+(\Lambda_0Y)g_1(Y).
\]
The multipliers are shared across all classes.

The second implementation uses \(f_0(\Delta)=E\) and the
[alternating series](proth_diffusion_alternating.md)
\[
 V(X)=1+XV(X)^4=\sum_{a\ge0}X^{(4^a-1)/3},\qquad
 V(\Delta)=1/(1+Y).
\]
In particular the substitution in \(f\) is \(Y=1+V^{-1}\).
Equation (2) gives
\[
 G(X)=V(X)^2 f(1+V(X)^{-1})=A(X)+B(X)\sum_{a\ge0}X^{e_a}.
\]
Thus only **two** multipliers are needed regardless of the degree of
\(f\). Indeed \(F f(Y)=E^{16}(f_0 G)(\Delta)\), and
\[
              H_f(z)=E(z)^{16}\,(\mathcal S(f_0 G))(\Delta(z)). \tag{8}
\]
For any series \(R\), the coefficient of \(E^{16}R(\Delta)\)
at \(n\) is \([X^n]f_0^{16+24n}R\) by logarithmic substitution.
Use \(16+24n_t=D(16+24t)\) to get (8). Each input window in
\(f_0\) and \(f_0 V^2\) now has length at most \(1+(D-4)/12\).

### What survives in the requested coefficient

For \(s\le r\), the support of \(G\) contains a full translated copy
of \(B\) starting at each \(e_a\) for \(s-1\le a<r\). Indeed
\(\deg A<\deg B\le (4^s-4)/12\) for nonzero \(A\).
The gap \(e_a-e_{a-1}=2\cdot4^{a-1}\) exceeds this bound
already at \(a=s-1\) for \(s\ge2\). At \(s=1\) use \(G=V^2\).
All these copies are disjoint and end before \(e\).

This yields an exact rank statement for a *single* weighted answer
if the input in place of \(f_0\) is arbitrary. Give the labels any
nonzero vector of weights and let \(t_*\) be its last nonzero position.
Restoring \(E^{16}\) and substituting \(\Delta\) are unit triangular.
In the row for moment \(j\), consider the source columns
\[
               n_{t_*}-e_{r-1}-\mu(i),\qquad 0\le i<d .
\]
Earlier labels cannot reach them, since \(e_{r-1}+\mu(i)<D\).
In these columns the weights are the last label weight times
\([X^{\mu(i)}]B_j\). This is triangular with diagonal one before
scaling, giving rank \(d\). This argument allows an algorithm to
exploit special identities of the actual \(f_0\).

For the full mask \(A=0,B=1\). One can see its sparse chain already
in (7). Write \(I(X)=f_0(X(1+X)^3)/(1+X)\).
The multiplier of \([X^{n_t-k}]f_0\) in \([X^{n_t}]I\) is
\[
 \binom{3(n_t-k)-1}{k}
       =\binom{4k+2-D(3t+2)}{k}\pmod2 .
\]
This uses generalized binomials, including the case \(k=n_t\).
Modulo \(D\) the submask condition forces bit zero of \(k\) to
vanish and every set bit above bit one to have its predecessor two
places below. The only low residues are \(e_0,\ldots,e_r\).
Equation (8) separates their exact contributions.

For \(a<r\) put \(V_a[t]=[X^{n_t-e_a}]f_0\). Then
\[
 \begin{aligned}
 [z^t]E^{16}V_a(\Delta)
  &=[X^{n_t-e_a}] f_0^{1+D(16+24t)}\\
  &=[z^{n_t-e_a}] E^{1+16\cdot4^a}.
 \end{aligned}                                                  \tag{9}
\]
The second equality follows from the same logarithmic substitution.
Restoring the power of \(q\) gives \(U^{1+16\cdot4^a}\). This is
exactly the parity of pairs with \(X^2+16\cdot4^a y^2=N_t\)
and \(y\) odd and positive. The condition \(N_t=2\bmod3\)
forces both coordinates prime to three.

The tail starting at \(a=r\) is \(X^e V(X^D)^2\).
Its restored value is \(S^2(\mathcal S_{D,0} f_0)(\Delta)\),
where \(\mathcal S_{D,0}\) selects multiples of \(D\).
It includes every even coordinate divisible by \(2^{r+2}\).
Indeed the [even-section identity](proth_diffusion_alternating.md)
uses signed \(x\equiv1\bmod4D,\ 3\nmid x\) at degree
\((x^2-1)/(24D)\), while \(S^2\) supplies \(2(y^2-1)/3\)
for arbitrary positive \(y\) prime to three. At prize size the
first nonconstant index of that section is \((2D+1)/3>T_*\),
so only \(S^2\) remains from the tail.

The [high-level certificates](proth_diffusion_pascalaligned.md) reach
even valuation 83,048,199. Forming the full table (9) separately for
every remaining level would read **5,573,270,157,918,208** distinct
bits of \(f_0\), about 696.7 decimal TB if packed. In 11,230,991
seconds this would require over 496 million such bits per second
including their generation. A single field query may combine them.
For each of the last 320 indices \(j<T_*\), its weight after restoring
the row is
\[
       \alpha^j \sum_{0\le i<T_*-j} \alpha^i [z^i] E^{16+24j}.
\]
The sum is a polynomial in \(\alpha^8\) of degree at most 39 with
constant one. As \(\alpha^8\) has degree 40, these weights all
survive. Thus expanding the field answer as a linear form in free
source bits still leaves at least 26,575,423,040 terms from those
levels. Neither count is a runtime lower bound for structured input.

## Measurements and next test

I compared each reflected class against an
independent partition and triangular summation. All **3,840** bits
agreed. Grouping direct square counts by the exact even valuation
and the terminal tail reproduced **1,408** more bits. The primitive
parity from the independent lattice sweep matched all 256 base-three
Proth results. The field sums below use the 40-bit polynomial basis.

| \(r\) | Classes | Normalized sum | Primes | Odd labels at successive levels, tail last |
|---:|---:|---|---:|---|
| 3 | 4 | 0x76d4a04b8d | 18 | 25, 18, 6, 10 |
| 4 | 8 | 0xe7ba34020e | 15 | 19, 18, 13, 4, 6 |
| 5 | 16 | 0xd7b402b98e | 16 | 18, 15, 9, 12, 0, 6 |
| 6 | 32 | 0x302f140abe | 10 | 14, 18, 7, 6, 7, 0, 6 |

The replay exhausted all **65,809** nonzero masks through width 32.
It checked both leading degrees, the zero criterion for \(A\), the
bounds from support size and the sharp minima at powers of two.
At width 64 it also checked all 32 normalized moments independently
through 256 coefficients with the binomial expansion in \(i,b\).
The child identities and mixed product expansions passed at all widths.

| Width | Class degree | Terms per class, minimum to maximum | Terms in last moment |
|---:|---:|---:|---:|
| 2 | 0 | 1 to 1 | 1 |
| 4 | 4 | 3 to 4 | 4 |
| 8 | 20 | 10 to 14 | 14 |
| 16 | 84 | 35 to 44 | 44 |
| 32 | 340 | 108 to 164 | 162 |
| 64 | 1,364 | 440 to 626 | 624 |

CPU milliseconds on one low-priority M4 thread, 64 labels per grid.
The window columns cover all classes. The sweep and Proth columns
cover just the final grid. Timings are single runs.

| \(r\) | Build \(I\) | Apply (7) | Prepare (8) from \(f_0,g_u\) | Apply (8) | Square sweep | Direct Proth |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 9.263 | 0.653 | 0.074 | 0.087 | 0.107 | 0.026 |
| 4 | 39.546 | 0.675 | 0.156 | 0.163 | 0.083 | 0.027 |
| 5 | 171.808 | 0.754 | 0.935 | 0.338 | 0.120 | 0.028 |
| 6 | 744.187 | 1.056 | 8.284 | 0.672 | 0.159 | 0.029 |

The shared 262,144-term \(f_0\) prefix for (8) cost **800.75 ms**
including a separate 16,384-term check. Building the class polynomials
for width 64 cost another 117.57 ms for either route. The direct
partition reference at that width used 14.103 ms to invert \(E\)
and 1.640 ms to combine the groups. The full replay with checks used
**2.07724 Python CPU seconds**, 2.58 elapsed seconds and 107,053,056
bytes peak Python resident memory. Pilots were additional. GPU and
cloud use was zero.

The dense prefix construction is too expensive. The next test is
whether one can sum the sampled \(f_0\) values in (9) across multiple
levels using their common alternating high digits. A useful algorithm
has to charge the production of those values or derive the weighted
sum directly. The [direct estimate](grid_inspector.md) remains
165,480 T4 GPU-years for a modeled 50% chance before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascaltrace.py
~~~
