# A sign product over ordinary real classes

Use \(S=2^u s,\ n=1+58S^2,\ D=58n,\ \omega=\sqrt D\), with
\(u\ge1,\ s>0\) odd and prime to three. Put \(t=2S,\ r=2n-1\).
Let \(G\) be the ordinary invertible ideal class group of
\(\mathcal O=\mathbb Z[\omega]\), of discriminant \(232n\).
The [period calculation](proth_cm58real.md) gives the fundamental
unit \(\eta=r+t\omega\) and rules out units of norm minus one.

There is an odd integer \(T(C)\) attached to each ordinary class,
computed below by a pair of Euclidean algorithms. It satisfies
\[
 \boxed{\prod_{C\in G}T(C)\equiv-1\bmod4
 \quad\Longleftrightarrow\quad
 \sum_{C\in G}T(C)\equiv2\bmod4
 \quad\Longleftrightarrow\quad n\text{ is a prime power}.}
\]
The proof includes nonmaximal orders. Proper powers are impossible
in the [prize pool](proth_cm58real.md). For squarefree \(n\) the
sum is also \(9h(-3n)\).

In the product every inverse pair and every strongly ambiguous pair
cancels. The remaining pairs have the form
\(C,C[(2,\omega)]\) with \(C\) **weakly ambiguous**,
meaning fixed by inversion but having no conjugation-invariant
representative. Each such pair contributes \(-1\bmod4\).
Every integral ideal in those classes has norm at least \(D^{1/4}\).
At \(u=166\,096\,403,\ s\ge3073\) this exceeds
\(2^{83\,048\,210}\). Thus a trace restricted to small ideal norms
loses the entire signal. The remaining pairs correspond to
primitive representations \(D=a^2+b^2\), giving square roots of
minus one modulo \(n\). Computing their aggregate parity cheaply
remains open. [Replay](proth_cm58traceclass.py)

## The integer on each class

For a determinant-one integer matrix \(X=(a,b;c,d)\) use the
Rademacher function
\[
 \Phi(X)=(a+d)/c-12s(d,c)\quad(c>0),\qquad
 s(d,c)=\sum_{j=1}^{c-1}(j/c-1/2)(\{dj/c\}-1/2).
\]
Set \(\Phi(-X)=\Phi(X)\) and \(\Phi(X)=ab\) if \(c=0\).
On \(\Gamma_0(3)\), the subgroup with \(3\mid c\), put
\[
 F(X)=\tfrac12\big(\Phi(LXL^{-1})-\Phi(X)\big),
 \qquad L=\operatorname{diag}(3,1).
\]
The standard Dedekind reciprocity cocycle for \(\Phi\) on \(X,Y\)
is \(-3\operatorname{sgn}(c_X c_Y c_{XY})\), unchanged by
conjugating by \(L\). Thus \(F\) is a homomorphism. On the
generators \(U=(1,1;0,1),\ V=(1,0;3,1),\ -I\) its values
are \(1,1,0\). To see generation, use left powers of \(U\)
to make \(|a|\le|c|/2\), then powers of \(V\) to make
\(|c|\le3|a|/2\). This strictly decreases nonzero \(|c|\).

Write \(J=(0,-1;1,0)\). Let \(e\) be the mod-four character
on \(\mathrm{SL}_2(\mathbb Z/4)\) assigning 1 to both \(J,U\).
The replay checks its consistency on all 96 generator edges
of the 48 matrices. Comparing on the three generators above gives
\[
                F(X)\equiv e(X)+2[a\equiv-1\bmod3]\pmod4.     \tag{1}
\]

Choose an integral representative \(I_C\) with oriented basis
\(v,w\), so \(v\bar w-w\bar v>0\). Write
\(Q(z)=N(z)/N(I_C)\). Choose \(z\in I_C\) with
\(m=|Q(z)|\) prime to 58, and set \(\chi_0(C)=(232/m)\).
This sign is well-defined. At 2 and 29 an invertible ideal is
locally principal. Reducing its norm form there gives an element
of unit norm times a fixed scalar unit for a suitable local basis
vector, so the CRT supplies \(z\). The ratio of any two choices
has unit norm locally. At 29 the norm of a unit is a square modulo
29, and at 2 it is 1 or 7 modulo 8 since \(D\equiv2\bmod8\).
These signs also ignore an overall minus sign.

Let \(M\) act on the column \((v,w)^t\) by multiplication by
\(\eta\). Define
\[
       T(C)=\chi_0(C)\,(Q(w)/3)\ F(M^2)/2 .                    \tag{2}
\]
Here \(D\equiv2\bmod3\), so the reduced norm form is anisotropic
modulo 3. Also \(M\equiv I\bmod4\) and
\(M^2\equiv-I\bmod3\), since \(3\mid r\).
Equation (1) gives \(F(M^2)=2\bmod4\).

For the basis \(b+\omega,a\) of an integral ideal the direct
input is \(c=(D-b^2)/a\) and
\[
        Q(w)=a,\qquad M=(r+bt,ct;at,r-bt).
\]
The replay uses Dedekind reciprocity to compute \(\Phi\) exactly.

### Independence of basis and representative

For \(X\equiv\pm I\bmod3\), consider the four values
\(F(BXB^{-1})\) indexed by the second row line of
\(B\in\mathrm{SL}_2(\mathbb Z)\) modulo three. Equal lines differ
by left multiplication by \(\Gamma_0(3)\). The sum is a
conjugation-invariant homomorphism on the normal subgroup
\(K=\{X\equiv\pm I\bmod3\}\), hence zero. Indeed, for such a
homomorphism \(f\) and representatives \(A_i\) of the right cosets
of \(K\), the sum of \(f(A_i B A_{iB}^{-1})\) is a homomorphism
on the full group restricting to \(12 f\). Here \(iB\) denotes
the coset of \(A_i B\). The full group has finite abelianization.

Apply this to \(X=M^2\). The action of \(M\) on the four lines
has two orbits of size two, since its characteristic polynomial
modulo three is \(X^2+1\). It preserves the norm sign on each
line. Both signs occur by surjectivity of the norm from
\(\mathbf F_9^\times\). The two values within an orbit agree
because \(M\) commutes with \(X\). The two orbits therefore have
opposite values, so (2) is invariant under oriented basis changes.
Scaling by an element of negative norm reverses the orientation
and negates \(Q\). Restoring the orientation by a diagonal sign
change negates \(F\), preserving (2). Conjugating the ideal
similarly reverses the orientation and replaces \(M\) by \(M^{-1}\).
Consequently \(T(C^{-1})=T(C)\).

## Cancellation and the two kinds of ambiguity

For \(C=C^{-1}\), write \(I_C=\alpha\bar I_C\).
The sign \(N(\alpha)=\pm1\) is well-defined since all units have
positive norm. It is multiplicative. Its kernel is the strongly
ambiguous subgroup. Indeed a norm-one \(\alpha\) equals
\(\beta/\bar\beta\), using \(\beta=1+\alpha\) unless
\(\alpha=-1\), when \(\beta=\omega\) works. Scaling the ideal
by \(1/\beta\) makes it conjugation invariant.

The [strong classes](proth_cm58real.md) have order as a subgroup
\(2^{\omega(n)}\), with \(\omega(n)\) the number of distinct prime
factors. Their representatives occur in pairs \(I(d), I(2d)\),
where \(I(a)=(a,\omega)\) and \(d\) runs over unitary divisors
of \(n\) below \(\sqrt n\). All inverse pairs outside \(G[2]\)
contribute squares of odd integers to the product.

### Strong pairs have equal signs

For \(a=d,2d\), use \(b=0\) in the direct input. Let
\(B=MJ\in\Gamma_0(3)\) and \(E=\operatorname{diag}(1,-1)\).
Then \(M^2=-B E B^{-1} E\), whence \(F(M^2)=2F(B)\).
By (1), \(F(B)\equiv(Sa/3)\bmod4\), since \(B\equiv J\bmod4\)
and its top left entry is \(tD/a\equiv Sa\bmod3\).
For \(I(d)\) the sign \(\chi_0\) is
\((232/d)=(-1/d)\) since \(-58\) is a square modulo \(d\).
For \(I(2d)\) take \(m=|2d-29n/d|\). Relative to \(d\) the
symbols at 2 and 29 both flip, preserving \(\chi_0\).
Thus for both classes
\[
                T(C)\equiv (S/3)(-1/d)\pmod4.                 \tag{3}
\]

### Weak pairs have opposite signs

If \(N(\alpha)=-1\), the map \(z\mapsto\alpha\bar z\) acts
on \(I_C\) with square \(-1\). This makes the ideal a free
rank-one module over the Gaussian integers, a principal ideal
domain. In the corresponding oriented basis multiplication by
\(\omega\) anticommutes with this map. Its matrix is therefore
\((b,a;a,-b)\), with \(a^2+b^2=D\). A common divisor would
enlarge the multiplier ring, contradicting invertibility.
Both entries are odd. Rotating the basis and if necessary using
the conjugate ideal lets us take both positive. Conversely every
such primitive representation gives a weak class via
\(I_C=(a,b+\omega)\), with
\(\alpha=(b+\omega)/a\) of norm minus one.

Multiplication by the nonprincipal \(I(2)\) corresponds to the
basis transformation \(Y=(1,-1;1,1)\), since the image of
multiplication by \(\omega\bmod2\) is the diagonal line.
The new matrix for \(\omega\) is \((-a,b;b,a)\). In these bases
the color factors in (2) are \((232/a)(a/3)\) and
\((232/b)(b/3)\), respectively. Their product is
\(\epsilon=(ab/3)\). Indeed \(D\equiv10\bmod16\) gives
\((2/(ab))=-1\), and \(a/b\) is a square root of minus one
modulo 29, giving \((29/(ab))=-1\).

The finite identity proved below gives
\[
        F(M^2)+\epsilon F(Y M^2 Y^{-1})
            \equiv 2M_{12}=2ta\equiv0\pmod8.                  \tag{4}
\]
Thus each weak pair contributes \(-1\bmod4\) to the product.

A weak class exists exactly when all primes dividing \(n\) are
1 modulo 4. Necessity follows from the primitive representation.
For sufficiency factor \(D\) over the Gaussian integers, taking
all powers on just one side of each conjugate pair, together with
one factor of norm two. This gives the required primitive
representation. The weak classes, if present, form a coset of
the strong subgroup. Their pair count is then
\(2^{\omega(n)-1}\). When \(n\) is a prime power its exponent
is odd since \(n\equiv2\bmod3\), and its prime is 1 modulo 4.
This proves the product criterion. It also gives \(4\mid |G|\)
in every case. For a multiple of four odd integers the sum is
2 modulo 4 exactly when the product is \(-1\bmod4\).

## Finite proof of (4)

A positive definite symmetric integral matrix \(M\) of determinant
one is \(A A^t\) with \(A\in\mathrm{SL}_2(\mathbb Z)\), by
reduction of positive definite forms of discriminant \(-4\).
Since \(M\equiv I\bmod2\), \(A\) lies in the theta subgroup
\(\Theta=\{A\bmod2\in\{I,J\}\}\). This group is generated by
\(J,U^2\). Use Euclidean reduction with nearest even multiples.
The first column has entries of opposite parity, so a nonzero
remainder is strictly smaller after the swap.

Write \(W(A)=A J A^{-1}J^{-1}=AA^t\) and
\(\Lambda=\Theta\cap K\). For \(Z\in\Lambda\) define
\(H(Z)=F(Z)+\epsilon F(Y Z Y^{-1})\).
This is a homomorphism since \(Y\) preserves integrality under
such conjugations by the mod-two condition, and has determinant
prime to three. Also \(P(A)=2W(A)_{12}\bmod8\) is a homomorphism
on \(\Theta\). To check it, \(W(A)\) has diagonal entries
1 modulo 4 and even off-diagonal entries. In \(A W(B) A^t\)
the off-diagonal correction modulo four is the entry of
\(W(B)\) multiplied by the odd number
\(A_{11}A_{22}+A_{12}A_{21}\).

Choose the 12 representatives \(A_0\) modulo projective reduction
at three by traversing the two generator edges. The 24 elements
\(A_0 g A_1^{-1}\), with \(A_1\) the representative of \(A_0 g\),
generate \(\Lambda\) by the Schreier method. In eight cases
\(M_0=W(A_0)\) is nonidentity projectively. These are the
relevant cases since \(M\) has trace zero modulo three.
Each gives \(\epsilon=(M_{0,11}M_{0,12}/3)\), since \(3\mid r\)
and \(t^2\equiv1\bmod3\). Write \(R=A_0 J A_0^{-1}\).
For \(A=Z A_0\) one has \(W(A)=Z(RZ^{-1}R^{-1})M_0\).
The two finite checks are
\[
\begin{aligned}
 H(M_0^2)&=P(A_0),\\
 H(Z)-H(RZR^{-1})+H(M_0 Z M_0^{-1})
       -H((M_0R)Z(M_0R)^{-1})&=P(Z) \qquad\bmod8 .
\end{aligned}
\]
The second equality is between homomorphisms on \(\Lambda\).
All eight base checks and all 192 generator checks pass. Expanding
\(W(A)^2\) gives \(H(W(A)^2)=P(A)\), proving (4).

## Relation to the imaginary class number

For squarefree \(n\) one can also use the classical real quadratic
partial-zeta formula at zero. The following normalization explains
the numerical factor independently of the product proof.
Pass to the order \(\mathbb Z[3\omega]\) with discriminant
\((-696)(-3n)\). The prime 3 is inert in the original maximal
order. Its four index-three sublattices per ideal reduce to two
lifts per ordinary class under \(\eta\), and the new fundamental
unit is \(\eta^2\). A lift from a line \(w\) uses the basis
\(3v,w\) and matrix \(LM^2L^{-1}\). Its genus character is
\(\chi_0(C)(Q(w)/3)\), read from an integer represented by the
lifted norm form prime to 696. Its opposite narrow lift negates
the character.

The narrow partial zeta at zero is the Rademacher symbol of the
unit matrix divided by 12, with symbol
\(\Phi(X)-3\operatorname{sgn}(X_{21})\) for positive trace
above two. This is the usual continued-fraction formula for
partial zeta values of real quadratic orders. The two narrow
lifts have opposite symbols. On the two line orbits the character
signs are opposite and the symbol difference is \(4F(M^2)\)
by the four-line cancellation above. Thus the full genus-weighted
zeta value is \(\frac23\sum_C T(C)\).

For clarity, the Euler factors away from three are those of
\(L(s,\chi_{-696})L(s,\chi_{-3n})\). At split primes this
uses the two identical genus signs, and at inert primes the
opposite Dirichlet signs give one degree-two factor. At primes
dividing \(n\) the genus sign is \((-696/p)\). At 2 and 29
it is \(-1\), using the paired ramified ideals in (3).
At three the ideals with nontrivial local part cancel. A local
generator for such an invertible integral ideal lies in
\(3\mathcal O_3\). Multiplying there by a maximal-order unit
whose residual norm is \(-1\bmod3\) preserves integrality
and index and flips the genus character. This is a bijection
by the inverse local unit, keeping all other local factors fixed.
Both Dirichlet characters vanish at three. At zero the two odd
fundamental character values give the product of class numbers
\(h(-696)h(-3n)=12h(-3n)\). Hence
\(\sum_C T(C)=9h(-3n)\), consistent with the
[imaginary class criterion](proth_cm58ideal.md).

## Why low norm representatives miss the trace

If an integral ideal of norm \(m\) is weakly ambiguous,
\(I^2=(m\alpha)\) with \(N(\alpha)=-1\). Thus
\(x^2-Dy^2=-m^2\) has integral solutions. Suppose \(m^2<\sqrt D\),
so \(m^2\le58S\). Take \(x,y>0\). Then \(x\ge58Sy\), since
\((58Sy-1)^2 < D y^2-58S\). Hence
\[
    |\sqrt D-x/y|=\frac{m^2}{y^2(\sqrt D+x/y)}<\frac1{2y^2}.
\]
After reducing the fraction, Legendre's criterion makes it a
convergent. The [convergent norms](proth_diffusion_fareyunitprobe.md)
are \(1,-58\), neither a negative rational square. This proves
the bound even for nonprimitive integral ideals. Direct use of
a primitive representation instead gives \(a/b\bmod n\) squaring
to \(-1\), since \(b\) is coprime to \(D\).

## Controls and cost

For each reduced state the replay independently iterated the
ordinary cycle and evaluated both Dedekind sums. All 3,028 states
gave a consistent value in each of 340 classes. Direct reduction
of positive definite forms gave the class numbers in the table.

| \(S\) | \(n\) | \(|G|\) | Ordered positive primitive \(a,b\) | Sum | \(h(-3n)\) | Product mod 4 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 233 | 20 | 4 | 90 | 10 | 3 |
| 4 | 929 | 24 | 4 | 54 | 6 | 3 |
| 8 | 3,713 | 36 | 0 | 216 | 24 | 1 |
| 10 | 5,801 | 28 | 4 | 162 | 18 | 3 |
| 14 | 11,369 | 52 | 4 | 342 | 38 | 3 |
| 16 | 14,849 | 52 | 0 | 468 | 52 | 1 |
| 28 | 45,473 | 128 | 8 | 1,044 | 116 | 1 |

The last case is \(37\cdot1229\) and has two weak pairs.
The replay also checked 48 strong signs, including those at
\(S=356,\ n=31^2\cdot7649\). The single-thread nice-19 M4 run
used 0.0274 CPU seconds for the finite proof and 0.77637 for
the controls, 1.50 seconds elapsed, with 27,574,272 peak resident
bytes. Development checks were additional. GPU and Colab use
was zero. The experiment measured no discovery speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58traceclass.py
~~~
