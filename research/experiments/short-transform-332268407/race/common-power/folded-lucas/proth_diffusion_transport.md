# A closed formula for two signed paths

For the first eligible candidate \(1+29\cdot2^{332192807}\), both
[reflected paths](proth_diffusion_half.md) have an exactly computable
alternating sum of digits. Their centered sums are
\(21\cdot2^{166096401}-11\) and \(-15\cdot2^{166096401}+7\).
This skips more than \(2^{166096376}\) steps per path. The required
prime bit counts a different event, a primitive gap of one.

A prime and a composite have identical low 16 bits of **all four**
path products, endpoint triples, endpoint digits and alternating
sums. Both passed division through 3,526. On the actual prize input,
every tested local pattern for a unit gap occurs on an edge with
a larger gap. [Path replay](proth_diffusion_transport.py) ·
[Full-size edge replay](proth_diffusion_edges.py)

## Putting the endpoints at the origin

Write \(J=2^r,\ r\ge3,\ L=58J^2,\ n=4L+1,\ B=\lfloor\sqrt L\rfloor\).
For \(h=1,29\) the endpoints are \((h,u),(4h,v)\) with
\(u=B-[B]_h,\ v=B-[B-2h]_{4h}\), using least nonnegative residues.
Put \(s=u/h,\ t=(v-2h)/(4h)\). The digit at \((a,b)\) is
\(k=\lfloor(B+b)/a\rfloor\). Form the product of
\(W(k)=\left(\begin{smallmatrix}k&1\\1&0\end{smallmatrix}\right)\)
in traversal order, omitting the destination digit. Call the
two products \(P\) from the first endpoint and \(Q\) on the
complementary path. Each has determinant one since its endpoints
represent the same odd residue class modulo four.

Let \(D_j=\left(\begin{smallmatrix}1&j\\0&1\end{smallmatrix}\right)\),
\(\epsilon=19603+2574\sqrt{58}\) and
\[
 X_r+Y_r\sqrt{58}=\epsilon^{2^{r-2}},\quad
 T_r=Y_r/2^{r-1},\qquad q=L/(4h).
\]
Suppress the index \(r\) in \(X,T\). Then
\[
 P=D_s C D_{-t},\qquad Q=D_t C' D_{-s},
\quad
 C=\begin{pmatrix}2X&qT-X\\hT&(X-hT)/2\end{pmatrix},
\quad
 C'=\begin{pmatrix}(X+hT)/2&qT+X\\hT&2X\end{pmatrix}.
\]

To prove this, the full return matrix fixes
\(\alpha=(u+\sqrt L)/h\) projectively. The least positive
determinant-one stabilizer with expanding eigenvalue above one is
\[
 \begin{pmatrix}x+uy&((L-u^2)/h)y\\hy&x-uy\end{pmatrix},
 \qquad x+y\sqrt L=\epsilon^{2^{r-1}} .
\]
Indeed primitivity forces the fixed quadratic to be an integral
multiple of the defining quadratic. The [Pell valuation](proth_diffusion_half.md)
gives this least exponent. The matrix is a word in positive digits.
Its first column \((A,F)\) has \(A>F>0\), and the bottom right entry
is positive and at most \(F\) since \(x/y\le B+1\le u+h\).
Choose the even-length continued fraction of \(A/F\). Determinant
one and the stated bound force its second column. A positive word
fixing \(\alpha\) is a return, proving minimality of the period.

Write \(P=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\).
The multiplier from \(\beta=(v+\sqrt L)/(4h)\) to \(\alpha\) is
\(\lambda=c\beta+d\). Comparing irrational parts in
\(a\beta+b=\lambda\alpha\) gives \(a=4d+c(u+v)/h\).
Reflection gives \(Q=W(2t+1)P^\mathsf{T}W(2s)^{-1}\).
Its multiplier \(c\alpha+a-2sc\) equals \(4\lambda\).
Thus \(4\lambda^2=\epsilon^{2^{r-1}}\). Substitution of
\(2\lambda=X+Y_r\sqrt{58}\) gives the displayed products.

There is also an exact relation between the two paths. Let
\(H_j=\left(\begin{smallmatrix}29&j\\0&1\end{smallmatrix}\right)\),
\(j=u_1-u_{29}\) and \(k=(v_1-v_{29})/4\). Direct substitution gives
\(H_j P_{29}=P_1 H_k\) and \(H_k Q_{29}=Q_1 H_j\). At prize size
\(j=10,\ k=24\).

## An exact sum over all the digits

Give the digits alternating signs starting at \(+1\). Subtract
\(s-t\) from the forward sum and \(t-s\) from the return sum.
The resulting totals are \(S_h\) and \(S_h+1\), where
\[
 \boxed{\quad S_h=\frac{A_h(2^r-1)-1}{2},\qquad
             A_1=21,\quad A_{29}=-15.\quad}
\]

Here is a derivation. Use the classical Rademacher function
\(\Phi(g)=(a+d)/c-12\,\mathrm{sign}(c)\,s(d,|c|)\) for
\(g=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)
\in\mathrm{SL}_2(\mathbb Z)\) with \(c\ne0\), where \(s(d,m)\)
is the Dedekind sum. For \(c=0\) take \(\Phi=b/d\).
The identity used below is
\[
 \Phi(gh)=\Phi(g)+\Phi(h)-3\,\mathrm{sign}(c_g c_h c_{gh}).
\]
It follows by checking right multiplication by the translation and
inversion generators using Dedekind reciprocity. The sign correction
is a cocycle, as follows from the oriented order of three points
\(\infty,g\infty,gh\infty\) on the real projective line.

For two positive digits \(\Phi(W(k)W(l))=k-l+3\). Multiplication
therefore gives \(\Phi(P)=3+\) the alternating sum for an even
word. The endpoint shifts add their exponents to \(\Phi\).
Interchanging diagonal entries preserves \(\Phi\) since
\(s(d,c)=s(d^{-1},c)\) for \(c>0\). The matrix \(C'\) is \(D_1\)
times \(C\) with its diagonal entries interchanged, giving
\(\Phi(C')=\Phi(C)+1\).

Define \(\Psi(g)=\lim_{m\to\infty}\Phi(g^m)/m\). On the positive
hyperbolic matrices here \(\Psi=\Phi-3\) since all lower left
entries of all powers are positive. The bounded correction in the
product formula makes the limit invariant under conjugation.
The full centered product is
\[
 M_r=CC'=\begin{pmatrix}X_{r+1}&(58\cdot4^r/h)T_{r+1}\\
                         hT_{r+1}&X_{r+1}\end{pmatrix}.
\]
This last formula also defines \(M_1,M_2\). In particular
\(\Psi(M_r)=2S_h+1\) for \(r\ge3\).

To relate successive exponents, let
\[
 V_1=\begin{pmatrix}2&0\\0&1\end{pmatrix},\quad
 V_2=\begin{pmatrix}1&0\\0&2\end{pmatrix},\quad
 V_3=\begin{pmatrix}1&1\\0&2\end{pmatrix}.
\]
These represent the three left equivalence classes of integral
matrices of determinant two. Write \(V_i g=\gamma_i(g)V_{\sigma_g(i)}\)
with \(\gamma_i(g)\) unimodular of determinant one. Multiplication
permutes the three representatives. All \(\gamma_i(g)\) have the
same lower left sign as \(g\) by upper triangularity. The corrections
in the product rule cancel, so
\(\sum_i\Phi(\gamma_i(g))-3\Phi(g)\) is a homomorphism to
\(\mathbb Z\). It vanishes since the abelianization of
\(\mathrm{SL}_2(\mathbb Z)\) is finite.

Now \(M_r\bmod2=\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)\)
swaps representatives 1 and 3 and fixes 2. Apply this identity
to \(M_r^{2m}\) and divide by \(m\) in the limit. The conjugates
of \(M_r^2\) by \(V_1,V_3\) are conjugate to one another in
\(\mathrm{SL}_2(\mathbb Z)\) via \(\gamma_1(M_r)\).
The first is \(M_{r+1}\), and the second representative \(V_2\)
gives \(M_{r-1}^4\) for \(r\ge2\). Consequently
\[
  \Psi(M_{r+1})=3\Psi(M_r)-2\Psi(M_{r-1}).
\]
Exact Dedekind reciprocity on the first two matrices gives
\((21,63)\) at \(h=1\) and \((-15,-45)\) at \(h=29\).
Solving the recurrence proves the claimed sum. More generally any
real-valued function on this group with a constant multiple of the
same sign correction is the corresponding multiple of \(\Phi\),
by the same homomorphism argument.

## What information survives compression?

For powers of two start at \((X_2,T_2)=(19603,1287)\) and update
\((X,T)\mapsto(2X^2-1,XT)\). Since \(T_r\) is odd and \(X_r=1\bmod4\)
for \(r\ge3\), the norm equation gives
\(\nu_2(X_r-1)=2r-2\). The pair is constant modulo \(2^{2r-2}\)
at every later scale. Both centered matrices are therefore constant
modulo \(2^{2r-3}\) from that point on. At prize size this covers
332,192,801 low bits. For an odd prime \(p\), reduce the exponent
of the unit modulo the group order \(p(p^2-1)\) and divide by
\(2^{r-1}\bmod p\) to recover \(T_r\bmod p\). Both calculations
skip the digit sequence.

Even one sign involving the full integers is cheap. With
\(a,c\) the first column of either product, \((a/c)\) in Jacobi
notation is \((2X_r/(hT_r))\), meaning the Jacobi symbol of
\(2X_r\) modulo \(hT_r\). For \(r\ge4\) it is always \(-1\) at
\(h=1\) and \(+1\) at \(h=29\). In fact
\(T_r=1287\prod_{i=2}^{r-1}X_i\equiv5\bmod8\).
The recurrence gives \(X_r=1\bmod 1287\) and modulo every
\(X_i\) for \(i\le r-2\). It gives \(-1\bmod X_{r-1}\) with
\(X_{r-1}=1\bmod4\). Also \(X_r=1\bmod29\).
At \(r=3\) both signs reverse.

**A collision.** At \(r=45\), \(n=287202089114208223776596819969\)
is prime by base-3 Proth and FLINT. At \(r=1359129\) the integer
has prime factor 3,527. Both have \(r=9\bmod12\) and
\(B=1371683\bmod (116\cdot 2^{16})\). The centered matrices agree
modulo \(2^{87}\). The endpoint translations agree modulo \(2^{16}\).
The replay checks the four products, all endpoint coefficients and
digits, and the four alternating sums modulo \(2^{16}\).
No deterministic function of these residues and Jacobi signs can
supply the prime bit throughout this family. An algorithm using
extra information about \(r\) has a different input.

## Full-size control on the individual edges

Orient an edge with its odd lead \(a\) first. Write \(b\) for
the new middle and \(c=(L-b^2)/a\) for the other lead. A gap
of one requires \(b\) even. With \(k=\lfloor(B+b)/a\rfloor\)
the transition is \((a,ka-b)\to(c,b)\).
The reflected transition is \((c,jc-b)\to(a,b)\) with
\(j=\lfloor(B+b)/c\rfloor\). Given \(a,b,k\bmod m\) for a power
of two \(m\ge8\), the entire first transition, including its form
coefficients, is determined modulo \(m\). Indeed \(a\) is invertible
and the previous third coefficient is \(c+k(2b-ka)\). Adding
\(j\bmod m\) gives the entire reflected transition too.

Every possible mark has \(a(a\pm1)+b^2=0\bmod m\). For each even
\(b\) each sign gives one odd solution by lifting the simple root
modulo two. The two solutions differ since \(2a\ne0\bmod m\).
There are \(m^2\) signatures with one digit and \(m^3\) with both.

On the full candidate every one of the **4,096** signatures at
\(m=64\) with one digit and **512** signatures at \(m=8\) with
both digits appeared on a provably unmarked edge. The construction
uses the 1,749 odd primes below 32,768 where 58 is a nonzero square.
For two distinct such primes take \(a=pq\), choose any pair of
roots of \(L\) and combine by the Chinese remainder theorem.
Take the matching \(b=B-z\) with \(0\le z<a\). This is reduced
because \(B-z>\sqrt L-a\) and \(a<\sqrt L\). It is primitive
since \(a\) is coprime to \(L\). The exact full-size remainder
\(L-B^2\) has 166,096,405 bits and exceeds \(a(a+1)\), so \(c>a+1\).
The second digit satisfies \(j=\lfloor a/(z+\sqrt L-B)\rfloor\).
For its checks use only \(z>0\) with
\(\lfloor a/z\rfloor=\lfloor a/(z+1)\rfloor\).

The path label is fixed by the residues too. At these even middles
the odd represented values of the primitive form agree with its
odd diagonal modulo eight. Across a step their sign reverses,
by completing the square using the odd coefficient and \(8\mid L\).
The two paths have distinct odd classes \(\pm1,\pm29\bmod8\).
Thus a true mark would have an unmarked match in the same period
even if the period identity is given. This excludes exact local
identification by these residues in canonical odd-first order
whenever a mark exists. An additional bit indicating which orientation
occurs in a specified half, a global parity cancellation, or a
different modulus would require a separate test.

The search inspected 586,154 even middles. A separate calculation
checked each witness by direct reduction modulo \(am\). The SHA-256
of the 4,608 sorted witness records was
`3edb5159a086c1f241c0f79a704d86ddf45e1240d9214896c3e8f89131d11012`.

## Which gaps cancel between paths?

There is an exact pairing for a set of spurious gaps. Put
\(g=|a-c|\) odd, \(x=a+c,\ y=2b\), so
\[
   x^2+y^2=4L+g^2,\qquad 4\mid y .
\]
Suppose \(g^2<\lceil\sqrt{4L}\rceil^2-4L\). The right side of
this inequality has 166,096,406 bits at the actual exponent.
Both coordinates are strictly below \(2\sqrt L\) and hence above
\(g\). Conversely any such positive point with \(x\) odd gives
a reduced edge by taking leads \((x\pm g)/2\). For example
\((a-\sqrt L)^2-b^2=a(x-2\sqrt L)<0\). The form is primitive
since the leads have opposite parity and no odd prime square
divides \(L\).

If \(29\mid g\) then \(29\) divides \(4L+g^2\) exactly once.
In the Gaussian integers divide \(x+iy\) by its unique factor
among \(5\pm2i\), then multiply by the conjugate of that factor.
This multiplies by \((21\pm20i)/29\). Take absolute values of the
coordinates. The operation is an involution since conjugation swaps
the two choices. It preserves the coordinate gcd and changes
\(y\bmod8\) by four. Indeed \(x\) is odd and \(4\mid y\). The even
lead is zero or four modulo eight according as \(y\) is zero or
four modulo eight, by \(ac=L-b^2\). The odd lead then differs by
\(\pm g\), so switching the even lead by four exchanges the two
path classes. This paired 30 gaps on each side at the 13 tested
scales.

For \(29\nmid g\), every orthogonal map taking one such integer
vector to another has denominator coprime to 29. Its matrix maps
a vector and its quarter turn to the new vector and a signed
quarter turn. The first basis has determinant \(4L+g^2\), so
the denominator divides this integer. In particular the rotation
above can never pair a genuine mark. The full-size control required
\(29\nmid g\) for every unmarked witness as well.

**A factor from any nontrivial pairing of true marks.** Take two
distinct primitive positive points \((x,y),(u,v)\) of norm \(n\)
with \(x,u\) odd. The denominators of the rotations to
\((u,\pm v)\) are
\[
 d_\pm=\frac n{\gcd(n,xu\pm yv,\ \pm xv-yu)} .
\]
All four coordinates are units modulo \(n\) by primitivity. Set
\(j=y/x,\ j'=v/u,\ t=j'/j\bmod n\), so \(j^2=j'^2=-1\)
and \(t^2=1\). The two gcds equal \(\gcd(n,1\mp t)\).
Their product is \(n\) since \(n\) is odd. Neither rotation can
be integral, since the only integral rotations are quarter turns
and the positive odd-first representatives are distinct. Thus
\(d_+d_-=n\), both are proper factors, and the same conclusion
holds for reflections by composing with conjugation.

| \(r\) | \(n\) | Two denominators |
|---:|---:|---:|
| 5 | 237,569 | 353 and 673 |
| 7 | 3,801,089 | 293 and 12,973 |
| 11 | 973,078,529 | 70,981 and 13,709 |

For any current candidate, an explicit nontrivial orthogonal pairing
of primitive marks must therefore use a denominator above the trial
cutoff of 17,180,787,200. This describes the cost in factor
information of an explicit pairing. An implicit parity calculation
could still avoid constructing the factors.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_transport.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_edges.py
~~~

The replay traversed 583,964 digits on 13 scales, \(r=3,\ldots,15\),
including both directions. All 520 modular product checks and 52
alternating sums passed, with primitive points matching direct circle
enumeration. At \(J=32\) the two marks cancelled as required. A
separate test replaced equality by a gap of \(\pm1\bmod2^w\) and
counted all such edges without the gcd. The least widths from which
all larger widths gave the right parity were
7, 6, 8, 10, 8, 7, 13, 14, 14, 16, 16, 17, 19.
In particular the prime at \(r=12\) and composite at \(r=15\) both
needed \(r+4\) bits for stable answers on this test.

One low-priority Apple M4 thread used 0.352 CPU seconds inside
the path replay, 0.59 s elapsed and 37,797,888 bytes peak RSS.
The full-size local control with rotations used 2.877 CPU seconds,
3.04 s elapsed and 348,733,440 bytes peak RSS. GPU and Colab use
was zero.
