# The periodic lift gives the inverse square of the Frobenius unit root

Let \(q=2^r\) with \(r\ge1\), \(t\in\mathbf F_q^\times\), and write
\[
 E_t:\ y^2+xy=x^3+t,\qquad a=q+1-\#E_t(\mathbf F_q).
\]
Let \(\alpha\) be the odd root of \(X^2-aX+q\) in \(\mathbf Z_2\).
Use the periodic coordinates of the
[character calculation](proth_diffusion_character.md), with
indices modulo \(r\),
\[
 z_i\equiv t^{2^i}\pmod2,\qquad z_i=z_{i-1}^2(1+4z_i)^2.
\]
They satisfy the exact identities
\[
 \boxed{\prod_i(1+4z_i)=\alpha,\qquad
        \prod_i(1-4z_i)=\alpha^3,\qquad
        \prod_i\frac{1+4z_i}{1-4z_i}=\alpha^{-2}.}
\]
Consequently the orbit sum in the character formula is
\[
 \mathcal L(t)=\sum_i \frac18\log\frac{1+4z_i}{1-4z_i}
                      =-\frac14\log\alpha .
\]
At fixed \(q\), its low \(b\) bits encode exactly the low \(b\)
bits of \(\#E_t(\mathbf F_q)/4\). [Independent replay](proth_diffusion_orbit_trace.py)

## The cycle of degree-two isogenies

Work in the integers of the unramified degree-\(r\) extension of
\(\mathbf Q_2\). Start with any lifts of the given residues and
simultaneously replace each coordinate by
\((z_{i-1}(1+4z_i))^2\). This preserves the residues. Two inputs
agreeing modulo \(2^d\), \(d\ge1\), produce outputs agreeing
modulo \(2^{d+1}\), since squaring gains a bit. This proves existence
and uniqueness of the periodic lift, including when \(t\) lies in a
proper subfield. At \(t=0\) all coordinates are zero, the product is
one and the sum is zero. The elliptic curve assertion is for
\(t\ne0\), where the cubic is smooth.

Set \(w_i=z_i^2\). The two parameters on each step satisfy
\[
                w_{i-1}=\frac{z_i}{(1+4z_i)^2}.
\]
Consider the characteristic-zero curve
\[
 \mathcal E_w:\quad Y^2=X(X+1)(X+16w).
\]
Putting \(X=4x,\ Y=8y+4x\) gives the integral model
\[
                 y^2+xy=x^3+4w x^2+w x .
\]
On reduction, translating \(y\) by \(\bar w\) gives
\(y^2+xy=x^3+\bar w^2\). This has good reduction for each \(w_i\).
Its parameter \(\bar w_i^2=t^{2^{i+2}}\) is a Frobenius conjugate
of \(t\), so its point count over \(\mathbf F_q\) is the one above.

Fix \(z=z_i,\ w=w_i,\ c=1+4z,\ d=1-4z\). The quotient by the
point \((0,0)\) is given by
\[
 X'=X+1+16w+16w/X,\qquad Y'=Y(1-16w/X^2).
\]
Substitution gives \(Y'^2=X'(X'-c^2)(X'-d^2)\). The rational
map has degree two and sends the identity to the identity, hence
is an isogeny. The normalized substitution \(X'=c^2(X''+1)\),
\(Y'=c^3Y''\) gives \(\mathcal E_{w_{i-1}}\), since
\(1-d^2/c^2=16z/c^2\). Denote the full step by
\(\phi_i:\mathcal E_{w_i}\to\mathcal E_{w_{i-1}}\). Its
differential multiplier is \(c\), as
\[
 \phi_i^*\frac{dX''}{2Y''}=c\,\frac{dX}{2Y}.
\]
The common scaling of the good-model differentials cancels.
The composite \(\Phi=\phi_1\circ\cdots\circ\phi_r\) is an
endomorphism of \(\mathcal E_{w_0}\) with differential multiplier
\(U=\prod_i(1+4z_i)\).

## Identifying the reduced endomorphism

We use the standard good-reduction specialization of isogenies.
The smooth proper elliptic models are their Néron models, so the
maps extend and reduction respects composition. Specialization of
endomorphisms is injective. Indeed reduction identifies geometric
torsion of every odd order by étaleness. An endomorphism reducing
to zero kills all of that torsion, forcing the endomorphism to
be zero.

In the good models the step on the first coordinate is
\[
          x''=\frac{(x-z_i)^2}{x(1+4z_i)^2}
                  \ \longmapsto\ x+\bar w_i/x
                  \quad\text{on reduction}.
\]
Let \(F_i\) be relative Frobenius from the reduced curve of
index \(i-1\) to that of index \(i\). The first coordinate of
\(F_i\circ\bar\phi_i\) is \(x^2+\bar w_i^2/x^2\). This is
precisely the first coordinate of doubling on
\(y^2+xy=x^3+\bar w_i^2\). For instance the tangent slope is
\(x+y/x\) and its square plus itself gives this expression.
Two maps to this cubic with the same first coordinate agree
up to sign, since the two second coordinates above a generic
\(x\) differ by \(x\). Therefore \(F_i\circ\bar\phi_i=\pm[2]\).

Writing \(\pi=F_r\circ\cdots\circ F_1\) for the \(q\)-Frobenius,
successive cancellation gives \(\pi\circ\bar\Phi=\pm[q]\).
Thus \(\bar\Phi=\pm\widehat\pi\) by the dual isogeny identity
and cancellation of the nonzero isogeny \(\pi\). Both \(\pi\)
and \(\widehat\pi\) satisfy the Frobenius characteristic
polynomial \(X^2-aX+q\). Injectivity of specialization lifts the
same equation to \(\pm\Phi\). Its action on differentials shows
that \(\pm U\) satisfies \(X^2-aX+q=0\).

To fix the sign, choose \(v\in\mathbf F_q\) with \(v^4=t\).
The point \((v,v^2)\) doubles to the nonidentity point
\((0,v^2)\) of order two. Thus \(4\mid\#E_t(\mathbf F_q)\)
and \(a\equiv q+1\bmod4\). In particular \(a\) is odd, giving
a unique odd root \(\alpha\) by Hensel's lemma. Since
\(\alpha=a-q/\alpha\), it satisfies
\(\alpha\equiv a-q\equiv1\bmod4\), also for \(q=2\).
But \(U\equiv1\bmod4\), so \(U=\alpha\).

Finally put \(V=\prod_i(1-4z_i)\). Multiplying the step identities
\[
       1-16 w_{i-1}=\frac{(1-4z_i)^2}{(1+4z_i)^2}
\]
gives \(UV=V^2/U^2\), because \(w_i=z_i^2\). This proves
\(V=U^3\) and the claimed inverse square.

## Exactly how many point-count bits are present

For two parameters over the same field,
\[
 a_1-a_2=(\alpha_1-\alpha_2)
                 \left(1-\frac{q}{\alpha_1\alpha_2}\right).
\]
The factor in parentheses is odd. On \(1+4\mathbf Z_2\) the
logarithm preserves valuations of differences, by applying its
series to the ratio. It follows that
\[
 \nu_2(\mathcal L(t_1)-\mathcal L(t_2))=
 \nu_2\left(\frac{\#E_{t_1}(\mathbf F_q)-
                      \#E_{t_2}(\mathbf F_q)}4\right).
\]
In particular one can invert the transformation modulo \(2^b\)
using
\[
 \alpha=\exp(-4\mathcal L(t)),\qquad
 \#E_t(\mathbf F_q)=q+1-\alpha-q/\alpha
                     \pmod{2^{b+2}}.
\]
The Hasse interval has length \(4\sqrt q\). Thus for \(b>r/2\)
these bits determine the full count.

There is also a binary Kloosterman-sum form. Set
\[
 \operatorname{Kl}(t)=\sum_{x\in\mathbf F_q^\times}
              (-1)^{\operatorname{Tr}_{\mathbf F_q/\mathbf F_2}(x+t/x)} .
\]
Dividing the curve equation by \(x^2\) for \(x\ne0\) gives
an Artin–Schreier equation with right side \(x+t/x^2\).
Taking traces turns the second summand into \(\sqrt t/x\).
The point at zero and the point at infinity then give
\(a=-\operatorname{Kl}(\sqrt t)=-\operatorname{Kl}(t)\), the
last equality by squaring field elements. For \(r\ge b+2\)
one has \(\alpha\equiv a\bmod 2^{b+2}\), so
\[
       \mathcal L(t)\equiv
        -\log(-\operatorname{Kl}(t))/4\bmod2^b .
\]
At the first bit the orbit formula also gives
\(\mathcal L(t)\equiv\operatorname{Tr}(t)\equiv
\#E_t(\mathbf F_q)/4\bmod2\), since
\(\log((1+4z)/(1-4z))/8=z+16z^3/3+\cdots\).

## Independent checks

The replay uses all 247 nonzero parameters in the fields of sizes
2 through 128 and all seven zero parameters. It counts points by
assigning each affine pair to its parameter, then checks the
Kloosterman sums by direct field multiplication in binary.
Separately, it lifts the entire periodic orbit in a polynomial
quotient over \(\mathbf Z/2^{42}\) and Hensel-lifts the scalar
unit root from the point count. Both products and their ratio
agree modulo \(2^{42}\) in every nonsingular case. The two
directions \(\alpha^2,\alpha^{-2}\) differ in all 247 cases
at this precision.

The odd-power expansion
\(\sum_{j\ge0}16^j z^{2j+1}/(2j+1)\) agrees with
\(-\log(\alpha)/4\) modulo \(2^{40}\). The replay also checks
the difference valuations between all distinct point counts
in each field and the shorter logarithm for \(r\ge3\).
At \(t=1\) over \(\mathbf F_2\) the point count is four,
\(\alpha=2534864560037\) and the ratio is \(633716140009\)
modulo \(2^{42}\). The log sum is \(474298268185\bmod2^{40}\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_orbit_trace.py
~~~

One low-priority thread used 0.1731 CPU seconds in the script,
0.40 seconds elapsed and 27,082,752 bytes peak resident memory.
