# Sections of the common weight-two product

The [gap calculation](proth_diffusion_gap.md) replaces the last
166,096,405 active weight-two factors by a common series evaluated
at different powers. In its scaled variable, write
\[
 I=166096401,\qquad \lambda=-L(1)^2,\qquad
 D_I(x)=\prod_{i\ge I}\mathcal E(x^{1+2^i})^\lambda .
\]
Here \(L(1)\) is the odd normalized limit from that calculation,
and \(\mathcal E\) is the [Artin–Hasse exponential](proth_diffusion_ghost.md).
We use its binary reduction unless a lift is specified. Factors
past the active interval start above the target \(29\cdot2^{332192801}\).

The logarithmic derivative of this whole product satisfies one
**quartic** equation. More generally, for \(1\le s\le I\), put
\(q=2^s\) and write
\[
 C_{q,r}D_I=\sum_{j\ge0}[x^{qj+r}]D_I\,x^j,\qquad
 Y_r=\frac{x^r(C_{q,r}D_I)^q}{D_I},\qquad 0\le r<q .
\]
All \(q\) normalized sections can be obtained from a common
tower of \(s\) quartic equations. Each \(Y_r\) separately has
degree **exactly \(4^s\)** over \(k(x)\), \(k=\overline{\mathbf F}_2\),
for \(I\ge2\). So does the ratio of two sections whose indices
differ by an odd number. At \(s=I\) this gives degree
\(2^{332192802}\). These are whole-series degrees for the common
product. A way to evaluate an isolated target coefficient of the
full product still needs to account for the other factors.
[Replay](proth_diffusion_template.py)

## First sections

Let \(\tau=\sum_{j\ge0}x^{2^j}\) and \(B=xD_I'/D_I\).
The logarithmic derivative of \(\mathcal E(t)\) is
\(t\mathcal E'(t)/\mathcal E(t)=\sum_{j\ge0}t^{2^j}\).
Every \(1+2^i\) and \(\lambda\) is odd. Therefore
\[
 B=\sum_{i\ge I,\ j\ge0}x^{2^j(1+2^i)},\quad
 B^2+B=x\tau^{2^I},\quad \tau^2+\tau=x ,
\]
and elimination gives
\[
              B^4+(1+x)B^2+xB=x^{2^I+2}.                   \tag{1}
\]
The even and odd parts of \(D_I\) are \(D_I(1+B)\) and \(D_I B\),
respectively. Thus
\[
 Y_0=1+B,\qquad Y_1=B,\qquad
 \frac{C_{2,1}D_I}{C_{2,0}D_I}
        =\frac{\tau^{2^{I-1}}}{1+B}.
\]
For the ratio, square both sides and use \(B^2+B=x\tau^{2^I}\).
This removes the need to keep separate unknown series for the
two first sections. The common factor \(C_{2,0}D_I\) still enters
an unnormalized coefficient.

## One lifted equation

Use 2-typical Witt vectors with Teichmüller representative
\([z]=(z,0,\ldots)\) and Frobenius \(F\), which squares each
coordinate in characteristic two. Take
\[
 \mathbf A=\sum_{j\ge0}[x^{2^j}],\quad
 \mathbf Z=[x]F^I\mathbf A,\quad
 \mathbf S=\sum_{j\ge0}F^j\mathbf Z .
\]
These sums converge coefficientwise in the \(x\)-adic topology
at every fixed Witt length. Their first coordinates are
\(\tau,\ x\tau^{2^I},\ B\). Telescoping gives
\[
 (1-F)\mathbf A=[x],\qquad (1-F)\mathbf S=[x]F^I\mathbf A.
\]
Apply \(1-F\) to \([x]^{-1}(1-F)\mathbf S\) and multiply by
\([x]^2\). The result is the Witt lift of (1),
\[
       \boxed{F^2\mathbf S-(1+[x])F\mathbf S+[x]\mathbf S
                         =[x]^{2^I+2}.}                     \tag{2}
\]
One may solve in coordinate order. With the lower coordinates
fixed, changing coordinate \(j\) by \(v\) changes the left side
there by \(v^4+(1+x^{2^j})v^2+x^{2^j}v\). This follows from the
usual triangular Witt multiplication rule, under which a scalar
with first coordinate \(c\) acts by \(c^{2^j}\) on that layer.
The sums above specify the branch. The length-\(s\) vector
\(\mathbf S\) also gives the length-\(s\) vector \(\mathbf A\) by
\[
 \mathbf A=[x]^{-1}(1-F)\mathbf S+\sum_{j=0}^{I-1}[x^{2^j}].
\]

## Recovering all normalized sections

Use the Hasse expansion
\[
 R(u)=\frac{D_I((1+u)x)}{D_I(x)}
       =\sum_{r=0}^{q-1}Y_r(1+u)^r\pmod {u^q}.               \tag{3}
\]
Indeed \((1+u)^q=1\bmod u^q\). The polynomials \((1+u)^r\)
are a basis through degree \(q-1\), and in particular
\(Y_0=\sum_{n<q}[u^n]R(u)\).

For an explicit computation work in the Witt ring of the perfect
closure of \(k((x))\). This permits division of multiples of
\(2^j\) by \(2^j\). Reduction modulo \(2^s\) keeps exactly the
first \(s\) Witt coordinates. In (3) every exponent \(d_i=1+2^i\)
has \((1+u)^{d_i}=1+u\bmod u^q\) in characteristic two, since
\(s\le I\). We may therefore lift (3) to the following integral
series before reducing modulo two,
\[
 \widetilde R(u)=
 \prod_{i\ge I}\left(
 \frac{\mathcal E((1+u)[x]^{d_i})}{\mathcal E([x]^{d_i})}
                         \right)^\lambda .
\]
Here the integral exponential is defined by
\(\log\mathcal E(v)=\sum_{j\ge0}v^{2^j}/2^j\). Let
\(G_n=[u^n]u\widetilde R'(u)/\widetilde R(u)\) for \(n\ge1\).
Differentiating in \(u\), with \(b_j=\binom{2^j-1}{n-1}\), gives
\[
 G_n=\lambda\sum_{j\ge0} b_j F^j\mathbf Z
    =\lambda\left(b_0\mathbf S+
            \sum_{j\ge1}(b_j-b_{j-1})F^j\mathbf S\right).      \tag{4}
\]
For \(n=2^v d\), \(d\) odd, only \(G_n\bmod 2^{v+1}\)
is needed. In (4) use \(b_j=(-1)^{n-1}\) at this precision
as soon as \(j\ge v+\operatorname{bitlength}(n-1)\),
where zero has bit length zero. This follows from
\[
 b_j=(-1)^{n-1}\prod_{a=1}^{n-1}(1-2^j/a).
\]
Thus the second sum in (4) terminates at the specified precision.

Factor \(\widetilde R=\prod_{n\ge1}\mathcal E(c_n u^n)\) by
successively matching degree \(n\), possible integrally since
\(\mathcal E(z)=1+z+\cdots\). Its logarithmic derivative gives
\[
 \frac{G_{2^v d}}d=\sum_{j=0}^{v}2^j c_{2^j d}^{\,2^{v-j}}.   \tag{5}
\]
Given the earlier \(c\)'s modulo two, one can use any lifts for
them on the right modulo \(2^{v+1}\). Squaring increases the
precision of a congruence modulo two by at least one bit each
time. Subtract their terms and divide by \(2^v\) to recover
\(c_{2^v d}\bmod2\). For \(n<2^s\) one has \(v<s\), proving that
the first \(s\) coordinates of \(\mathbf S\) suffice.

For example, the second coefficient at \(s\ge2\) is
\[
                       [u^2]R=S_1+B^4 ,
\]
where \(S_1\) is the second Witt coordinate, with \(S_0=B\).
Indeed \(G_1=\lambda\mathbf S\) and
\(G_2\equiv\lambda(-F\mathbf S+2F\mathbf Z)\bmod4\).
Now \(2[u^2]\widetilde R=G_1^2+G_2\),
\((\mathbf S^2-F\mathbf S)/2\bmod2=S_1\), and
\(\binom\lambda2\) is odd since \(\lambda=-L(1)^2=3\bmod4\).
The two extra terms after division are
\(B^2+(B+B^2)^2=B^4\).

Let \(K_s=k(x)(S_0,\ldots,S_{s-1})\).
The divisions in (5) initially put the binary coefficients in
the perfect closure of \(K_s\). In fact they belong to \(K_s\)
itself. The defining sums place \(K_s\) inside \(k((x))\), and
(2) is separable at each step. If \(f\in K_s\) has a square root
in \(k((x))\), its derivative vanishes, hence \(f\in K_s^2\).
Indeed \([K_s:K_s^2]=2\) and \(x'=1\). Iteration removes the
purely inseparable extensions. This applies to the coefficients
of (3) and also to extracting \(q\)-th roots of ratios.

## Why a single normalized section has full degree

All Witt vectors in this argument have length \(s\). First,
\((1-F)\mathbf A=[x]\) gives a cyclic extension of degree
\(2^s\) over \(k(x)\). The possible translations are
\(W_s(\mathbf F_2)=\mathbb Z/2^s\), and every conjugate is
obtained by a translation. The projection of the Galois group
onto the first coordinate is nontrivial because
\(\tau^2+\tau=x\) has no rational solution, by the odd pole
order at infinity. A subgroup mapping onto that first coordinate
must be the full cyclic group.

Over the field of \(\mathbf A\), the second equation
\((1-F)\mathbf S=[x]F^I\mathbf A\) gives the same degree by
the same argument once \(B\) is shown to be outside that field.
The second Witt coordinate \(A_1\) is the sum of pairwise
products of distinct \(x^{2^j}\), by the second coordinate of
Witt addition. Consequently \(B+A_1\) solves
\[
                   z^2+z=\sum_{i=1}^{I-1}x^{1+2^i}.
\]
For \(I\ge2\) the right side has odd degree greater than one,
even after adding \(x\). The resulting quadratic field is
therefore distinct from \(k(x,\tau)\). Otherwise \(z+\tau\)
would be rational, again impossible by the pole order. The
cyclic tower of \(\mathbf A\) through length \(\max(2,s)\)
has only one quadratic subfield, so it cannot contain \(B\).
This proves \([K_s:k(x)]=4^s\).

All automorphisms are given by
\[
   \mathbf A\mapsto\mathbf A+a,\qquad
   \mathbf S\mapsto\mathbf S+a\mathbf A+b,\qquad
   a,b\in\mathbb Z/2^s .
\]
These are all solutions of the transformed equations and the
degree realizes their number. The group is abelian, with
composition \((a,b)(c,d)=(a+c,b+d+ac)\).

To see the action on (3), for a nonidentity translation put
\(e=\min(\nu_2 a,\nu_2 b)<s\), taking valuation \(s\) at zero.
Formula (4) shows that every \(G_n\) is fixed modulo \(2^e\).
At \(n=2^e\), the binomial \(b_j\) is even for \(j<e\) and
odd for \(j\ge e\). The change in \(G_{2^e}\), divided by \(2^e\)
and reduced modulo two, is therefore
\[
                (a/2^e\bmod2)\,\tau^{2^e}+(b/2^e\bmod2).
\]
It is nonzero since \(\tau\) is nonconstant and \(\lambda\) odd.
By (5) all earlier binary \(c_n\)'s are fixed, so this changes
\(c_{2^e}\) and hence \([u^{2^e}]R\). In particular no
nonidentity element fixes all the \(Y_r\).

For \(a=0\), telescoping (4) changes \(G_n\) by
\(\lambda b(-1)^{n-1}\) at the needed precision. This is
exactly the logarithmic derivative contribution from multiplying
the lift by \((1+u)^{\lambda b}\). By (5) the normalized sections
in (3) are cyclically permuted by adding \(\lambda b\bmod q\)
to their indices in the expansion. These are all shifts.
As the group commutes, fixing one \(Y_r\) forces every translate
to be fixed. Thus each has degree \(4^s\).

Every \(Y_r\) is nonzero by transitivity and \(\sum_rY_r=1\).
If a group element fixes \(Y_r/Y_t\) with \(r-t\) odd, it fixes
all simultaneous translates of this ratio. Stepping by \(r-t\)
visits the entire cyclic index set, so all the \(Y_r\) must have
been multiplied by the same scalar. Their sum forces that scalar
to be one. Finally
\[
          Y_r/Y_t=x^{r-t}(C_{q,r}D_I/C_{q,t}D_I)^q
\]
gives the same degree for the section ratio.

## Exact depth of an affine Frobenius equation

For an equation \(\sum_{j=0}^d c_jY_r^{2^j}=c\) over \(k(x)\)
with \(c_d\ne0\), the minimum \(d\) is
\[
                       q(q+1)/2-1 .
\]
At the indicated prize depth this is
\(2^{332192801}+2^{166096400}-1\).

Put \(K_A=k(x)(A_0,\ldots,A_{s-1})\). Over this field the
\(Y_j\)'s form a basis of \(K_s\). Indeed the translation
\(T=(0,1)\) cycles them and
\((1+T)^{q-1}Y_r=\sum_jY_j=1\), whereas \((1+T)^q=0\).
Thus the \(q\) successive powers of \(1+T\) through exponent
\(q-1\) applied to \(Y_r\) are independent, by applying the
highest surviving power to any proposed relation.

Define the single-factor expansion
\[
 U(u)=\left(\frac{\mathcal E((1+u)x)}{\mathcal E(x)}\right)^\lambda
       \bmod u^q .
\]
Its logarithmic coefficients have (4) with \(\mathbf S\)
replaced by \(\mathbf A\), since \((1-F)\mathbf A=[x]\).
Thus \(U\) has coefficients in \(K_A\) and starts with
\(1+\tau u\). Applying (4) and (5) to each translation gives
\[
             (a,b)R=R\,U^a(1+u)^{\lambda b}\bmod u^q .
\]
The exponents may be read modulo \(q\) since each factor with
constant one has \(q\)-th power one in this truncated ring.

For \(p\in K_A[u]/(u^q)\), read the coefficient of the basis
element \((1+u)^r\) in \(Rp\). This is a \(K_A\)-linear
isomorphism onto \(K_s\), because \(p=(1+u)^j\) maps to
\(Y_{r-j\bmod q}\). Hence the binary span of the conjugates of
\(Y_r\) has the same dimension as the span of
\(U^a(1+u)^b,\ 0\le a,b<q\). Binomial expansion in either
direction replaces that family by
\(u^i(U-1)^j\) with \(i+j<q\), all higher total degrees
vanishing. These are independent over \(\mathbf F_2\). At the
lowest total degree in a relation the leading coefficients are
distinct powers \(\tau^j\), independent since \(\tau\) is a
nonconstant series. The dimension is therefore \(q(q+1)/2\).
The span \(V\) of differences of conjugates has codimension one
in this span, since all the original multipliers have constant
one and their differences generate the kernel of evaluation at zero.

The additive part of any proposed equation vanishes on \(V\),
forcing \(d\ge\dim V\) by counting roots. Conversely
\(\prod_{v\in V}(X+v)\) is additive. Adding a basis vector \(w\)
to a subspace with polynomial \(p\) replaces \(p\) by
\(p^2+p(w)p\). Its coefficients and its value at \(Y_r\) are
fixed by the Galois group because the difference space is stable.
This gives an equation attaining the bound.

## Checks

The replay constructs the common product by multiplying binary
Artin–Hasse factors. Separately it reconstructs the Hasse
coefficients via (4) and (5) using polynomial arithmetic modulo
powers of two. For \(2\le I\le6,\ s=\min(I,5)\) there are
47,104 coefficient comparisons through degree 511 for the Hasse
expansions and another 47,104 after changing to the normalized
sections. It also verifies the first section ratio and the
second Hasse coefficient by the elementary symmetric sums.
At \(I=s=2,3\) the script applies all translations to the lifted
coefficients. The normalized zero section has 16 and 64 distinct
images respectively through degree 127. Their binary ranks are
10 and 36, with difference ranks 9 and 35. The replay checks
the cyclic shifts and the first coefficient moved by each translation.

One low-priority M4 thread used 0.0453 CPU seconds inside the
script, 0.24 seconds elapsed and 35,127,296 bytes peak resident
memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_template.py
~~~
