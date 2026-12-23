# Degree and linear rank of the divided theta ratio

At depth \(b=m-3\) put \(D=2^b,\ M=8D,\ j=b+2\).
For \(b\ge2\) the [Cartier ratio](proth_diffusion_cartier.md)
\(R_j=C_0^b(SA)/C_0^b(A)\) has degree **\(2D\)** over the
perfect closure of the base below. For \(m=332192807\) this
gives degree **\(2^{332192805}\)**, and the linear span of its
conjugates has dimension greater than
**\(2^{332192804}-2^{166096406}\)**. The proof uses a family
of explicit small-prime times square witnesses.

Before division the corrected numerator has rank **\(D-2\)**
for \(b\ge1\). Its only linear relations are the sums on the two
parity classes of the residue index. These bounds constrain joint
linear representations of the conjugates as whole series. They
leave open a shortcut for one coefficient. [Replay](proth_diffusion_trace_ratio.py)

## A single inverse substitution

Work in characteristic two. Write
\[
 t=t(q)=\sum_{n>0,\ n\ \mathrm{odd}} q^{n^2},\qquad
 S(x)=\sum_{i\ge0}x^{2\cdot4^i},\qquad y=t^8.
\]
Write \(Q(x)\) for the composition inverse of \(t(q)\) and
\(A(x)=(x/Q(x))^{1/8}\) for the [inverse unit](proth_diffusion_ghost.md)
reduced modulo two. Thus \(A(t)^8=t/q\).
The series used for the numerator is
\[
            t S(t)^8=t\sum_{n>0}q^{16n^2}.
\]
Indeed \(\sum_{i\ge0}t^{4^i}\) lists all positive squares, and the
even coordinate has to be a multiple of four at exponents \(1\bmod8\).

Let \(Y_r\) and \(J_r\) retain the terms of \(t\) and \(t S(t)^8\)
respectively at exponents \(1+8r\bmod M\), for \(0\le r<D\).
Then \(R_j^M=J_0/Y_0\). Use the base
\(K=\overline{\mathbf F}_2(t)^{\rm perf}\) and the
[cyclic theta field](proth_eta_field.md) \(K_j\) over it. For each
\(r\) there is a unique odd \(a\bmod 2^j\) up to sign with
\(a^2=1+8r\bmod M\), and \(Y_r=Z_{j,a}\).
The automorphism \(\sigma_i\) for the class with square \(1+8i\)
takes \(Y_r\) to \(Y_{i+r+8ir\bmod D}\).

Introduce
\[
 g(U)=\frac{Q(t(1+U))}{Q(t)},\quad
 F(V)=\frac{t(q(1+V))}{t(q)}-1,\qquad
 W=U^8,\quad H(W)=\frac{A(y(1+W))}{A(y)} .
\]
The inverse of \(F\) under composition is \(g-1\). Modulo \(V^M\)
we have
\[
             1+F(V)=\sum_{r=0}^{D-1}\frac{Y_r}{t}(1+V)^{1+8r}.
\]
The automorphism \(\sigma_i\) therefore substitutes the
\((1+8i)^{-1}\)-th power for \(1+V\), the inverse being taken
modulo \(M\). Inversion of the composition gives
\[
                \sigma_i g=g^{1+8i}\pmod{U^M}.
\]
This derives the binary action directly. The
[character calculation](proth_diffusion_character.md) studies its
2-adic lift.

For \(P(W)\) over \(K\) modulo \(W^D\), consider the conjugates
\[
 N_r(P)=[U^{M-1}]g^{-1-8r}P(U^8),\qquad
             \sigma_i N_r=N_{i+r+8ir\bmod D}.
\]
Since \(g^{-1}=H(W)/(1+U)\), set
\[
 \psi(W)=\frac{H(W)}{1+W},\qquad X(W)=\frac{H(W)^8}{1+W}=1+\Omega(W).
\]
Extracting the coefficient at \(7\bmod8\) in \(1/(1+U)\) gives
\[
 \boxed{\displaystyle N_r(P)=[W^{D-1}]\psi(W)X(W)^rP(W).}      \tag{1}
\]
Here \(\psi(0)=1,\ \Omega=W+O(W^2)\).

### Recovering the ratio

The two outputs of interest are
\[
           N_r(1)=Y_r/t,\qquad
           N_r(S(yW))=(J_r+S(y)Y_r)/t.                       \tag{2}
\]
For a direct proof substitute \(U=F(V)\) in the formal residue
with differential \(dU/U^M\). All exponents of \(t(q)\) are odd,
so \(F'(V)=(1+F(V))/(1+V)\) and
\(F(V)^M=V^M(1+O(V^M))\). Thus
\[
 N_r(P)=[V^{M-1}]
 \frac{t(q(1+V))}{t(q)}(1+V)^{-2-8r}P(F(V)^8).
\]
For a term \(q^n\) the multiplier from extracting
\([V^{M-1}]\,(1+V)^{n-2-8r}\) is the indicator of
\(n=1+8r\bmod M\). This also holds for negative exponents by
periodicity. For the second identity use additivity to obtain
\(S(yF(V)^8)=S(t(q(1+V))^8)+S(y)\), then apply the same indicator.
This handles \(S(y)\) before taking conjugates, since it lies in
a degree-four extension of \(K\).

In particular
\[
             R_j^M=S(y)+\frac{N_0(S(yW))}{N_0(1)} .
\]
Equivalently \(R_j=C_0^b(SA)/C_0^b(A)\), where \(C_0\) keeps the
even powers and halves their exponents. Indeed at \(r=0\) the two
coefficient extractions for \(J_0/t,Y_0/t\) in (1) use
\((SA)(y(1+W)), A(y(1+W))\) divided by \((1+W)A(y)\).
Extracting \(W^{D-1}\) retains exactly the powers of \(y\)
divisible by \(D\). Since \(y=t^8\), this gives the stated ratio.

## Rank for every input polynomial

If \(P\ne0\bmod W^D\) starts at \(p_d W^d\), the \(K\)-linear
span of the \(D\) conjugates \(N_r(P)\) has dimension **\(D-d\)**.
For the zero polynomial the rank is zero.

To see this, form the conjugate matrix with entries
\[
     \sigma_i N_r=[W^{D-1}]\psi(W)P(W)(1+\Omega)^{i+r+8ir}.
\]
Its rank over \(K_j\) equals the desired dimension over \(K\).
In fact the embeddings of a finite separable extension applied to
a base-field basis give an invertible matrix by the discriminant
criterion. Multiplying by this matrix takes base-field coordinates
to the columns displayed here.

Change both indices to their binomial bases
\(\binom{i}{k},\binom{r}{l}\) for \(0\le k,l<D\), whose
evaluation matrices are unit triangular. Expand the last factor as
\[
 \sum_{a,c,n\ge0}\binom ia\binom rc\binom{ir}{n}\Omega^{a+c+8n}.
\]
Before reduction modulo two each coefficient is an integer-valued
polynomial in \(i,r\) of total degree at most \(a+c+2n\).
Its expansion in binomial polynomials has integer coefficients by
successive finite differences, and total degree at most that bound.
Only terms with \(a+c+8n\le D-1-d\) can survive by the order of
\(\Omega\). Hence the entry at \(k,l\) vanishes if \(k+l>D-1-d\).
When \(k+l=D-1-d\), only \(n=0,\ a=k,\ c=l\) can contribute,
giving precisely \(p_d\). The leading square of size \(D-d\)
is invertible by this anti-diagonal and all remaining rows and
columns vanish.

For the corrected numerator \(P=S(yW)\) we have \(d=2,\ p_2=y^2\)
at \(D\ge4\). The relations can also be read directly. Differentiating
the geometric sum by Hasse coefficients gives
\[
 \sum_{r=0}^{D-1}\binom{r}{k}X^r=X^k(1+X)^{D-1-k}.
\]
In (1) the weighted sum is therefore zero for \(k<d\) and \(p_d\)
for \(k=d\). In particular the sums on even and odd \(r\) each
vanish, and the sum for \(r=2,3\bmod4\) is \(t^{16}\).
At \(D=2\) both corrected outputs are zero. These rank statements
apply to the corrected numerators before division by \(Y_r/t\).

## Division still leaves almost full rank

Write \(B_r=N_r(S(yW))/N_r(1)=J_r/Y_r+S(y)\in K_j\). At
\(q=0\) each \(Y_r\) begins at \(q^{a^2}\) for the unique odd
\(0<a<2D\) with \(a^2=1+8r\bmod 8D\). Thus any pole of \(B_r\)
has order strictly less than \(a^2\), since \(S(y)\) is regular
there. We exhibit a very large pole among these conjugates.

### A witness from the quadratic ring of discriminant 17

For \(b\ge10\) let \(L=2^{\lceil b/2\rceil+4}\le D/2\).
There are positive odd integers \(c,v\) and \(w\in\{1,19\}\)
satisfying
\[
 17v^2=c^2+4Dw,\qquad 17\nmid v,\qquad
 c\le14\sqrt D,\qquad c+w<L.                                 \tag{3}
\]
Indeed put \(\alpha=(3+\sqrt{17})/2,\ \epsilon=4+\sqrt{17}\),
of norms \(-2,-1\). Choose \(e\) of parity \(1-b\bmod2\)
such that
\[
 \beta=\alpha^b\epsilon^e,\qquad
 \epsilon^{-1}\sqrt D\le\beta\le\epsilon\sqrt D .
\]
Successive choices differ by a factor \(\epsilon^2\), so this is
possible. The conjugate is \(-D/\beta\). Write
\(\beta=(c+v\sqrt{17})/2\), replacing \(\beta\) by the negative
of its conjugate if needed to give \(c\ge0\). Both numerators are
odd. In fact \(\alpha^2=3\alpha+2\) gives an odd coefficient
of \(\alpha\) in every positive power, and multiplying by
\(\epsilon^{\pm1}\) preserves odd numerators. Hence
\[
        0<c\le(\epsilon-\epsilon^{-1})\sqrt D=8\sqrt D,
        \qquad 17v^2=c^2+4D .
\]
If \(17\nmid v\), take \(w=1\). Otherwise \(17\nmid c\).
Multiplication by \(6-\sqrt{17}\) of norm 19 replaces the
numerators by \(|6c-17v|,\ 6v-c\), taking the absolute value
after multiplication. These are positive odd integers, and the
second is prime to 17. For \(0\le x\le8\) the function
\(6x-\sqrt{17(x^2+4)}\) increases from \(-2\sqrt{17}\) to 14.
Taking \(x=c/\sqrt D\) gives the claimed bound on the new first
numerator. Finally \(14\sqrt D+19<16\sqrt D\le L\).

The positive odd/even square count at \(n=17v^2\) is odd. By the
two-square formula the number of ordered signed representations
is \(4\cdot2\prod_{p\mid v,\ p=1\bmod4}(2\nu_p(v)+1)\).
There are no axis solutions. Each positive odd/even pair occurs
eight times and its even coordinate is a multiple of four since
\(n=1\bmod8\). Thus \(q^n\) occurs in the numerator series.

At \(a=2D-c\), we have \(a^2=n\bmod 8D\), since \(c,w\) are odd
and \(D\) is even. The corresponding \(B_r\) has a pole of order
\(h\) at least
\[
       a^2-n=4D(D-c-w)>(2D-2L)^2 .                           \tag{4}
\]
Indeed \(c+w<L\le D/2\). Earlier numerator terms can only
increase the leading pole order.

### Detecting linearly independent conjugates at that pole

Reorder the indices by \(1+8r_i=25^i\bmod8D\) and form
\[
            C(Z)=\sum_{i=0}^{D-1}B_{r_i}Z^i.
\]
The conjugate matrix is a cyclic convolution matrix up to a column
permutation. Its rank equals the rank of multiplication by \(C\)
modulo \(Z^D-1=(Z+1)^D\), hence is \(D-\mathrm{ord}_{Z=1}C\).

Modulo \((Z+1)^L=Z^L-1\), the coefficient of \(q^{-h}\) in
\(C\) is nonzero. Any contributing root \(a_i\) must satisfy
\(a_i^2>h\), so \(0<2D-a_i<2L\) by (4). If two indices agree
modulo \(L\), their roots agree up to sign modulo \(4L\) by
the order of 5 in the [theta group](proth_eta_field.md).
Their offsets \(2D-a_i\) agree up to sign as well. Two positive
integers below \(2L\) can do this only if equal. Thus reduction
modulo \(Z^L-1\) keeps all the contributions at distinct positions,
including the leading term from (4). This proves rank **\(>D-L\)**.

The same bound holds for the conjugates of \(R_j^M=B_0+S(y)\).
Lift the generator to the compositum with \(K(S(y))\), whose
Galois group over \(K\) has exponent two. The lift has order \(D\)
because \(D\) is even. Along this cyclic orbit the new summands
are \(S(y)\) plus constants, all regular at \(q=0\). The same
pole argument applies to this cyclic submatrix. Frobenius preserves
rank over the perfect base, giving the bound for \(R_j\).

## Exact degrees

For \(b\ge10\) the rank \(>D/2\) implies \(K(B_0)=K_j\), since
every proper subfield over \(K\) has degree at most \(D/2\).
More explicitly the unique involution exchanges roots \(c\) and
\(2D-c\), by multiplication by \(1+2D\bmod4D\). Their \(B_r\)
values differ by a function with a pole by (4), since
\(c<L\le D/2\). For \(2\le b\le9\) the same conclusion follows
with \(c=1\) and witnesses \(n=1+4Dw\) for the respective values
\[
                      1,\ 3,\ 3,\ 5,\ 1,\ 15,\ 1,\ 9 .
\]
The replay counts an odd number of positive pairs in each case
and checks \((2D-1)^2-n>1\).

The field \(K(S(y))\) has group the additive group of
\(\mathbf F_4\). Indeed \(S(y)^4+S(y)=t^{16}\), and the map
\(z\mapsto z^4+z\) defines a separable degree-four extension
over a rational function field, preserved by perfecting the base.
The intersection with \(K_j\) has degree two. It contains the
quadratic field generated by \(S(y)^2+S(y)\), whose
Artin–Schreier right hand side \(t^{16}\) reduces to \(t\)
as for the first theta layer. Cyclicity of \(K_j/K\) excludes
a larger elementary abelian quotient.

The compositum therefore has degree \(2D\). Any nontrivial
stabilizer of \(B_0+S(y)\) would contain an involution. If that
involution fixes \(K_j\), it changes \(S(y)\) by a nonzero
constant. Otherwise its restriction is the unique theta
involution, which changes \(B_0\) by a nonconstant function since
some conjugate of that difference has a pole, as just proved.
Neither involution can stabilize the sum. This gives degree
**\(2D\)** for \(R_j^M\) and hence for \(R_j\).

## Small checks

The [standalone replay](proth_diffusion_trace_ratio.py) computes the
unit by solving \(A(x)=T(x/A(x)^8)\) by substitution, where
\(T(s)=\sum_{n\ge0}s^{n(n+1)/2}\) and \(t(q)=qT(q^8)\).
It checks (1) and (2) against direct enumeration of positive square
pairs for all **255 residue pairs** over \(D=1,2,\ldots,128\)
at powers of two, through degree 256 in \(s=q^8\) after removing
the initial \(q\). It checks the zero region and leading
anti-diagonal of **32** conjugate matrices for four inputs per depth.
At \(D=128\) the ranks are 128, 126, 127 and 1 for \(1,\ S(yW),\
y(W+W^3),\ yW^{127}\).

The replay also checks (3) and (4) at depths 10 through 128,
including eight uses of the norm-19 adjustment. It enumerates
the witnesses through depth 16 and computes the ranks after
retaining only the pole parts for \(D=4,8,16,32,64,128\).
Those ranks are \(4,7,15,32,64,128\). A low-priority single-thread
run used 0.4492 internal CPU seconds and 18,726,912 bytes peak
resident memory.
