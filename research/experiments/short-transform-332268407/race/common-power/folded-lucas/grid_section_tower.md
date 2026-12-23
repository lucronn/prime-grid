# Section ratios of the depth-one correction

For the [first doubled-grid query](grid_scalar_double.md), replacing
every odd correction input by evens and then every remaining index
\(2\bmod4\) by multiples of four leaves **at least \(2^{332192792}\)**
distinct inputs after all XOR cancellations. The original count is
less than \(2^{263256567}\). The first [sparse identity](grid_joint_tree.md)
therefore fails as a global recursive reduction already at its second step.

At every depth the child ratio exists and is algebraic. For a split into
\(Q=2^k\) sections, each sibling ratio has degree exactly \(Q\).
The actual weighted projection has a cyclic orbit of size
\(2^{332192803}\). More than \(2^{332192776}\) conjugates have distinct
leading positions within the requested prefix. These bounds concern
explicit substitutions and algebraic representations. Evaluating a
single bit through a different implicit calculation remains open.

[Replay and finite certificates](grid_section_tower.py)

## Normalized sections and their exact degrees

Work in characteristic two over \(K=\overline{\mathbf F}_2\), with
\(C(x)=C_1(x)=\sum c_i x^i\). Write \(\Pi_j^Q\) for retaining exponents
\(j\bmod Q\) without renumbering. Put
\[
 C_{Q,j}=\sum_{i\ge0}c_{Qi+j}x^i,\qquad
 A_{Q,j}=\frac{\Pi_j^Q C}{C}=\frac{x^j C_{Q,j}^Q}{C},\quad 0\le j<Q.
\]
For \(Q>1,\ S=Q/2\), the unique involution \(\tau\) in the cyclic
extension at level \(Q\) acts by
\[
 \boxed{\tau A_{Q,j}=A_{Q,j}+(1+x)^{-S}A_{S,j\bmod S}.}
\]

Here is the derivation. Use the [level-three parameter](grid_read_modular.md)
\(x=x(z),\ z=q^{24},\ x=W(q)^{24}\), where \(W(q)=\sum_{a>0,3\nmid a}q^{a^2}\).
Write \(D=W+W^4=qE_1(z)\). We have
\(C(x)^3=E_1(z)/(1+x)^2\) and \(zx'(z)/x=1+x\).
In the ring \(g^Q=1\) put
\[
 B(g)=E_1(zg)/E_1(z)=\sum_{r<Q}d_rg^r,\qquad T(g)=x(zg)/x(z).
\]
The \(d_r\) are the \(1+24r\bmod8Q\) parts of \(D\) divided by \(D\).
They lie in the [cyclic theta tower](proth_eta_field.md) of degree
\(Q\) over \(K(W)\), at theta index \(k+2\). The construction there
works for every index. The action multiplies odd square residues by
\(u^2\bmod8Q\). For the involution this is \(1+4Q\), giving
\(\tau B(g)=g^S B(g)\).

The coefficients of \(T\) are fixed by \(\tau\). Indeed \(W^3\) has
support on multiples of three, and the coefficient of \(g^j\) in
\(T\) is \((\Pi_{3j}^{Q,q}W^3)^8/W^{24}\). The parts of \(W\)
modulo \(Q\) use only lower theta levels by expanding \(W=D+W^4\)
until the remaining power has all exponents divisible by \(Q\).
All conjugates of the coefficients of \(B,T\) are in \(K((q^{24}))=K((x))\).
For \(T\) this follows from the same permutation of residues in \(W^3\).

Set \(\beta=T(g)\). The coefficient of \(g-1\) in \(T(g)-1\) is
\(1+x\), so the change has an inverse in the truncated ring. Then
\[
 \sum_{j<Q} A_{Q,j}\beta^j=
 B(g)^{1/3}\left(\frac{1+x\beta}{1+x}\right)^{-2/3}.
\]
The fractional exponents on units of augmentation one are taken
modulo \(Q\). The involution multiplies the right side by
\(g^S=1+(\beta^S+1)/(1+x)^S\), proving the formula. All conjugates
are Laurent series in \(x\), so the orbit polynomial descends to
\(K(W)\cap K((x))=K(x)\) by splitting powers of \(W\) modulo 24.

Starting with \(A_{1,0}=1\), the formula shows inductively that every
\(A_{Q,j}\) is nonzero and moved by \(\tau\). Every nontrivial subgroup
of a cyclic 2-group contains the involution. Hence each has degree
\(Q\) over \(K(x)\). The same argument applies to \(A_{Q,j}/A_{S,j}\)
for \(j<S\), which the involution translates by \((1+x)^{-S}\).
For the child ratio \(\rho_{Q,j}=C_{Q,j+S}/C_{Q,j}\) we have
\[
       1+x^S\rho_{Q,j}^{\,Q}=A_{S,j}/A_{Q,j}.
\]
Taking \(Q\)-th powers preserves degree for Laurent series here,
by separating powers of \(x\) modulo \(Q\) in any relation.
Thus each child ratio has exact degree \(Q\). Dividing all sections
by a common unit still leaves these same ratios.

## A certified quartic for the second step

Write \(\rho_1=\rho_{2,0}\), \(\rho_2=\rho_{4,0}\). The sparse first
step has \(\rho_1=1+x+x^2\rho_1^2\). The second satisfies
\[
 \begin{aligned}
  P(x,y)&=x^5+x^6+xy+(1+x^2)y^2+x^2y^3\\
        &\qquad +(x^2+x^3+x^7+x^8)y^4,\qquad y=\rho_2=x+O(x^2),\\
  P(x,\rho_2)&=0 .
 \end{aligned}
\]
A pole bound turns the coefficient check into an exact identity.

At \(Q=4\), expand \(W^3=(D+W^4)^3\). Since \(D\) is supported
at \(1\bmod4\) in \(q\), this gives
\[
 T(g)=\sum_{j=0}^3 x^{3-j}(1+x)^j g^{-j}
     =\frac{g}{1+x(1+g)},\qquad
 g=\frac{(1+x)\beta}{1+x\beta}.
\]
Each \(d_r\) is a sum of two odd theta sections at index four,
for \(q\) and \(q^9\), divided by \(D=t+t_9\) in the theta notation.
For either argument the odd sections \(Z_{j,a}/t\) are integral
over \(K[t]\), with pole order at infinity at most 20 through
index four (use \(t_9\) for the other argument). Indeed the
[theta product formula](proth_eta_field.md) yields
\[
 Z_{j,a}^2+Z_{j-1,a}Z_{j,a}
   =t^{2^{2j-3}} Z_{j-1,a+2^{j-2}}^2 .
\]
Divide by \(t^2\). Starting at \(Z_{2,a}/t=1\), the pole bound
increases by at most 4 and then 16. Since \(t/D=(1+W)^8\),
\(t_9/D=W^8\) and both \(t,t_9\) have degree 12 in \(W\),
the \(d_r\) are integral over \(K[W]\) with pole orders at most
\(12\cdot20+8=248\) in units of the pole of \(W\).

Each \(g^r\) has denominator \((1+x)^4\) and numerator degree at
most four in \(x\), using \(\beta^4=1\). The normalized section
formula now uses \(B(g)^3((1+x\beta)/(1+x))^2\). Thus
\(s=(1+x)^{14} A_{4,0},\ t'=(1+x)^{14} A_{4,2}\) are integral,
with pole bound \(3\cdot248+14\cdot24=1080\).
As \(t'/s=x^2 y^4\), the expression
\[
        (x^2s)^4P(x,y)^4
\]
is an integral polynomial in \(x,s,t'\). Its norm to \(K(W)\)
is a polynomial of degree at most
\(4(32\cdot24+4(1080+48))=21120\). The replay builds \(C\)
from the original nested cubic products and finds zero residual
through 32,768 terms. Already 221 terms force order at \(W=0\)
at least \(24\cdot4\cdot221>21120\), with all other factors integral.
The norm and the residual therefore vanish identically.

## Simultaneous cancellation on the actual input mask

Here \(h=166096401,\ n=6989131,\ L=4^hn+(4^h-1)/3\) and
\(r=(L-7)/6\). Let \(H_j\) contain integers with at most \(j\)
base-four digits all in \(\{0,1,2\}\). The
[original mask](grid_joint_tree.md) pairs the inputs
\(c_{4(r-2t)}\) and \(c_{4(r-2t)+2}\) for \(1+3t\in H_{h-1}\).
The odd inputs are \(c_{2(2r+1-d)+1}\) for \(2+3d\in H_h\).
Thus the series
\[
 R=\sum_{1+3t\in H_{h-1}} x^{2t},\qquad
 V=\sum_{2+3d\in H_h}x^d
\]
index displacements from the largest paired and odd positions.
Write \(\Lambda_b\) for decimation to indices \(2i+b\).

Replacing only the paired inputs at \(2\bmod4\) leaves coefficient
mask \(R(1+\rho_2)\) on \(c_{4(r-i)}\). For the full two steps,
the odd replacements contribute \(\rho_1 V\) on the even indices
\(2(2r+1-d)\). After the second step the mask on \(c_{4(r-i)}\) is
\[
         R+\Lambda_1(\rho_1 V)
          +\rho_2\big(R+\Lambda_0(\rho_1 V)\big).
\]
All additions are XORs. These formulas include every overlap between
the rows of these substitutions.

For \(0\le i<2^{2h-3}\), the formulas are unchanged on replacing
\(H_j\) by \(H_\infty\). Indeed the largest \(V\) index used is
\(2i+1\), with \(2+3(2i+1)<4^h\), and \(1+3\lfloor i/2\rfloor<4^{h-1}\).
All these \(i\) are below \(r\).

### A finite density certificate

The [replay](grid_section_tower.py) represents a series by two linear
maps for \(\Lambda_0,\Lambda_1\), an initial vector and a constant-term
functional over the binary field. The following constructions are exact.

* For \(\rho_1\) use the basis \(1,x,\rho_1,x\rho_1\).
  For \(H_\infty\) use \(A_j(k)=[3k+j\in H_\infty]\), \(j=0,1,2\),
  their binary children and \(A_1(x^2)\). At \(4k+d\) the new
  state is \(\lfloor(3d+j)/4\rfloor\), unless the remainder is 3,
  which gives zero.
* Write \(F(x,u)=P(x,xu)/x^2\). The root \(u=\rho_2/x\)
  has constant one with \(F_u(0,1)=1\). Put \(D_0=F(XY,1+Y)/Y\).
  The diagonal of \(XY(1+Y F_u(XY,1+Y)/D_0)\) is \(\rho_2\).
  Indeed factor \(F(x,1+Y)=(Y+u(x)+1)\) times a unit.
  In \(Y^2 F_u/F\) the logarithmic derivative of the unit has only
  positive \(Y\)-powers. Expanding the linear factor in \((u+1)/Y\)
  gives constant term \(u+1\). Substitution \(x=XY\) converts
  this constant term to the diagonal. For each digit \(b\), multiply
  the numerator by \(D_0\), retain exponents \((2i+b,2j+b)\) and
  halve after removing \(b\). The denominator stays \(D_0\) by
  Frobenius.
* Products use a tensor product with one carry for adding two indices.
  Sums use the direct sum. Restrict first to the span reachable from
  the initial vector and then to the span of the dual output tests.

For \(\rho_2\) alone, the 923 reachable vectors have between 28,193
and 33,547 ones among their \(2^{16}\) length-sixteen continuations.
This proves density above 43% on every dyadic prefix of length
at least 65,536.

For each complete mask the replay constructs a subspace \(U\) and
verifies four conditions by binary elimination. The start lies outside
\(U\). Both maps preserve \(U\). Both images together with \(U\)
individually span the whole space. The 128 output tests after seven
digits also span the whole dual.

| Substitution | Dimension | Dimension modulo \(U\) | Seven-digit test rank |
|---|---:|---:|---:|
| Paired even inputs only | 104 | 24 | 104 |
| All odd inputs and then paired section | 100 | 18 | 100 |

Both maps are invertible on the quotient. After any low-bit string
the state is therefore nonzero, and some seven-bit continuation gives
one. Applying this to all strings of length \(2h-3-7\) proves the
lower bound \(2^{332192792}\) in the actual finite mask.

## Degree after the weighted projection

In the [scalar projection](grid_scalar_double.md) put
\(M=2\cdot4^h,\ e=(M-2)/3,\ f=1+X+X^2,\ H=f^{(M+1)/3} C(X^3)\).
The requested bit is \([X^{e+Mn}]H\). For \(w=W(q), X=W(q^3)\),
write \(J=1+X^3,\ P_*=w^{17}(1+w^3)\). Then
\[
 \left(\frac{\Pi_e^M H}{H}\right)^8
 = J^{8-8M}\,\frac{\Pi_1^{8M,q} P_*}{P_*}.
\]
To see this, put \(U=X^{-e}H,\ A=w X^{-2/3}\). The scalar change of
variable gives \(U^8 J=A^{8M}(P_*/q)J^{-7}\).
For each power of two \(B\),
\(\Pi_0^{B,q}(J\,V(X))=J^B(\Pi_0^{B,X}V)(X)\).
At \(B=2\) use \(J=qX'/X,\ \Pi_0^2J=J^2\) and differentiate the
odd powers. Iteration proves the formula. In particular
\(\Pi_0^{8,q}J^{-7}=1\). Apply the formula with \(B=8M\) to
\(U^8\), using that \(P_*/q\) has only exponents divisible by eight.
Division by \(U^8\) proves the displayed identity.

The cyclic theta action permutes the \(M\) parts of \(P_*\) at
residues \(1\bmod8\) transitively. Their sum is \(P_*\), so the
normalized orbit has nonzero trace and is a normal basis by the
[cyclic trace argument](proth_eta_field.md). Adjoining \(X\) costs
degree three over \(K(w)\) by \((1+X)^3=1+w^3\), coprime to \(M\).
The orbit descends to \(K(X)\) because all ratios are Laurent series
in \(X\) and \(K(X,w)\cap K((X))=K(X)\) by \(w^3=Xf\).
Taking eighth roots preserves the degree as before.

For each prime \(p\equiv17\bmod24\) below \(24M\), its term in
\(P_*\) occurs by the [two-square identity](grid_run_theta.md).
These primes lie in distinct classes modulo \(8M\), and their
corresponding conjugates have distinct leading orders in \(X\)
at most \((p-17)/24<M\). These fit below \(e+Mn\). The
[explicit prime-count bound](grid_read_modular.md) gives more than
\(24M/(9\log(24M))>2^{332192776}\) such primes. These truncated
conjugates are linearly independent over constants.

## Checks

The replay compared six full substitutions with direct expansion of
the tree and independent cubic-product coefficients. The last two
count columns include only indices divisible by four. For the paired
case the original odd inputs must also be read.

| \(h\) | \(n\) | Original count | Paired case | Both steps | Bit |
|---:|---:|---:|---:|---:|---:|
| 6 | 1 | 405 | 438 | 431 | 1 |
| 7 | 3 | 1,215 | 4,502 | 4,526 | 0 |
| 8 | 2 | 3,645 | 12,808 | 12,863 | 1 |

It also checked the normalized projection against 512 direct
divisor-count parities at each of five smaller depths.
A single-thread run took 1.76 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_section_tower.py
~~~
