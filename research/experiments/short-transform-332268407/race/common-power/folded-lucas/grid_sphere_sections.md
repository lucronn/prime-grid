# Exact low moments at the full sphere depth

The [integer sphere tree](grid_sphere_tree.md) gives a short calculation
of the first **1,024** binomial moments starting at the first nonzero
one. A period theorem reduces depth **166,096,419 to 547**. At the
original depth these moments force **1,168,384 disjoint groups** with
odd representation parity. Each group contains a label with value
\(p s^2\), and their prime factors \(p\) are distinct. The sizes of
these factors and the two target parities in the
[Lucas family](grid_translate_family.md) remain unknown.
[Replay](grid_sphere_sections.py)

## The moment series

At depth \(m\), write \(e=2m+3\). From \((u,y,z)=(1,1,1)\), branch
at each step by
\[
 (u,y,z)\longmapsto (z,2su-y,2su+3y),\qquad s\in\{-1,1\}.
\]
Then \(4u^2+3y^2+z^2=2^e\) and all three coordinates are 1 modulo 4.
Use integer offsets \(U=(u-1)/4,\ Y=(y-1)/4,\ Z=(z-1)/4\).
The [ambiguity calculation](grid_sphere_moments.md) calls this last
offset \(C\). Here \(C\) is a formal variable. Work in characteristic
two. Each word contributes once to
\[
 S_m(x)=\sum_{\text{words}}(1+x)^Z.
\]
Negative exponents use the expansion at zero. The coefficient at
\(x^i\) is the parity of words where every set bit of \(i\) occurs
in \(Z\). Indeed \((1+x)^D=1+x^D\) for powers of two \(D\), so for
\(i<D\) one can use \(Z\bmod D\) and expand over its set bits.
The tree counts the signed representative \(z=1\bmod4\) of each
positive absolute value.

**Period theorem.** The order of \(S_m\) is exactly \(m\). For every
power of two \(P\), and every \(m\ge\lfloor P/2\rfloor\),
\[
 \frac{S_{m+P}}{x^{m+P}}=\frac{S_m}{x^m}\pmod{x^P}.
\]
Thus, for fixed precision, the depth can be replaced by its least
congruent value above or at the threshold. In particular every class
of \(z\bmod 2^h\) has even parity when \(2^{h-2}\le m\) and \(h\ge2\).
At full size this includes \(h=29\).

## Weighted transfer

Introduce two indeterminates \(A,C\) and use
\[
 N_m(x,A,C)=x^{-m}\sum_{\text{words}}
          (1+x^2 A)^U(1+x)^Y(1+x C)^{Z-Y}.
\]
At \(A=0,C=1\) this recovers \(S_m/x^m\). For \(b=(s+1)/2\) the
integer updates are
\[
 U'=Z,\qquad Y'=-1-Y-2U+(1+4U)b,\qquad Z'-Y'=1+4Y.
\]
Define
\[
 R=\frac{1+xA+x^3 C^4+x^5 AC^4}{1+x},\qquad
 A_+=R^{-2},\quad A_-=(1+x)^{-2}R^{-2},
 \qquad \Phi_\pm f=f(xR,A_\pm,xA/R).
\]
Substitution gives \(N_0=1,\ N_{m+1}=T_m N_m\) with
\[
 T_m f=(1+x C)R^m
       \left(\frac{\Phi_- f}{1+x}+
                      \frac{\Phi_+ f+\Phi_- f}{x}\right).
\]
The two arguments \(A_\pm\) agree modulo \(x^2\), so the bracket
is a series with constant \(f(0,1,0)\). This proves
\(N_m\in\mathbf F_2[A,C][[x]]\) with constant 1 and hence the
claimed order. Two identities used below are
\[
 T_m(x^i f)=x^i T_{m+i} f,\qquad T_{m+P}=R^P T_m.
\]

Every output of \(T_m\) belongs to
\(\mathcal V=(1+xC)\mathbf F_2[A,C^4][[x]]\).
For \(f=(1+x C)\sum_j x^j g_j(A,C^4)\) in this space, the bracket
through degree one equals
\[
 g_0(1,0)+x\left(g_0(1,0)+g_1(1,0)+
                         (\partial_A g_0)(1,0)\right).
\]
Indeed the factor \(1+xC\) becomes \(1+x^2 A\), \(A_\pm=1+O(x^2)\)
and \(A_++A_-=x^2+O(x^3)\). The two bracket coefficients are
scalars, independent of \(A,C\).

Consequently, any sequence \(B_{m+1}=T_m B_m\bmod x^P\) starting
in \(\mathcal V\) at \(m_0\ge1\) satisfies
\[
 B_m=\sum_{i=0}^{P-1}\alpha_i x^i N_{m+i}\pmod{x^P},
 \quad \alpha_i\in\mathbf F_2,
 \quad m\ge m_0+\lceil P/2\rceil .
\]
To see this, match two successive coefficients per step. If the
current unmatched part is \(x^i f\) with \(f\in\mathcal V\),
its next value divided by \(x^i\) is \(T_{m+i} f\).
Modulo \(x^2\) this is the common factor \((1+x C)R^{m+i}\)
times two scalar coefficients. The series \(N_{m+i+1}\) has the
same factor and bracket constant 1. Subtract its scalar multiple
and then a scalar multiple of \(xN_{m+i+2}\) to match both terms.
The residual divided by \(x^2\) is still in \(\mathcal V\).
Every matched term advances exactly by the first transfer identity,
so the scalars stay fixed.

## Doubling the period

The full \(N_m\) is constant modulo \(x\), and modulo \(x^2\) it is
periodic with period 2 from \(m=1\). For the latter, \(N_1=(1+xC)/(1+x)\).
For \(m\ge1\), if \(N_m=1+x(C+a_m(A))\bmod x^2\), the bracket formula
gives
\[
 a_{m+1}(A)=m(1+A)+1+a_m(1).
\]
Thus \(a_m(1)=m\bmod2\) and \(a_{m+1}(A)=1+mA\), also giving \(a_1=1\).

Assume the theorem for the full \(N_m\) with a power \(P\ge2\) from
\(m_0=P/2\). For \(m\ge m_0\) let
\[
 D_m=\frac{N_{m+P}+N_m}{x^P}\bmod x^P,\qquad H=(1+A)^P.
\]
Frobenius gives \((R^P+1)/x^P=H\bmod x^P\).
Since \(A_\pm+1=O(x^2)\), the transfer satisfies
\(T_m(H f)=0\bmod x^P\) even with its division by \(x\).
The two transfer identities give
\[
 D_{m+1}=T_m D_m+H N_{m+1}\pmod{x^P}.
\]
Hence \(B_m=D_m+H N_m\) is a homogeneous sequence of the kind just
analyzed. For \(m\ge P\), it is a fixed combination of the shifted
\(N_{m+i}\) and is therefore periodic with period \(P\) modulo \(x^P\).
So is \(D_m\). Adding the definitions of \(D_m,D_{m+P}\) gives
\(N_{m+2P}=N_m\bmod x^{2P}\), completing the induction.

## Computing the short instance

At precision \(P=1024\), the reduced depth is
\(512+((166096419-512)\bmod1024)=547\). A histogram modulo \(D=2048\)
suffices since \(547+1023<D\). The replay stores the parity of
\((U\bmod D/2,Z\bmod D)\). With \(F(t)=t+2t^2\), the norm gives
\[
 3F(Y)=4^m-1-4F(U)-F(Z)\pmod D.
\]
The map \(F\) permutes residues because \(F(a)-F(b)\) is \(a-b\)
times an odd number. Thus \(Y\) is recovered uniquely and the next
state is
\[
 (Z\bmod D/2,\ 3Y-2U+(1+4U)b\bmod D).
\]
At fixed \(Z\), varying \(U\) by \(\delta\) varies \(Y\) by a multiple
of \(4\delta\) in the 2-adics. For fixed \(b\) the last output thus
changes by \(2\delta\) times an odd unit. The two choices of \(b\)
cover opposite parities, giving a permutation. Replacing \(Z\)
by \(Z+D/2\) changes \(Y\) by \(D/2\), canceled in the output by
shifting \(U\) by \(D/4\). This lets the replay combine the two
parent halves before each permutation. The work is \(O(P^3)\)
with \(O(P^2)\) storage. The transition table stabilizes as soon
as \(4^m=0\bmod D\).

## What the 1,024 coefficients guarantee

Let \(m=166096419=8192h+3619\), where \(h\) has nine set bits.
Choose either of the following masks on \(Z\).

| Mask | Selected bits in addition to the nine high bits | Required moment block |
|---|---|---|
| \(8192h+4095\) | 0–11 | \(8192h+3584\) through \(8192h+4095\) |
| \(8192h+4607\) | 0–8 and 12 | \(8192h+4096\) through \(8192h+4607\) |

To obtain the parity for an exact bit assignment, sum the moments
of all its supersets within the mask. This inverts the binary subset
transform. For either mask, omitting any selected bit above bit 8
leaves an index below \(m\), with moment zero. Hence the assignment
parity depends only on the low nine bits. All required indices are
at most \(m+988\). The first mask gives 254 odd low residues, each
valid for all \(8\cdot512\) higher assignments. The second gives 243
odd low residues, including 125 outside the first set. Using only
those additional residues gives disjoint groups totaling
\[
 254\cdot8\cdot512+125\cdot2\cdot512=1,168,384.
\]

Each odd group contains a \(z\) with odd divisor-pair parity for
\(2^e-z^2=p s^2\), by the [divisor identity](grid_translate_family.md).
For uniqueness take two representations \(z_i^2+p s_i^2=2^e\)
with positive \(z_i,s_i\). These coordinates are odd, so
\[
 (z_1 s_2-z_2 s_1)(z_1 s_2+z_2 s_1)
   =2^e(s_2^2-s_1^2)
\]
is divisible by \(2^{e+3}\). One factor is 2 modulo 4 and both have
absolute value below \(2^{e+1}\). The other factor must vanish, forcing
equal pairs. Thus distinct groups require distinct \(p\).
The [moment ambiguity calculation](grid_sphere_moments.md) addresses
the much finer residue information needed to isolate the target labels.

## Replay

Literal word expansion checks 42 identities for the full three-variable
series. The script independently factors complements for 3,840 residue
comparisons at depths 0 through 14, then checks 1,154 periodicity
identities on finite histograms. It prints the 1,024-bit result and
the two disjoint low-residue bitsets. A low-priority run took about
2 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_sections.py
~~~
