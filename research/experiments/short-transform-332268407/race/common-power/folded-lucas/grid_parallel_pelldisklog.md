# Normalizing the shifted disk by its odd squares

The [disk](grid_parallel_pelldisk.md) has a scalar recurrence using one
[Lambert strip](grid_parallel_pelldisklambert.md) at each level. Its
last 163,999,236 zero sections can be replaced by reading selected
coefficients directly at level **166,096,417**. The normalized series
at that level still has degree \(2^{166096417}\) over the odd-square
coordinate. An explicit full field basis or a dense series remains
infeasible. The cutoff gives no measured speedup for finding a prime.

## Compressing the marks

Use binary coefficients throughout. Denote the disk parameters by
\[
 m=332192808,\quad q=330095656,\quad d=m-q=2097152,\quad
 B=2^m,\quad K=1+2^q Z,\qquad N=K+Bj,
\]
where \(Z\) is the existing [CRT shift](grid_parallel_pelldisk.py)
and \(j=1+15\ell,\ 0\le\ell<71582789\).
All labels are 17 modulo 240 and hence odd nonsquares.

Write \(p_N\) for the parity of positive representations
\(N=x^2+y^2\) with x odd. For any odd nonsquare \(N=1\bmod 8\)
this also equals the parity of positive representations
\(N=x^2+2y^2\) and of \(\tau(N)/2\), where \(\tau\) counts divisors.
Indeed the [ideal counts](grid_circle_sections.md#reading-the-three-norms)
in both fields equal twice the corresponding positive count. An inert
prime to odd exponent forces a zero ideal count. Otherwise the ideal
count is the product of \(e+1\) over the split primes to exponents e.
Half the product is odd precisely when a single prime occurs to odd
exponent, that exponent is 1 modulo 4 and the prime splits. In the
unique-odd-exponent case the prime must be 1 modulo 8 and splits in
both fields. This proves the parity identity. A composite such as
\(5537=7^2\cdot113\) can therefore carry a mark.

Set
\[
 t=\Delta(z)=\sum_{a>0,\ a\ \mathrm{odd}}z^{a^2}=z\psi(z)^8,\qquad
 \psi(z)=\sum_{i\ge0}z^{i(i+1)/2},\qquad
 A(t)=\sum_{r\ge0}t^{4^r}.
\]
Then \(A^4+A=t\) and \(A(\Delta)=\sum_{a>0}z^{a^2}\).
In \(x^2+2y^2=N\) the second coordinate is even. Substitution and
Frobenius immediately give
\[
 p_N=[z^N]\,t A(t)^8
      =[z^{(N-1)/8}]A(\Delta(z))\psi(z).                       \tag{1}
\]

There is also a divisor check in the earlier
[theta coordinate](grid_parallel_pelldisketa.md#from-products-to-the-sparse-coordinate).
Write \(u=\lambda(z)=\sum_{a>0}(z^{a^2}+z^{5a^2})\) and
\(A_1=\prod_{n>0,\ n\equiv\pm1\bmod5}(1+z^n)\).
The product identity \(A_1^5=\prod_{n>0}(1+z^n)^2/(1+u)\) gives
\[
 z A_1'/A_1=(u+u^4)/(1+u)=u(1+u+u^2).
\]
For odd \(N\equiv2,3\bmod5\), exactly one divisor in each complementary
pair is \(\pm1\bmod5\). This yields the same mark on all disk labels.

For a single section giving the whole progression, put
\(\Psi(\Delta(z))=\psi(z)\) and
\(\Lambda_{b,c}F=\sum_{i\ge0}([t^{bi+c}]F)t^i\).
Since \(z\Delta'/\Delta=1\), residue substitution in (1) gives
\(p_N=[t^{(N-1)/8}]A\Psi^N\). Hence
\[
 W=\Lambda_{B/8,(K-1)/8}(A\Psi^K),\qquad
 p_{K+Bj}=[z^j]W(\Delta(z)).
\]
Indeed \(\Psi^{Bj}=(\Psi^{8j})^{B/8}\), and the last substitution
absorbs \(\Psi^{8j}\) at coefficient j. This section still has an
exponential stride.

## Zero sections and normalization

Define
\[
 P_h=\Lambda_{2^h,0}\Psi,\quad U_h=\Lambda_{2^h,0}(A\Psi),
 \quad R_h=U_h/P_h,\quad D_h=R_h+A,\quad H_h=tP_h'/P_h .
\]
A zero section commutes with composition by \(\Delta\).
For \(i=2^a b\) with b odd, every exponent of \(\Delta^i\)
is \(2^a\) times an odd integer. Retaining the powers with
\(a\ge h\) and dividing the exponents by \(2^h\) thus gives the
claimed composition, with the constant preserved separately.

A triangular number \(i(i+1)/2\) is divisible by \(2^h\) precisely
when \(i\) or \(i+1\) is divisible by \(2^{h+1}\). Consequently
\[
 P_h(\Delta)=\sum_{a\in\mathbb Z}z^{2^{h+1}a^2+a},\qquad
 H_h(\Delta)=\sum_{r>0,\ r\equiv\pm(2^{h+1}-1)\bmod 2^{h+2}}
                  \frac{z^r}{1+z^r}.
\]
The second equality follows by the Jacobi triple product and the
unit logarithmic Jacobian. In particular \(H_0=w=A+A^2\), since
the parity of the number of odd divisors detects a square odd part.
Thus \(w^2+w=t\).

Use \((\Lambda_{2,0}f)^2=f+tf'\) on numerator and denominator.
This gives \(R_{h+1}^2=R_h+tR_h'/(1+H_h)\). Since \(A'=1\),
\[
 \boxed{\quad D_0=D_1=0,\qquad
 D_{h+1}^2=D_h+\frac{tD_h'+w(H_h+w)}{1+H_h}.\quad}            \tag{2}
\]
The same recurrence works directly in z by replacing \(t\partial_t\)
with \(z\partial_z\). Each dense step halves the available precision.

## Exact cutoff on the fixed grid

For \(v=Z+2^d j,\ 0\le h\le q-3,\ n=2^{q-3-h}v\), (1) gives
\(p_N=[z^n]U_h(\Delta)\). The first positive exponent in
\(P_h(\Delta)\) is \(2^{h+1}-1\), so below it
\[
 p_N=[z^n]D_h(\Delta)+[n\text{ is a square}].                  \tag{3}
\]
Choose \(h=(m+26)/2=166096417\). From \(v<2^{d+30}\) we have
\(n<2^{h+1}\). It is even, so the strict gap in (3) holds.

The [replay](grid_parallel_pelldisklog.py) regenerates Z and lifts
an inverse square root s starting at 1 modulo 8 via
\(s\gets s(3-Zs^2)/2\), checking each precision. If \(Zs^2=1+e\)
with \(2^a\mid e\), then the new error is \(e^2(e-3)/4\),
so precision \(2a-2\) suffices for the next step. The four square
roots of Z modulo \(2^d\) are the two signs of \(Zs\) modulo
\(2^{d-1}\), with either top bit. Indeed, for two odd roots their
sum and difference are even, one with valuation exactly one, so
the other is a multiple of \(2^{d-1}\).

The smallest nonnegative root has **2,097,149 bits**, while
\(\lfloor\sqrt{\max v}\rfloor\) has **1,048,591 bits**. Hence v
is an odd nonsquare on every label, and the square term in (3)
vanishes. The remaining indices n have up to **166,096,418 bits**.
Skipping \(q-3-h=163999236\) later sections by using (3) leaves
the cost of producing the selected coefficients of \(D_h\) open.

## Exact degree of the scalar

Let \(k=\overline{\mathbf F}_2\). For \(h\ge2\) the degrees over \(k(t)\)
are
\[
                \deg D_h=2^h,\qquad \deg R_h=2^{h+1}.
\]
Use the [cyclic odd-square tower](proth_eta_field.md#the-cyclic-tower)
through index \(h+2\), denoted by \(E_h\), of degree \(2^h\).
Set \(H=2^{h+1},\ M_0=4H\) for this proof. Let \(\Pi_b\) retain
z exponents congruent to b modulo \(M_0\), without renumbering.
By \(t=z\psi^8\) and the zero-section rule,
\[
      R_h^{M_0}=\frac{\Pi_1(tA^8)}{\Pi_1 t}.                   \tag{4}
\]
Indeed the numerator is \(zU_h(\Delta)^{M_0}\) and the denominator
is \(zP_h(\Delta)^{M_0}\).

For odd b, the projection \(\Pi_{b^2}t\) is the theta series with
root index b modulo \(2H\), up to sign. All other projections of
t vanish. Every nonzero-residue projection of
\(A^8=\sum_{r\ge0}t^{8\cdot4^r}\) is a finite sum of powers of
lower projections of t. Its zero projection follows by subtraction
from \(A^8\). Thus (4) belongs to \(E_h(A)\).

The extension \(k(A)/k(t)\) has degree four because \(t=A^4+A\)
is a polynomial of degree four in A. Its Galois group translates
A by \(c\in\mathbf F_4\). Its intersection with \(E_h\) is exactly
\(k(w)\), since the first quadratic of the tower contains a root of
\(w^2+w=t\), and a cyclic group has no Klein-four quotient.
Hence \(F=E_h(A)\) is abelian of degree \(2^{h+1}\).
Also \(F=F^2\oplus t F^2\). Indeed \([F:F^2]=2\) by comparing
degrees over \(k(t^2)\), and t has odd order in \(k((t))\).
Every element of F that is a square in \(k((t))\) thus belongs to
\(F^2\), by even and odd support. Repeated extraction in (4)
gives \(R_h\in F\).

The extra involution fixing \(E_h\) translates A by one and hence
translates \(R_h\) by one by (4). Thus \(D_h\in E_h\). The unique
involution of \(E_h\) multiplies root indices by \(1+H\bmod 2H\).
It fixes \(k(w)\) for \(h\ge2\), so lift it to \(\sigma\) fixing A.
The three involutions of F are the extra involution, \(\sigma\)
and their product, by restriction to the cyclic tower and its
order-two kernel.

Every odd root multiplier b on \(E_h\) extends to F by some
translation \(A\mapsto A+c\). It sends (4) to
\[
             \frac{\Pi_{b^2}(tA^8)}{\Pi_{b^2}t}+c^8.          \tag{5}
\]
In fact all t projections are permuted by multiplying residues by
\(b^2\). The same holds for the nonzero projections of \(A^8\)
by their finite expressions. Only the zero projection acquires
the extra constant. Since F is abelian, we can test the action of
\(\sigma\) on any such conjugate.

Choose an odd \(H/2<b<H\) and odd u coprime to 17 with
\[
 n_0=17u^2\equiv b^2\bmod 4H,\qquad n_0<b^2-(H-b)^2.          \tag{6}
\]
By the norm count in (1), the numerator in (5) has a mark at
\(n_0\). The denominator has order \(b^2\), so (5) has order
at most \(n_0-b^2<-(H-b)^2\). Applying \(\sigma\) replaces b
by \(H-b\) up to sign, so the resulting order is at least
\(1-(H-b)^2\), even with an added constant. Both \(\sigma\)
and its product with the extra involution move \(R_h\). Also
\(\sigma\) moves \(D_h\) as it fixes A. Every nontrivial subgroup
of a finite 2-group contains an involution, proving the stated degrees.

### Witnesses for (6)

For \(2\le h\le22\) the replay lifts a root s of 17 modulo \(4H\)
and checks (6) with \(b=\min(\pm us\bmod2H)\) for \(u=1\) or 3.
For \(H\ge2^{24}\), take any odd root s of 17 modulo \(4H\).
Among the nine points \(34js\bmod2H,\ 0\le j\le8\), two have
circular distance at most \(2H/9\). Thus some \(1\le e\le8\)
gives a signed representative \(\delta\equiv34es\bmod 2H\)
with \(|\delta|\le2H/9\). Its square satisfies
\(\delta^2\equiv4\cdot17^3 e^2\bmod4H\). Since \(17^3 e^2<H\)
is a nonsquare, \(|\delta|\ge2\sqrt H\).

The progression \(s+a\delta\bmod2H\) through
\(a=\lfloor\sqrt H\rfloor\) covers the circle with gaps at most
one step, since \((\lfloor\sqrt H\rfloor+1)|\delta|>2H\).
It meets \([3H/4,5H/4]\). Take \(u=1+34ea\) at such an a and
\(b=\min(\pm us\bmod2H)\). Then \(b\ge3H/4,\ 17\nmid u\)
and \(17u^2\le17(1+272\sqrt H)^2<H^2/8\), proving (6).

## Replay

The divisor identity agreed through 262,144 coefficients. The
1,093 labels 17 modulo 240 below that limit matched independent
positive circle counts, giving 388 marks including all 355 FLINT
primes. The two shifted sections at \((B,K)=(16,1),(256,241)\)
matched 1,024 and 64 coefficients respectively. The recurrence
matched 65,534 coefficients across 15 levels. Among 53 eligible
in-gap comparisons, 12 needed the square correction in (3).
The large-grid replay checks the shift and index bounds only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklog.py
~~~
