# Reading all marked primes from two multiplicities per base

Take P to be the integer product of the 6,834,896 labels of the
[cross screen](grid_parallel_sqcross.md). Let A permute **all**
residues modulo P by multiplication by five, including zero. A single
root multiplicity in a small characteristic gives the position of
one prime if present. Two multiplicities per base give all positions.
Computing these multiplicities at scale remains open.

[One-thread replay](grid_parallel_sqmodes.py) · [Cycle determinant](grid_parallel_sqdet.md)

## Formula

Write \(D=\ell^s,\ K=D/\ell\). Mark a prime label p when
\(p-1=\ell^{a_p}q^{b_p}\) with \(a_p\ge s\).

| \(\ell\) | s | characteristic q | marked positions | \(b_p\) |
|---:|---:|---:|---|---:|
| 2 | 166,096,510 | 3 | \(r\le26198776\) | \(4r+2\) |
| 3 | 104,795,194 | 2 | \(r\ge26198798\) | \(4v+2\) |

The cross screen ensures that each prime divisor of P congruent to
one modulo D is itself a marked label with exponent one in P. The
two ranges cover the survivors. At each prime label five has order
\(p-1\) by the [fixed witness proof](grid_parallel_sqgenerate.md).

Let \(\eta\) be a primitive \(\ell\)-th root in characteristic q,
either \(-1\) or a root of \(X^2+X+1\) in the field of four elements.
For \(\chi(X)=\det(XI-A^K)\), put
\[
 u=\operatorname{mult}_{1}\chi,\qquad
 w=\operatorname{mult}_{\eta}\chi,\qquad T=w/K,\qquad C'=u-w .
\]
These are integer multiplicities, including inseparable repetitions.

* \(w=0\) exactly when there is no marked prime. Otherwise
  \(v_q(w)=\min_p b_p\). This gives the least marked r on the binary
  side and the largest marked r on the ternary side, since v decreases.
* \(K\mid w,\ C'=1\bmod12\), and the least nonnegative residue satisfies
  \[
       \boxed{\ T(C')^{-1}\bmod D=\sum_{p\ \mathrm{marked}}q^{b_p}\ } .
  \]
  Read every marked position from the base-q digits. The exponents
  are distinct and spaced by at least four. Their maximum is at most
  104,795,106 or 166,096,366, respectively. Even the geometric bound
  \(q^{b_{\max}}/(1-q^{-4})\) is smaller than D by factors exceeding
  \(2^{196}\) and \(2^{86}\), respectively.

The four integers \(T\bmod D,C'\bmod D\) over both choices require
83,048,241 bytes packed together. Just the extreme positions, with
an extra code for absence, fit in 27 and 28 bits. These figures
measure output sizes.

## Cancellation on a product with shared factors

A cycle of A of length \(d=\ell^\alpha q^\beta h\), \(\gcd(h,6)=1\),
splits into \(g=\gcd(K,d)\) cycles under \(A^K\). Each contributes
\(X^{d/g}-1\), with multiplicity \(q^\beta\) at one and the same
multiplicity at \(\eta\) precisely when \(\alpha\ge s\). Thus low
cycles contribute \(d/h\) to \(C'\) and zero to T. High cycles
contribute zero to \(C'\) and \(q^\beta\) to T.

Write \(P=C\prod p\) over marked primes. Group residues by additive
order \(e\prod_{p\in S}p\), where \(e\mid C\). Their cycle length d
is the lcm of \(\operatorname{ord}_e5\) and the \(p-1\) in S, with
order one at \(e=1\). In particular h depends only on e. Every prime
power in C has unit group order with \(\ell\)-part below D, so a
cycle is high exactly when S is nonempty. Counting residues gives
\[
 C'=\sum_{e\mid C}\frac{\varphi(e)}{h(e)},\qquad
 T=C'\sum_{S\ne\emptyset}
       \frac{\prod_{p\in S}(p-1)}{\ell^{\max_{p\in S}a_p}} .
\]
This works for all multiplicities of the composite factors. For
\(e>1\), each \(\varphi(e)/h(e)\) is divisible by twelve since all
prime divisors are one modulo twelve. Each nonsingleton term in the
second sum is divisible by D. This proves the digit formula.

Grouping subsets by their unique largest \(a_p\) gives the exact
integer identity
\[
             T/C'=\sum_p q^{b_p}\prod_{a_j<a_p}p_j .
\]
The least \(b_p\) occurs once, proving the valuation formula. A
separate check counts cycles of A with \(D\mid d\) modulo twelve.
Each marked singleton with \(e=1\) contributes one. Every other high
support has a marked prime p and a nontrivial coprime part m. The
cycle count is a multiple of twelve since
\(\operatorname{lcm}(p-1,\varphi(m))\) divides
\((p-1)\varphi(m)/12\).

## Cost of testing a cycle by a polynomial

T is also the multiplicity of any one irreducible factor of
\(\Phi_D\) in \(\det(XI-A)\) over \(\mathbf F_q\). A cycle contributes
\(q^\beta\) precisely when \(D\mid d\). Thus this version avoids
forming the powered permutation but requires a large-degree factor.

For a uniform cycle test let H be a \(t\times t\) Laurent polynomial
matrix over \(\mathbf F_q\) with all exponents in an interval of
width W. Require \(H(S_d)\) invertible for all \(d\mid D,\ d<D\),
and singular for \(d=D\), with \(S_d\) a cyclic shift. Then
\[
             tW\ge\operatorname{ord}_{D}(q)
             =\begin{cases}D/4&(\ell=2),\\2D/3&(\ell=3).\end{cases}
\]
Indeed \(\det H(X)\), after a monomial shift, is nonzero of degree at
most tW. Diagonalizing the shifts forces a primitive D-th root as a
zero. Its field degree follows by lifting the exponent at two or
three. The bound is attained by
\(X^{D/4}+X^{D/8}-1\) in characteristic three, a factor of
\(X^{D/2}+1\), and \(X^{2D/3}+X^{D/3}+1\) in characteristic two.
This constrains the exponent span and field dimension of that
uniform test. A sparse polynomial may have very large span.

## Checks

Direct walks on eleven small products matched the CRT cycle counts.
Seven of these also passed independent dense characteristic-polynomial
division before and after powering. For \(P=727597=97\cdot577\cdot13\)
and \(D=32\), \((u,w)=(182221,182208)\) gave \(3+9=12\). For
\(P=1263061=433\cdot2917,\ D=27\), \((15733,15732)\) gave \(4+16=20\).

At odd heights 7 through 33 the replay tested both bases on every
consecutive triple, using each half's lowest dominant exponent.
Among 141 products, 28 crossed the midpoint and 51 had shared
factors. All 282 tests agreed with FLINT primality. Twenty-five
were positive, including two with two primes. At height 33 the
binary output \(31768480098=3^{18}+3^{22}\) located r = 4 and 5.
The CRT implementation used factorizations of the reduced labels.
It supplies no efficient multiplicity algorithm for the target P.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqmodes.py
~~~
