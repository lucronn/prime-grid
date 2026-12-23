# One sign in the entire dyadic Jacobi table

For the [159-bit-base grid](grid_heritage_transform.md) a single sign
determines the correction to all **17,592,186,044,415** nonprincipal
entries of the two-character Jacobi table on squarefree labels. The sign
is the parity of the number of prime factors. With an odd number of
factors every entry agrees with the prime prediction. For sums with
three, five or any odd number of characters, the sign disappears too.

A proposed shortcut computes the predicted table and looks for a
negative or fractional count after Fourier inversion. This rejects
**zero labels**, even with repeated factors and arbitrarily many
characters. At the target size all predicted counts for two or more
characters are positive integers. The exception for character sums is the
all-principal entry itself. Knowing the actual principal count for a
pair would settle primality.

[Reduced checks](grid_heritage_phase.py) · [Dyadic reciprocity](grid_heritage_frobenius.md) · [Order-2p precedent](grid_census_jacobisum.md)

## The formula

Take \(m=2^r,\ r\ge2,\ D=m/2,\ 8\mid B,\ B>0,\ N=1+B^D\).
On the grid \(r=22\) and \(B=Wt^2\). Let \(\zeta\) have order m.
Every \(q\mid N\) prime has B of order m. Define a character by
\[
       \chi_q(x)=\zeta^i\quad\text{when}\quad
       x^{(q-1)/m}=B^i\bmod q .
\]
Use zero at zero for every power of the character, including the
principal power. For squarefree N let \(\chi\) be the product under
the Chinese remainder theorem and \(s=(-1)^{\omega(N)}=\mu(N)\).
For repeated primes we also use an auxiliary ring
\(\prod_{q^e\parallel N}\mathbf F_q^e\), with e separate field
coordinates for q. Multiply the characters on the coordinates and
take \(s=(-1)^{\Omega(N)}\) counting multiplicity. All results below
about that ring concern this formal product. It coincides with
\(\mathbf Z/N\) for squarefree N.

For k characters with exponents \(a=(a_1,\ldots,a_k)\) modulo m
and at least one nonzero exponent, write
\[
 \pi_j=1-B\zeta^{-j},\quad u_j(b)=[-b j^{-1}]_m,\quad
 H_j=\sum_i u_j(a_i),\qquad j\ {\rm odd},\ 1\le j<m .
\]
Brackets take least nonnegative residues. Then the complete sum is
\[
 \boxed{\displaystyle
 J(a)=\sum_{\sum x_i=1}\prod_i\chi^{a_i}(x_i)
   =s^{k-1}\prod_{j\ {\rm odd}}\pi_j^{\lfloor(H_j-1)/m\rfloor}.}
\]
Thus any number of such predictions, combined by any function,
still agrees with the actual sums at squarefree odd-factor composites
when using the prime sign \(s=-1\). One actual pair
\(J(1,-1)=s\) already supplies all the extra information on squarefree
labels. Computing this sign efficiently remains open here.

For example \(8^8+1=97\cdot257\cdot673\). All 255 nonprincipal
entries at \(m=16\) pass. The pair count of units summing to one is
16,254,975 versus 16,777,215 predicted at a prime. In each of the 256
phase bins the prediction exceeds the true count by exactly 2,040.

## The root-of-unity ambiguity

At each q let \(g_q(a)=\sum_{x\ne0}\chi_q^a(x)\exp(2\pi i x/q)\)
and \(G_a=\prod_{q^e\parallel N}(-g_q(a))^e\), so \(G_0=1\).
For \(a,b\) modulo m form
\[
 P(a,b)=\prod_{j\ {\rm odd}}\pi_j^{
    (u_j(a)+u_j(b)-u_j(a+b))/m},\qquad
 C(a,b)=\frac{G_aG_b}{G_{a+b}P(a,b)} .
\]
The carries in P make C a symmetric multiplicative cocycle, meaning
\(C(a,b)C(a+b,c)=C(a,b+c)C(b,c)\).
It is one with a zero argument. Also \(\chi(-1)=1\) because
\(\sum e(q-1)/m=(N-1)/m\bmod2\), which is even. Thus for \(a\ne0\)
both \(G_aG_{-a}\) and \(P(a,-a)\) are N, and \(C(a,-a)=1\).

For \(a,b,a+b\ne0\), grouping the Gauss product by the sum of its
two indices gives \(G_aG_b/G_{a+b}=sJ(a,b)\). Under the reduction
\(\zeta\mapsto B^{j^{-1}}\bmod q\), the local Jacobi sum vanishes
whenever the exponent of \(\pi_j\) in P is one. In fact the two
positive exponents of x and \(1-x\) after reduction sum to less
than \(q-1\), and summation kills each monomial. The prime ideals
for distinct j above q are distinct. For each j these divisibilities
with multiplicities e account for the entire ideal of \(\pi_j\),
whose norm is N. Hence C is integral. Every conjugate has magnitude
one, since the local sums have magnitude \(\sqrt q\) and P takes
one factor in each complex conjugate pair. By Kronecker's theorem
\(C(a,b)\) is an mth root of unity in \(\mathbf Q(\zeta)\).
Galois conjugation gives
\(C(va,vb)=C(a,b)^v\) for odd v.

### Two small character values

We need \(\chi(4)=1\), and for \(r\ge3\) we need
\[
  \chi(3)=
  \begin{cases}
   1 & 3\mid B,\\
   (-\epsilon\zeta^{-1})^c & B\equiv\epsilon=\pm1\bmod3,
  \end{cases}\qquad c=(3^{m/4}-1)/m .
\]
These are the [aggregate power symbols](grid_heritage_frobenius.md#the-two-frobenius-orbits-over-three).
Here the rational-seed calculation works for all \(r\ge3\), including
odd r. To see this, at two expand
\(\log(1-B\zeta^{-1})=-\sum_{n\ge1}(B^n/(4n))4\zeta^{-n}\).
If \(v_2(n)\le r-3\), the automorphism with exponent
\(1+2^{r-1-v_2(n)}\) inverts \(\exp(4\zeta^{-n})\) and fixes the
rational seed. Equivariance forces this term's Hilbert symbol to
have order at most two, killed by its even coefficient. For
\(v_2(n)\ge r-2\) the coefficient valuation is at least
\(3\cdot2^{r-2}-r\ge r\). This proves the dyadic contribution is
trivial. The two orbits at three give the displayed tame factor.
For \(r=2\) the single required identity is \(\chi(4)=(2/N)=1\).

### Fixing the phase by induction

Counting solutions of \(4x(1-x)=y\) at each q gives
\(J(1,1)=\chi(4)^{-1}J(1,D)=J(1,D)\).
The same factors occur in both P values, so
\(C(1,1)=C(1,D)\). The latter is a sign. Indeed the quadratic
character at \(1-x\) reduces to one modulo two away from \(x=1\).
Thus each local \(J_q(1,D)\equiv-1\bmod2\) while \(P\equiv1\bmod2\).
Only \(\pm1\) among the mth roots reduce to one in
\(\mathbf Z[\zeta]/2=\mathbf F_2[X]/(X^D+1)\).

For \(r=2\) the same local sum is \(-1\bmod(1-i)^3\). Its
difference from \(-1\) is minus twice the sum of \((q-1)/2\)
quartic character values indexed by nonsquares \(1-x\). That count
is even and each value reduces to one modulo \(1-i\). As \(8\mid B\)
this fixes \(C(1,D)=1\). Symmetry and conjugation settle all pairs
at \(m=4\).

For \(r\ge3\), replacing B by \(B^2\) and m by \(m/2\) squares
the character. Pairing indices \(j,j+D\) combines the factors into
\(1-B^2\zeta^{-2j}\). Induction gives \(C(2a,2b)=1\).
Set \(f(0)=f(1)=1,\ f(a+1)=f(a)/C(a,1)\) on the integers.
The cocycle identity gives \(C(a,b)=f(a)f(b)/f(a+b)\).
Hence \(f(2n)=f(2)^n,\ f(2)=\pm1\), so \(f(m)=1\) and f is
periodic modulo m. Galois conjugation implies
\[
                 f(vn)=f(v)^n f(n)^v\qquad(v\text{ odd}).
\]
Indeed both sides have the same coboundary and agree at \(n=1\).
Taking \(n=2\) gives \(f(v)^2=1\). On the odd residues f is thus
multiplicative, with \(f(-1)=1\) by \(C(1,-1)=1\).

It remains to show \(f(3)=1\), since \(-1,3\) generate the odd
residues. Modulo a prime above three, Frobenius on the Gauss sums
gives \(G_1^3/G_3=\chi(3)^{-3}\). The denominator is a unit since
\(3\nmid N\). We show
\[
                    P(1,1)P(2,1)=\chi(3)^{-3}\pmod3 .
\]
If \(3\mid B\) both sides are one. Otherwise put \(L=m/4\),
\(k_i=[3^i]_m,\ j_i=k_i^{-1}\bmod m\) for \(0\le i<L\).
The exponent at j in this product is
\(d(k)=2-\lfloor3k/m\rfloor,\ k=[j^{-1}]_m\).
Opposite exponents sum to two. In characteristic three
\(\prod_i\pi_{-j_i}\) is a nonzero Frobenius-fixed value and its
square is one. Using
\(\pi_j/\pi_{-j}=-\epsilon\zeta^{-j}\) leaves just
\((-\epsilon\zeta^{-1})^S\), where \(S=\sum_i3^{-i}d(k_i)\)
is computed modulo m. Taking \(k_L=1\) gives
\[
 mS=2m\sum_i3^{-i}+\sum_i3^{-i}(k_{i+1}-3k_i)
   =3(m-1)(1-3^{-L}) .
\]
This equality uses rational lifts of \(3^{-i}\), with odd
denominators. Thus \(S=-3c\bmod m\). The claimed congruence follows.
Reduction at three preserves every mth root of unity, forcing
\(C(1,1)C(2,1)=1\), hence \(f(3)=1\). Now f is one on all odds,
so \(C(1,D)=f(D)=f(2)^{D/2}=1\). This proves \(C=1\) everywhere.

## Higher sums and balanced Gauss products

Telescope the pairs to obtain
\(\prod_iG_{a_i}/G_{\sum a_i}=\prod_j\pi_j^{\lfloor H_j/m\rfloor}\).
At a field coordinate where the total character is nonprincipal,
grouping by the sum of indices gives the Jacobi sum as the local
Gauss ratio. With principal total and some nonprincipal input,
the additive Fourier expansion gives minus the product of the
Gauss sums divided by q. Globally this case divides the normalized
ratio by N, decrementing each carry. These two cases give the
boxed formula.

On squarefree N write \(\tau_N(a)=\sum_x\chi^a(x)e^{2\pi i x/N}\).
For any integer weights \(w_a\) with \(\sum a w_a=0\bmod m\),
\[
 \prod_a\tau_N(a)^{w_a}
   =s^{\sum w_a}\prod_{j\ {\rm odd}}
               \pi_j^{\sum_a w_a u_j(a)/m}.
\]
The phase from changing the local additive characters under CRT
cancels by balance. Nonnegative weights give the result by telescoping.
For signed weights multiply by enough mth powers first. In particular
every mth Gauss power loses the sign.

## Why all the prime-predicted counts pass

Let \(U_k\) be the count with all exponents zero, \(U_k^*\) the
prime prediction. By additive orthogonality
\[
  NU_k=\prod_{q^e\parallel N}((q-1)^k-(-1)^k)^e,\qquad
  NU_k^*=(N-1)^k-(-1)^k .
\]
Let \(A_b\) count the tuples in phase bin \(b\in(\mathbf Z/m)^k\).
Only the principal Fourier entry changes independently. Hence the
prime-predicted count is
\[
       A_b^*=\rho A_b+(U_k^*-\rho U_k)/m^k,\qquad
       \rho=(-s)^{k-1}.
\]
The offset is even. Each \(q-1\) is divisible by m and
\(\sum e(q-1)/m\) is even. Modulo \(2m^k\) every term with two
or more factors \((q-1)^k\) vanishes and the linear terms also
sum to zero since \(z^k=z\bmod2\). Therefore
\(NU_k=s^{k+1}\bmod 2m^k\). Likewise
\(NU_k^*=(-1)^{k+1}\bmod2m^k\), giving the claim.

At prize size \(N-2>m^2\sqrt N\). Every nonprincipal prediction
has magnitude at most \(N^{(k-1)/2}\) by the Gauss formulas.
Since \(U_2^*=N-2\) and
\(U_{k+1}^*=(N-1)U_k^*+(-1)^k\ge(N-2)U_k^*\), the principal term
strictly exceeds the sum of all other magnitudes for every \(k\ge2\).
Fourier inversion thus gives positive counts throughout.
For the actual residue ring the true principal pair count is
\(\prod q^{e-1}(q-2)\), strictly below \(N-2\) at a composite.
For instance a proper prime divisor q gives an excluded residue
\(x=q\) besides zero and one.

## Checks

The replay uses 14 labels, four prime, six squarefree composite and
four with repeated factors. It counts local field tuples directly
and convolves their phase bins, then compares the complete Fourier
values as integer polynomials modulo \(X^D+1\). All 2,443 sums
agreed with the sign formula. On squarefree composites 1,225 sums
matched the prime prediction. The auxiliary products at repeated
factors added 348 matches. All 2,464 predicted bin counts in the
sample were nonnegative integers of the same parity as the reference.
Independent complete Gauss sums modulo a separate split prime gave
186 product checks. The two-carry identity over \(\mathbf F_3\)
passed all 24 polynomial reductions from r of 3 to 10.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_phase.py
~~~
