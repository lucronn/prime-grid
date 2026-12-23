# Can smaller Mersenne primes supply the order witness for a new prime?

The [record-prime progression](construction_short.md) needs a witness of order \(P=2^{136279841}-1\) at a prime label. Even with every smaller Mersenne prime Q available, a finite field of size \(Q^m\) needs **extension degree at least 10,537** to have such an element. For \(Q=2^{82589933}-1\) the minimum is at least **43,214**. The obstruction persists when pooling arbitrarily many smaller-degree inputs by CRT. [Calculation](generation_chain_reuse.py) · [Record prime](https://www.mersenne.org/primes/?press=M136279841)

The order requirement concerns a particular shortcut. A nonidempotent y with \(y^{2^{136279841}}=y\) at a prime target N is a unit of order P. The ordinary procedure produces y by fresh modular powering modulo N. Here the proposal is to transfer it by a homomorphism from groups already available in a prime chain.

## A uniform degree bound

Write \(s=136279841\). For **every** \(2\le a<s\) put \(Q=2^a-1\) and \(d=\operatorname{ord}_P Q\). The arithmetic bound on d works for composite Q too. For Q prime, \(P\mid Q^r-1\) requires \(d\mid r\).

The lattice of pairs \((h,b)\) with \(ah=b\bmod s\) has determinant s. The centrally symmetric convex hexagon
\[
 \max(|h|,|b|,|h-b|)\le T,\qquad T=13480
\]
has area \(3T^2>4s\). Minkowski's theorem gives a nonzero lattice point. Its h cannot vanish since \(T<s\). Make h positive by changing both signs, then divide out the common gcd, which is coprime to s. Let t denote the resulting maximum.

For \(b_+=\max(b,0)\) and \(b_-=\max(-b,0)\), the polynomial
\[
 G(X)=2^{b_-}(1+X)^h-2^{b_+}
\]
vanishes at Q modulo P because \(2^s=1\bmod P\). So does \(\Phi_d(X)\) by exact order, since \(d\mid P-1\).

The polynomials have no common complex root. Otherwise some root of unity z has \((1+z)^h=2^b\). Conjugating and dividing gives \(z^h=1\). Since \(\gcd(h,b)=1\), a Bézout combination of \(1+z\) and 2 produces an h-th root of 2 inside \(\mathbf Q(\zeta_h)\). For \(h>1\) this contradicts Eisenstein's criterion for \(X^h-2\) and \(\varphi(h)<h\). For \(h=1\) we get \(z=1,\ b=1\), forcing \(a=1\bmod s\).

The absolute resultant is thus a positive multiple of P. At every primitive d-th root, \(|G(z)|\le 2^{b_-+h}+2^{b_+}\le2^{t+1}\), giving
\[
 2^{s-1}<P\le |\operatorname{Res}(\Phi_d,G)|
 \le 2^{(t+1)\varphi(d)}.
\]
In particular \(\varphi(d)\ge10110\).

## Restricting the possible degrees

Write \(d=2^\epsilon m\) with m odd. Since \(P=7\bmod8\), \(\epsilon\le1\) and \(\varphi(d)=\varphi(m)\). For \(m<851749\), the order of two modulo m divides \(s-1=160\cdot851749\), since \(m\mid P-1\). It is smaller than the prime 851749, hence divides 160. Thus it suffices to enumerate the odd divisors of \(2^{160}-1\) below 851749, each with its totient. The first meeting the uniform bound is 10537.

For each specific a, quadratic reciprocity gives the parity of d. In the Jacobi symbol \((M_a/M_s)\) with \(M_j=2^j-1\), interchanging two indices greater than one changes sign. Reducing the larger index modulo the smaller preserves the new symbol by \(M_s=M_{s\bmod a}\bmod M_a\). Stop at numerator \(M_1=1\). Euler's criterion and the single factor of two in \(P-1\) imply d is even precisely for negative sign. All three specific examples below have negative sign.

| a | h | b | Minimum \(\varphi(d)\) | First eligible m | Lower bound on d | Dense element, decimal GB above |
|---:|---:|---:|---:|---:|---:|---:|
| All | | | 10,110 | 10,537 | 10,537 | |
| 20,996,011 | 6,666 | 12,619 | 10,799 | 13,981 | 27,962 | 73.38 |
| 77,232,917 | 1,184 | 417 | 115,005 | 135,439 | 270,878 | 2,615.08 |
| 82,589,933 | 7,394 | −2,919 | 13,214 | 21,607 | 43,214 | 446.13 |

The storage column charges only \((a-1)d\) bits for a general field element. A compressed particular element can cost less.

## Which forms of reuse are ruled out?

For smaller Mersenne primes Q the group \(\mathrm{GL}_r(\mathbf F_Q)\) has order \(Q^{r(r-1)/2}\prod_{j=1}^r(Q^j-1)\), coprime to P whenever \(r<d\). The same holds over \(\mathbf Z/Q^k\) for any k, since the kernel of reduction is a Q-group. This covers ordinary units and the multiplicative groups of degree-r extensions. Multiplicative groups of extensions of \(\mathbf F_P\) also have order prime to P.

Any finite product of such groups, any subgroup and any homomorphic image still have order prime to P. Thus the required nonidentity P-order element cannot be obtained by homomorphic transfer. Even an arbitrary fixed function of all the states \(g_i^j\) cannot reproduce \(y^j\) for every j, since it would identify j and j plus the joint source period. This leaves open a new computation at a single exponent using the numerical values of earlier proofs. [Related archive period argument](../../cofactor/reuse/transfer/proof.md)

The replay checks all 139 pairs \(2\le a<s\) for \(s=5,7,13,17,19,31,61\) by direct modular order calculations. For the 17 cases with \(d\le1024\) it also computes the integer resultant and checks both divisibility and the size bound. The large calculation takes the proven record prime as input and operates on exponents and the 160-bit factorization.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u generation_chain_reuse.py
~~~
