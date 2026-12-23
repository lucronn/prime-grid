# What a PRP low word can exclude with missing factors

The projected power conditions below can admit **every 64-bit type-1 word and all nine possible type-3 reduction counts**. This can happen even after fixing the exact endpoint on the proposed prime complement and every known factor, and fixing the local signs and rotations of 3 at each missing prime. A sufficient condition is one missing prime \(f>2^{4096}\) with a small enough power index. In the [divisibility model](bulk.md), the probability of any exception to this sufficient index bound across the archive is below \(2^{-82}\).

This obstruction applies to methods using the specified projections. The exact power of the fixed base 3 on the missing part supplies additional information. The [replay](cosets.py) constructs an explicit example where the projected conditions admit both archived words from \(M_{404001473}\) on a different small modulus. Its true base-3 result differs.

## How many lifts remain?

Take prime \(p\ge5\), \(M=2^p-1=HQR\), where the three components are pairwise coprime. The proposed prime complement is \(Q\), the known part removed is \(H\), and the missing part removed is \(R>1\). Allow \(H=1\) and prime powers in \(R\). Put \(F=HQ,\ G=HR\). Grant the exact residue of \(A=3^{M-1}\bmod M\) modulo \(F\). On a prime \(Q\) this includes \(A\equiv3^{G-1}\bmod Q\).

For \(w\le p\), write \(W=2^w\). The two words are
\[
 a=A\bmod W,\qquad b=(9A\bmod M)\bmod W=(9a+c)\bmod W,\qquad
 c=\lfloor9A/M\rfloor\in\{0,\ldots,8\}.
\]
Thus for 64-bit words the second word adds the carry \(c\). The [December 17 record](proof.md) has \(c=4\). For an arbitrary low word and carry, the possible \(A\) occupy one residue class modulo \(FW\) in
\([cM/9,(c+1)M/9)\), since \(F\) is odd. There are at least
\[
                 L=\left\lfloor R/(9W)\right\rfloor
\]
such values. Without the carry there are at least \(\lfloor R/W\rfloor\). Already one missing factor of at least \(9W\) permits every consistent pair under these linear conditions.

## Preserving the power classes, signs and rotations

Put \(E=(M-1)/(2p)\). Every prime \(f\mid R\) has \(f-1=2pk_f\). The strongest local classes tested here require
\[
 A\bmod f\ \in\ 3^{M-1}(\mathbf F_f^\times)^{2p(M-1)},\qquad
 d_f=\gcd(2p(M-1),f-1)=2p\gcd(M-1,k_f).
\]
The index \(d_f\) can be much larger than the index \(2p\) of the ordinary \(2p\)-th power test.

These classes and the prescribed residue on \(F\) are equivalent to the existence of **one** unit \(z\bmod M\), \(z=1\bmod F\), with
\[
 B=3z^{2p},\qquad Y=B^E=3^E z^{M-1},\qquad
 A=Y^{2p}\pmod M .
\]
Indeed a local root for \(z^{2p(M-1)}=A/3^{M-1}\) lifts to every required power of \(f\) since \(f\nmid 2p(M-1)\). Combine the local roots and \(z=1\bmod F\) by CRT. The converse follows by powering.

At each hidden \(f\), \(B^{k_f}=3^{k_f}\) and \(Y^{k_f}=(3^E)^{k_f}\bmod f\). Thus the base and the intermediate value have their true [local signs and rotations](../transfer/phase.md). On \(F\), even the full \(B,Y,A\) are fixed. From \(Y\) onward, the type-1 and type-3 relationships use the same value of \(Y\), with
\[
                    9A=(3Y^p)^2\bmod M .
\]
The multiplier here is the actual constant 3. A constructed \(Y\) can differ from \(3^E\bmod R\). The type-3 relationship uses the displayed fixed multiplier and makes no assertion about \(B^{M+1}\) for the auxiliary base. An independent intermediate word, actual proof checkpoints or a calculation of the fixed-base power on \(R\) could impose further constraints.

## A sufficient condition for all pairs

More generally take any one prescribed multiplicative coset of index \(d_f\) at each \(f\mid R\). Put \(n=\operatorname{rad}(R)\), \(D=\prod_{f\mid n}d_f\), and use natural logarithms. All consistent pairs are possible under these conditions if
\[
 \boxed{\quad L\frac{\varphi(n)}{nD}>
 \sqrt n(1+\log n)\prod_{f\mid n}\left(1+\frac{1}{d_f\sqrt f}\right).\quad} \tag{1}
\]

To prove this, retain \(L\) consecutive lifts from the progression of step \(u=FW\), a unit modulo \(n\). The expected count from the zero Fourier coefficient is \(L\varphi(n)/(nD)\). For a nonzero frequency \(j\bmod n\), the unnormalized Fourier sum over the product of the prescribed cosets has absolute value at most
\[
 \sqrt n\,\prod_{f\mid\gcd(j,n)}\frac{\sqrt f}{d_f}.
\]
Indeed CRT factors the sum. For a local zero frequency the size is \((f-1)/d_f\). For a nonzero frequency, expand the coset indicator on units as an average of the \(d_f\) multiplicative characters trivial on its subgroup, each with a unit coefficient. The principal sum has magnitude 1. Each nonprincipal sum has magnitude \(\sqrt f\), as follows by squaring its magnitude and grouping pairs by their ratio. The inner additive sum is \(f-1\) at ratio 1 and \(-1\) elsewhere.

For \(j\ne0\) the progression Fourier sum divided by \(n\) is bounded by \(1/(2|uj|_n)\) by the geometric series, where \(|x|_n\) is the least absolute representative. Multiplication by \(u\) permutes nonzero frequencies and preserves their gcd with \(n\). Bound the local product by a sum over every \(d\mid\gcd(j,n)\) with weight \(\sqrt d/\prod_{f\mid d}d_f\). Positive and negative frequencies divisible by \(d\) give a harmonic sum at most \((1+\log n)/d\). Summing over \(d\mid n\) yields the right side of (1) as an error bound for every low word and carry.

## One large remaining prime

Fix all other components to their true values, leaving \(R=f^e\) with \(f>2^{4096}\) and \(2p<2^{32}\). If \(d_f\le 2^{-102}\sqrt f\), (1) holds at 64 bits. Indeed the left side is at least
\(f/(36\cdot2^{64}d_f)\ge 2^{38}\sqrt f/36\).
The right side is below \(2^{32}\sqrt f\), using \(f<2^p\). One such factor in the missing part therefore suffices even when there are many other factors.

For the following estimate only, assume as in [the GCD calculation](bulk.md) that a candidate \(f=2pk+1\) divides \(M\) with probability at most \(1/k\). The arithmetic bound (1) holds for fixed inputs. This probability model concerns divisibility after archive selection and requires no random-base assumption.

Write \(U=M-1,\ s=3/34,\ \rho=1/256,\ \alpha=s+\rho,\ t=\alpha/2-\rho>0\). For \(f>2^b\), \(k\ge K=2^{b-32}\). An exceptional index \(d_f>2^{-102}\sqrt f\) implies
\[
             2^{118}\gcd(U,k)/\sqrt k>1 .
\]
Bound the indicator by the \(\alpha\)-th power of the left side and multiply by \((k/K)^t\). Summing the modeled chances for one parent gives
\[
 2^{118\alpha}K^{-t}\sum_{k\ge1}\frac{\gcd(U,k)^\alpha}{k^{1+\rho}}
 \le 2^{118\alpha}K^{-t}(1+1/\rho)
        \prod_{\ell\ {\rm prime},\ \ell\mid U}(1-\ell^{s-1})^{-1}.
\]
For the inequality use \(\gcd(U,k)^\alpha\le\sum_{d\mid\gcd(U,k)}d^\alpha\) and sum multiples of \(d\). The [Euler product estimate](bulk.md) bounds the logarithm by 40.405584 for integers of at most \(2^{33}\) bits. At \(b=4096\) the union bound across 3,533 parents is below \(1.569\cdot10^{-25}\). This estimates how rarely the index can prevent the compatibility argument from applying to a large missing factor. It gives no estimate of the probability of discovering a prime.

## Independent controls

The replay enumerates all 256,999 lifts for \(p=29,\ Q=2089,\ R=233\cdot1103\). Direct powers from admissible bases and the local classes yield the same 38 endpoints, occupying just 27 of 72 possible three-bit word/carry pairs. Here (1) fails. For three positive cases the replay constructs explicit witnesses by walking \(z\), verifying both local powers and the relationships from \(Y\) onward.

| Exponent | Hidden primes | Word bits | Pairs covered | Left/right ratio in (1) |
|---:|---:|---:|---:|---:|
| 59 | 1 | 4 | 144 / 144 | 1.768 |
| 79 | 2 | 6 | 576 / 576 | 1.038 |
| 113 | 4 | 4 | 144 / 144 | 1.817 |

For \(p=281,\ Q=80929\), the other factor \(f\) is a 265-bit prime with \(d_f=1686\). The replay checks both primes with FLINT. Using the two words from \(M_{404001473}\) as synthetic targets, the first projected match occurs at zero-based offset 1,720 in the progression. It reconstructs \(z\) by exponent inversion in the subgroup of order \((f-1)/1686\). The small controls choose the complement for convenient arithmetic. The inequalities hold regardless of the relative sizes of the coprime components.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cosets.py
~~~
