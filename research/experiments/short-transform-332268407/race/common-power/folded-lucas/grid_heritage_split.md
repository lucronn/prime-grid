# A one-residue proof for quartics with arbitrary multipliers

For \(n=1+(2^h u)^4\) with \(h=27683000\), \(\gcd(u,6)=1\) and
\(n<2^{332192920}\), a certificate is a single residue z. Compute
\[
 D=2^{4h},\qquad (T,S)=\operatorname{divmod}(u^4,D).
\]
Require \(z^{2^{4h-1}}=-1\bmod n\). If \(6\nmid T\), accept.
Otherwise reject the certificate exactly when \(S,T>0\) and
\(S^2-4T\) is a nonnegative square. The verification uses
**110,731,999 modular squares** and at most one ordinary square test.
At a prime the producer \(z=3^{u^4}\bmod n\) always works.

The multiplier u can be a CRT output, a product \(kv\), or an
independent choice. Its factorization is unnecessary. With a fixed
upper bound \(u<2^{55365230}\), the same proof works across the
grid. Select the lower endpoint separately to achieve the target
digit count. The [replay](grid_heritage_split.py) used only reduced
candidates and interval calculations for the large parameters.

## The split check

More generally let \(C\mid n-1\) and suppose the order check below
forces at least one prime divisor of n to be 1 modulo C. If n is
composite the complement must be 1 modulo C as well. A split would
have the form
\[
 n=(1+aC)(1+bC),\qquad a,b\ge1,\qquad
 (n-1)/C=a+b+Cab.
\]
Set \((T,S)=\operatorname{divmod}((n-1)/C,C)\). For \(n<C^3\)
we have \(ab<C\) and \(a+b\le ab+1\le C\). Equality with C would
give \(ab=C-1\) and \(n=C^3+1\). Therefore \(a+b=S,\ ab=T\).
A pair of positive integers exists exactly when \(S,T>0\) and
\(S^2-4T\) is a nonnegative square. The square root automatically
has the parity of S.

Suppose in addition C is even, \((n-1)/C\) is odd and \(n=2\bmod3\).
Then \(a+b\) is odd so \(2\mid ab\). The two factors of n are 1
and 2 modulo three, in some order. Since \(3\nmid C\), \(3\mid ab\).
This proves the early test \(6\mid T\) for \(n<C^3\). It also
extends the range to \(n<6C^3\) with **one** discriminant. Now
\(ab<6C,\ a+b\le6C\), with equality to \(6C\) impossible by oddness.
The carry \(j=\lfloor(a+b)/C\rfloor\) lies in \([0,5]\), and
\(T=ab+j\), so \(j=T\bmod6\). Use sum \(S+jC\) and product \(T-j\).

In the pure power-of-two case the congruence forces order D modulo
every prime divisor. At a prime, \(n=5\bmod12\), so three is a
quadratic nonresidue. This proves existence of the stated certificate.
With \(C=D\), the strict upper limit \(6\cdot2^{12h}\) first exceeds
\(10^{100000000}\) at **h = 27,682,734**. This is the minimum for
that range bound. The first value with the simpler \(C^3\) bound
is 27,682,735. At \(h=27683000\), \(12h=332196000\).

## With a previously verified Mersenne prime

The [saved GIMPS table](../../ll-prefix/primes.html.gz) lists
\(P=2^{30402457}-1\) as M43, discovered on 15 December 2005 by
Curtis Cooper and Steven Boone. The replay checks that entry.
The following proof takes the published primality of P as input.
[GIMPS announcement](https://www.mersenne.org/primes/?press=M30402457)

Take \(P=2^s-1\) prime, \(n=1+(2^h P u)^4\), \(h\ge1\).
Choose \(1\le r\le4,\ 0\le e\le4h\) and put
\[
 D=2^eP^r,\qquad C=2^{\max(3,e)}P^r.
\]
The order of \(2^hPu\) is eight at every prime divisor of n, so
a prime 1 modulo D is 1 modulo C. Use \(n<C^3\), or the enlarged
range when the extra conditions hold. In particular \(D=P^4\)
works at \(s=30402457\) with any \(h\ge1\) for
\(n<2^{332192920}\), since \(12(s-1)>332192920\).

Produce \(z=g^{(n-1)/D}\bmod n\). If \(e>0\), choose a base with
Jacobi symbol \(-1\). Three works whenever \(3\nmid Pu\).
For \(e=0\), use a unit base. At a prime, a uniform unit in the
second case or a uniform nonsquare in the first gives the required
order with probability \(1-1/P\) by cyclicity. Retry a short order.
A fixed base can fail even at a prime. For the earlier pure-two
case take \(P=1,\ r=0,\ e=4h\), which has no P-order condition.

For \(r>0\) let \(w=z^{2^{\max(0,e-1)}}\), and let \(\sigma=-1\)
when \(e>0\), \(+1\) otherwise. Save \(A_i=w^{2^{is}}\) through
\(i=r\) and form
\[
 L_j=\prod_{j-i\ {\rm even}} A_i^{\binom ji},\qquad
 R_j=\prod_{j-i\ {\rm odd}} A_i^{\binom ji},\qquad 0\le i\le j.
\]
Check
\[
 L_r=\sigma R_r,\qquad R_r(L_{r-1}-\sigma R_{r-1})\ne0\bmod n.
\]
At a prime power \(q^a\parallel n\) where the inequality holds,
w must be a unit. Indeed \(L_r=R_r w^{P^r}\), and if \(q\mid w\)
then \(w^{P^r}-\sigma\) is a unit, forcing \(R_r=0\bmod q^a\).
Hence \(w^{P^r}=\sigma\) and \(w^{P^{r-1}}\ne\sigma\).
For positive sign the order is \(P^r\). For negative sign it is
\(2P^r\), since \(-1\) is the unique order-two unit at an odd
prime power. Thus z has order D on this component. Since
\(q\nmid D\), \(D\mid q-1\). The split check completes the proof.

The guard \(R_r\) in the inequality allows untrusted supplied
residues without a gcd. When \(r=4\), the comparisons use
\[
 (L_4,R_4)=(A_4 A_0 A_2^6,A_1^4 A_3^4),\qquad
 (L_3,R_3)=(A_3 A_1^3,A_0 A_2^3).
\]
The intermediate squares and fourth powers come from the same
chain, so these require at most nine additional products including
the guard.

## Producer and verifier costs

Let \(n<2^{332192920}\) and use base three for the producer. Read
the exponent in five-bit windows from the leading end. Initialize
with \(3^d\bmod n\) for the first digit d. Every further digit
takes five modular squares and multiplication by \(f=3^d<2^{50}\).
To reduce \(fx\) for \(0\le x<n\), shift x and n right by the
same amount until n has 64 bits or fewer, obtaining X and N.
If shifted, \(N\ge2^{63}\) and \(|fx/n-fX/N|<f/N<1\).
Otherwise the ratios agree. Thus \(q=\lfloor fX/N\rfloor\) differs
from the exact quotient by at most one. Form \(fx-qn\) with two
word multipliers and correct with at most one addition or subtraction
of n. A digit zero needs no word multiplications.

The table gives upper bounds, counting the long modular squares
separately from these linear reductions. It uses
\(P^r>2^{rs-1}\) for \(1\le r\le4\) at s = 30,402,457.
The mixed row requires \(h\ge4880901\).
For any h allowing \(r=4,\ e=4h\), the ordinary range is set
by \(12\log_2(2^hP)\). A smaller s and larger h can therefore
trade against one another near \(s+h=27682735\).

| Order D | Producer exponent bits | Producer squares | Short reductions | Verifier squares |
|---|---:|---:|---:|---:|
| \(2^{110732000}\) | 221,460,920 | 221,460,915 | 44,292,183 | 110,731,999 |
| \(P^4\) | 210,583,093 | 210,583,090 | 42,116,618 | 121,609,828 |
| \(2^{19523603}P^3\) | 221,461,947 | 221,461,945 | 44,292,389 | 110,730,973 |

In the mixed row \(3(e+3s)=332192922\) and \(P^9>2^{9s-1}\).
The pure-two verifier can also take \(e=110730974\) when
\(4h\ge e\), moving the remaining powers of two into production.
The counts still require about 332 million squares for one complete
attempt. The short independent check is useful after a witness exists.

## Fixed exclusions for sparse multipliers

For the pure family let \(u=kv,\ k=a2^L+b\), all positive,
\(3L\ge4h,\ 3\nmid akv\), u odd and \(n<D^3\). If
\[
 (6a^2b^2 2^{2L}+4ab^3 2^L+b^4)v^4<D,
\]
then
\[
 T=a^3 2^{3L-4h}(a2^L+4b)v^4\ne0\bmod3.
\]
The last inequality follows from \(a2^L+4b=k\bmod3\).
Consequently the split exclusion holds automatically. The replay
checked this equality on 1,366 smaller multipliers.

## Independent checks

The replay used FLINT to verify all reduced Mersenne inputs and
to check the primality decisions on 5,031 labels. It also checked
successful witnesses by direct powers and rejected them after
dropping each required prime from the order.

| Family | Labels | Primes certified | Labels in enlarged range |
|---|---:|---:|---:|
| Pure two | 1,114 | 194 | 17 |
| \(P^4\) | 1,132 | 87 | 0 |
| Mixed | 2,785 | 213 | 24 |

Two synthetic inputs test the split check separately. At
\(17\cdot97\) and \(17^3\) an order-16 witness passes the power
check, and the discriminant identifies the split. The second needs
carry one. The actual quartic \(10001=1+10^4\) passes the order-eight
test with z = 10, but lies outside the permitted size for \(C=8\).
The verifier rejects it.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_split.py
~~~
