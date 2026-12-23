# Cubic order certificates on Mersenne labels

Two short cubic congruences certify **131,071 and 524,287** using
the order already supplied by \(M=2^p-1\). On the known prime at
\(p=607\), a cyclic cubic reduces the exponent width of witness
generation from 1,203 to 602 bits. Its two-base chain still uses
**1,049 cubic products**, and the order conditions leave admissible
integers below the square root. [Arithmetic replay](grid_census_cubicorder.py)

For the [archived exponent range](grid_census.md), norm-one cubic
orders supported on prime powers at most \(2^{30}\) divide **3**.
Even pooling arbitrary multiplicative orders in field extensions
of degrees one through four, every prime-power component at most
\(2^{33}\), their least common multiple is below \(M^{1/3}\)
at every prime label. This extends the
[degree-two bounds](principal_lucas_orders.md#a-stronger-bound-for-the-mersenne-candidates).
The size condition in the [quadratic split test](proth_eta_linear_norm.md)
requires more than the cube root. A proof using different information
would need its own analysis.

## A cubic supplied witness

Let p and \(\ell\) be primes, p odd. Supply \(a,b\) and verify
\[
 F=X^3-aX^2+bX-1,\qquad X^\ell=1\bmod(M,F),
 \qquad \gcd(b-a,M)=1.
\]
At each prime \(r\mid M\), the cubic over \(\mathbf F_r\) has
an irreducible factor of degree one or three. A root of this factor
differs from 1 since \(F(1)=b-a\) is a unit. Its order is exactly
\(\ell\), forcing \(r^3=1\bmod\ell\). Also \(r=1\bmod 2p\),
since 2 has order p modulo r. A composite M would need such an r
between 2 and \(\lfloor\sqrt M\rfloor\).

| p | \(\ell\) | a | b | All integers in that interval with \(r^3=1\bmod\ell\) |
|---:|---:|---:|---:|---|
| 17 | 307 | 81,741 | 118,233 | 17, 289, 308, 324 |
| 19 | 571 | 464,166 | 357,118 | 109, 461, 572, 680 |

Neither row includes an integer congruent to 1 modulo \(2p\).
These checks prove the two small primes directly. At \(p=607\)
the replay verifies an order of 3,643, but \(1+2p\ell=4422603\)
already satisfies both congruences below \(\sqrt M\).

## Generating the cubic without a long Frobenius power

Work in the ring defined modulo M by
\[
 T^3-tT^2-(t+3)T-1=0,\qquad
 Z=-1/(T+1)=T^2-(t+1)T-2.
\]
The substitution \(T\mapsto Z\) cycles the three roots. In fact it
preserves the defining relation on clearing the unit denominator,
its second iterate is \(-1-1/T\) and its third is T. Both T and Z
have norm one. When M is prime and the cubic irreducible, one of
the two nonidentity substitutions gives Frobenius. Try the displayed
orientation and check the final congruence directly.

Write \(D=M^2+M+1\) and choose integers \(c,d\) with
\(c^2-cd+d^2=\ell\) and \(c+dM=0\bmod\ell\). For a primitive
cube root of unity \(\omega\), form
\[
 u+v\omega=\frac{M-\omega}{c+d\omega},\qquad
 u=\frac{M(c-d)-d}{\ell},\quad v=\frac{-Md-c}{\ell}.
\]
The divisibility of the second numerator follows by hypothesis.
The first follows from \(M^2+M+1=0\bmod\ell\), also checked in the
replay. Then
\[
 u^2-uv+v^2=D/\ell,\qquad u+vM=-dD/\ell .
\]
Thus when \(Z=T^M\), computing \(y=T^u Z^v\) by simultaneous binary
powering projects to the subgroup of order \(\ell\). The exponent
components have magnitude at most \(2\sqrt{D/(3\ell)}\).
Take \(a=\operatorname{Tr}(y)\) and
\(b=(a^2-\operatorname{Tr}(y^2))/2\). The trace of
\(h_0+h_1T+h_2T^2\) is \(3h_0+th_1+(t^2+2t+6)h_2\).
The two traces give the characteristic polynomial F since y has
norm one. The identity \(y=1\) fails the check.

| p | \(\ell\) | t | c | d | Bits of \(D/\ell\) | Largest component bits | Joint cubic products |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 17 | 307 | 0 | −17 | −18 | 26 | 13 | 23 |
| 19 | 571 | 1 | −21 | −26 | 29 | 15 | 26 |
| 607 | 3,643 | 1 | −26 | −69 | 1,203 | 602 | 1,049 |

Products count the table entry \(TZ\), squares and multiplies in
the two-base chain. Trace extraction and verification cost extra.
FLINT independently evaluated \(T^M\), the full exponent \(u+vM\)
and the final congruences, and verified primality of each control.

## Can free Frobenius collapse the rest of the chain?

Assume M prime. Allow independent uniform seeds in the cyclic
norm-one subgroup of \(\mathbf F_{M^3}^\times\), of order D. Use
inversion, Frobenius and copies freely, up to k binary group
multiplications and B adaptive equalities. The only constant is the
identity. For a prescribed prime order \(\ell\mid D\), success
probability is at most
\[
                 (4B+\ell)\,4^k/D .
\]

Follow the path giving equality exactly for formally equal vectors.
Each coefficient of the exponent vector is in
\(\mathbf Z[\omega]\), evaluated with \(\omega=M\bmod D\).
Each has complex absolute value at most \(2^k\), since Frobenius
rotates and products add. For a nonzero coefficient \(a+b\omega\),
\[
 \gcd(a+bM,D)\mid a^2-ab+b^2
\]
by multiplication by \(a+bM^2\) modulo D. Holding the other seeds
fixed, a false formal equality can therefore occur with probability
at most \(4\cdot4^k/D\), using the coefficient difference. The union
bound covers departures from the formal path. At its end a nonzero
vector hits the \(\ell\)-element subgroup with probability at most
\(\ell 4^k/D\). The zero vector yields the identity.

At \(B\le2^{78}\) and \(\ell\le2^{33}\), a 50% chance needs
**at least \(p-40\) products**. This uses \(M>(3/4)2^p\).
The model concerns uniform seeds. A construction supplying a special
fixed seed or an algorithm using additional field operations can
behave differently. The checks enumerated 576 coefficient pairs
across norm-one groups of sizes 57 and 993.

## Which cubic and quartic orders are available?

Take \(332192807\le p\le10^9\), p prime, and suppose M is prime.
For \(D=M^2+M+1=\Phi_6(2^p)\), the 3-part is exactly 3 since
\(M=1\bmod3\). If a prime \(r>3\) divides D, \(2^p\) has order
six modulo r. The order of 2 is six or \(6p\). The former requires
\(r\mid\Phi_6(2)=3\). Hence \(r=6jp+1\) for positive j.
For \(r\le2^{33}\), \(j\le4\). The identity
\(2^{(r-1)/2}=(-1)^j\bmod r\) and the quadratic character of 2
exclude \(j=2\) since this gives \(r=5\bmod8\). Odd j require
\(jp=3\bmod4\), so only one of \(j=1,3\) can occur.

* At \(2^{30}\) only the factor 3 can occur in a cubic norm-one
  order. All these roots already lie in the ground field.
* At \(2^{32}\) the sole possible additional prime is \(6p+1\)
  with \(p=3\bmod4\).
* At \(2^{33}\) at most two additional primes can occur.

For the fourth degree, any odd prime \(r\mid M^2+1\) satisfies
\(2^{2p-1}=M\bmod r\) by \((M+1)^2=2M\bmod r\).
The latter has order four. Since \(2p-1\) is odd, the order
of 2 is \(4d\) for some \(d\mid 2p-1\). These identities were
checked by direct first returns in 104 small cases.

## Pooling all degrees up to four

Let L be the least common multiple of any collection of element
orders from the multiplicative groups of \(\mathbf F_{M^j}\) for
\(1\le j\le4\). Require each prime power in an order to be at most
\(Q=2^h\). Allow orders larger than Q through distinct components.
Every order divides
\[
           (M-1)(M+1)(M^2+M+1)(M^2+1).
\]
Charge the six primes through 13 and the at most two additional
cubic primes by \(8h\) bits. Since \(M+1=2^p\), the remaining
orders arise from \(M-1\) or \(M^2+1\). Group their primes r by
the order s of 2 modulo r. The possible s are \(d\mid m_1=p-1\)
and \(4d\) with \(d\mid m_4=2p-1\), respectively.

For each s the logarithm to base 2 of \(\Phi_s(2)\) is at most
\(\varphi(s)+2\) by the
[cyclotomic product estimate](principal_lucas_orders.md#a-stronger-bound-for-the-mersenne-candidates).
In the first family use \(2^{m_1}-1\), in the second \(2^{4m_4}-1\),
a multiple of the odd part of \(M^2+1\). For odd r of exact order s,
the valuation in \(2^{s j}-1\) is \(v_r(\Phi_s(2))+v_r(j)\) by the
binomial expansion. The extra valuations across all s cost at most
\(\log_2(m_1m_4)<62\) bits.

Alternatively count \(r=1+ks\le Q\) avoiding primes through 13.
Inclusion and exclusion on k removes one residue for every wheel
prime coprime to s. Rounding costs at most \(2^6\) in the count.
The density factor is at most
\((192/1001)s/\varphi(s)\). With \(K=hQ\cdot192/1001\), the
contribution per s, apart from the extra valuations, is bounded by
\[
            \min(\varphi(s),K/\varphi(s))+64h+2.
\]

To sum these terms, let c be the part of \(m_1\) or \(m_4\) supported
on primes through 13. For \(d=uv\) with \(u\mid c,\ v\mid m_i/c\),
\(\varphi(s)\) is \(\varphi(u)\) times a fixed positive scalar
for each v. This uses \(m_4\) odd for \(s=4d\). Consequently the
sum of the minima for one v is at most \(\sqrt K\) times
\[
        P(c)=\max_{x>0}\sum_{u\mid c}
                  \min(\varphi(u)/x,x/\varphi(u)).
\]
Between consecutive breakpoints the sum is convex in \(\log x\)
and it vanishes at either extreme. Check \(x=\varphi(u)\) only.
The replay uses prefix sums and rounds reciprocal terms upwards
in units of \(2^{-32}\).

The largest possible divisor count of the remaining part \(m_i/c\)
is bounded by assigning decreasing exponents to consecutive primes
starting at 17. This minimizes the integer for any prescribed list
of exponents. The same recursion with primes starting at 2 or 3
gives the full divisor bounds 1,344 and 576. Enumerating 23,202 even
and 4,767 odd wheel parts, keep the largest \(P(c)\) times remaining
divisor bound at each support. Since \(\gcd(p-1,2p-1)=1\), only
disjoint supports can combine. The largest sum of the two rounded
bounds is \(1867851675708/2^{32}<435\). Direct enumeration also
checked 600 divisor maxima and 148 wheel profiles.

Thus \(\log_2 L <435\lceil\sqrt K\rceil+1920(64h+2)+62+8h\).
The table uses an integer upper rounding of \(\sqrt K\).

| h | Upper bound on \(\log_2 L\) | Consequence |
|---:|---:|---|
| 28 | 19,961,716 | \(L^{16}<M\) |
| 29 | 27,339,534 | \(L^{12}<M\) |
| 30 | 37,883,282 | \(L^8<M\) |
| 31 | 52,968,865 | \(L^6<M\) |
| 32 | 74,564,658 | \(L^4<M\) |
| 33 | 105,491,201 | \(L^3<M\) |

These limits concern the multiplicative groups in the stated four
degrees. Higher-degree extensions and other groups require separate
analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_cubicorder.py
~~~
