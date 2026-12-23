# One Mersenne modulus and a 42-bit count

For the [quartic grid](grid_inspector_union.md) after its
[2,277,377 screen](grid_inspector_prune.md), the signed divisor
criterion needs a residue modulo P and a 42-bit count.
The two values occupy 82,589,975 bits together,
compared with 330,359,732 bits for a residue modulo \(P^4\).
A version summing only squarefree divisors uses a one-bit count.
These are precision savings. A direct sweep through the smallest
target still visits over \(2^{166096409}\) possible divisors.
[Replay](grid_inspector_signedprecision.py) ·
[Earlier linear-in-\(P^2\) criterion](grid_record_character.md)

## Two criteria

Let P be prime, D positive and even, \(P>16D\), and
\(N=1+DP^4\equiv2\bmod3\). Let \(\chi\) be the quadratic character
modulo three. Write

\[
 C=\#\{d\mid N:\ d<\sqrt N\}=\tau(N)/2,\qquad
 S=\sum_{d\mid N}\chi(d)d,\qquad
 S_*=\sum_{\substack{d\mid N\\d\ {\rm squarefree}}}\chi(d)d.
\]

N is a nonsquare by its residue modulo three. Each complementary
pair contributes one to C and \(\chi(d)(d-N/d)\) to S.
The following criteria are equivalent.

* N is prime.
* \(\gcd(C,P-1)=1\) and \(S=0\bmod P\).
* C is odd and \(S_*=0\bmod P\).

At a prime, \(C=1\) and both sums equal \(1-N\).

## A square obstruction

No decomposition \(N=a^2 b\) with \(a,b>1\) has \(b=1\bmod P\).
Indeed write \(b=1+vP\). Since \(a^2=1\bmod P\), write
\(a=\pm(1+tP)\) for a nonzero integer t. Then
\(a^2\le N/(1+P)<DP^3\) and

\[
 |t|<\sqrt{DP}+1/P,\qquad
 0<v<DP^3/a^2<3DP/(2t^2).
\]

The second inequality uses \(a\ge |t|(P-1)\).
Expanding \(1+vP=(1+tP)^{-2}\bmod P^4\) gives an integer k with

\[
 k=(v+2t)/P\equiv3t^2-4t^3P\pmod{P^2}.
\]

If \(|t|\ge2\sqrt D\), then
\(|k|<3/8+1/2+2/P^2<1\). Hence \(k=0\), impossible since
\(0<|t|<P\) and \(P\mid3t^2\).
Otherwise \(|k-3t^2|<3D/2+1+12D<P\).
Thus \(k=3t^2\), forcing \(P\mid4t^3\), again impossible.

## Local sums

When C is odd, exactly one prime exponent in N is odd, and this
exponent is one modulo four. Its prime q has \(\chi(q)=-1\) since
\(\chi(N)=-1\). Also no exponent e can have \(e+1\ge P\), since
\(2^e\le N<P^5<2^{P-1}\) for \(P>16D\) here
(\(D=1\bmod3\), so \(D\ge4\)).

Suppose \(\gcd(C,P-1)=1\) and \(S=0\bmod P\).
For some \(q^e\parallel N\), set \(X=\chi(q)q\bmod P\).
The corresponding local factor \(1+X+\cdots+X^e\) vanishes.
Thus \(X\ne1\), and its order divides \(\gcd(e+1,P-1)\).
Since \(\prod(e+1)=2C\), this gcd can only be two, with e odd.
Therefore \(X=-1\) and \(q=1\bmod P\).
Writing \(N=q a^2\), the square obstruction forces \(a=1\).

For \(S_*\) the vanishing local factor is \(1+\chi(q)q\), giving
\(q=\pm1\bmod P\). If \(q^2\mid N\), then \(N/q^2=1\bmod P\)
and this cofactor exceeds one because N is nonsquare.
The square obstruction rules this out. Hence the exponent is one.
Since C is odd, this is the unique odd exponent and
\(\chi(q)=-1\). The same conclusion follows.

## Small count modulus

Use \(P=2^s-1,\ s=82589933\). A prime dividing C is at most the
largest \(e+1\). Every prime divisor of a quartic label is one
modulo eight and thus exceeds \(2^4\). The two trial cutoffs raise
the lower bound to \(2^{12}\) and \(2^{21}\). Use \(j=4,12,21\)
respectively.
The replay bounds the bit length of all labels by

\[
 L=12+4\left(83048202+\operatorname{bitlength}\Big(\prod_i r_i\Big)\right).
\]

Every common odd prime divisor r of C and \(P-1\) satisfies
\(r\le1+\lfloor L/j\rfloor\) and
\(\operatorname{ord}_r(2)\mid s-1=4\cdot103\cdot200461\).
If its order divides four, r is three or five. Otherwise r is one
modulo 206 or 400,922. The replay exhausts both progressions with
small modular powers and FLINT primality checks.

| Labels | Odd primes to check | Pair-count modulus including two |
|---|---|---:|
| Through 2,277,377 | 3, 5, 41201, 3207377 | 3964414193310 |
| Through 4,096 | 3, 5, 41201, 3207377, 17325013 | 68683527436480263030 |
| All | Same five plus 81788089 and 82589933 | 463948490650529460828933129694972110 |

For each row the single gcd of C with the stated modulus tests
the required coprimality. The squarefree-divisor version uses only
the parity of C and requires knowing which divisors are squarefree.

## Reduced checks

A sweep at prime \(67\le P<350\) used all admissible D, followed by
\((P,D)=(941,34)\). On 102 labels FLINT found six primes. Both
combined tests agreed throughout. The unrestricted sum alone passed
13 composites. The count alone passed \(5^2\cdot1066344177851\)
at the extra label. Outside the size hypothesis both criteria
accepted \(1+388\cdot5^4=7^4\cdot101\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_signedprecision.py
~~~
