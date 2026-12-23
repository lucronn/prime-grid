# Shifted form counts on the 127 grid

For even \(j\ge4\), put \(n=1+127\cdot2^j\). A single count at \(8n\)
tests the [quintic condition](grid_heritage_quintic.md). Three residues
at \(n,2n,4n\) suffice on the squarefree portion of the screened grid.
Two further residues impose the eighth-root condition. All prime labels
survive. Computing those residues cheaply remains open.

[Offline replay](grid_heritage_fiveforms.py) · [Grid endpoints](grid_heritage_rebase.md) · [Class masses](grid_heritage_classmass.md)

## Exact test including prime powers

Write \(r_Q(m)\) for the number of signed integer pairs of norm
\(Q(x,y)=x^2+xy+32y^2=m\) in the maximal order of discriminant \(-127\).
Every prime \(p\mid n\) splits since \(2^{-j/2}\) squares to \(-127\bmod p\).
The five reduced forms are \([1,1,32],[2,\pm1,16],[4,\pm1,8]\).
Two splits and cannot be represented by Q since
\(4Q=(2x+y)^2+127y^2\). Either class over two therefore generates
the cyclic class group of order five.

There are \(\tau(n)\) ideals of norm n, with \(e+1\) choices at each
\(p^e\Vert n\). The two units give two representations per principal
ideal. The four ideals of norm eight have classes \(3,1,-1,-3\),
covering every nonidentity class once. Since n is odd, each ideal of
norm \(8n\) decomposes uniquely into the parts of norms 8 and n. Hence
\[
 B=\frac{r_Q(8n)}2=\#\{\text{nonprincipal ideals of norm }n\},
 \qquad \tau(n)=\frac{r_Q(n)}2+B .
\]
If one prime class is nonzero, changing one choice above that prime
to its conjugate changes the total class by twice a nonzero element.
At least one of the two choices is nonprincipal. Thus \(B=0\) exactly
when every \(p\mid n\) is principal, equivalently \(p=x^2+127z^2\).
For odd norm, the completed square forces both \(2x+y\) and y even
since odd squares would sum to zero modulo eight after weighting by 127.

Add the signed counts
\[
 U=\frac{r_{x^2+y^2}(n)}4=\sum_{d\mid n}\chi_{-4}(d),\qquad
 V=\frac{r_{x^2+2y^2}(n)}2=\sum_{d\mid n}\chi_{-8}(d).
\]
The identities follow from unique ideal factorization in the two
class-number-one orders. Each sum is at most \(\tau(n)\), with equality
precisely when all prime divisors have character \(+1\). Joint equality
requires \(p=1\bmod8\) for each prime. For an odd principal prime this
is equivalent to \(4\mid z\) by reduction modulo eight. Thus
\[
 B+2\tau(n)-U-V=0
\]
exactly when every prime divisor is represented by \(x^2+2032y^2\).
This nonnegative deficit tests the \(f=4\) condition even for repetitions.
A passing label still needs a [Proth proof](grid_heritage_binary.md).

## Small outputs for squarefree labels

Let \(a,b,c\) be the respective counts of ideals of norm n in classes
\(0,1,2\), with conjugate classes having equal counts. Shifting by two
and four gives
\[
 a=r_Q(n)/2,\quad b=r_Q(2n)/4,\quad c=(r_Q(4n)-r_Q(n))/4,\quad
 \tau=a+2b+2c.
\]
For a primitive fifth root \(\zeta\), put \(\alpha=\zeta+\zeta^{-1}\)
and \(\beta=\zeta^2+\zeta^{-2}\). The sum of the class character over
all ideals of norm n is \(a+b\alpha+c\beta\). Its quadratic norm is
\[
 D=a^2-a(b+c)-b^2-c^2+3bc .
\]
For squarefree n each principal prime contributes 2, of norm 4,
and each nonprincipal prime contributes \(\alpha\) or \(\beta\), of norm
\(-1\). Multiplicativity gives \(\tau^2=D(-4)^u\) with u the number
of nonprincipal prime divisors. Modulo \(3^{16}=43{,}046{,}721\), D
is invertible and \(-4\) has order \(2\cdot3^{15}=28{,}697{,}814\).
The replay verifies the order and its two maximal proper divisors.
For \(n<2^{466410537}\) screened through \(2^{22}\), at most
21,200,478 prime divisors remain, so \(\tau^2=D\bmod3^{16}\)
is equivalent to \(u=0\). All divisions by 2 and 4 are invertible here.
On squarefree n each of U and V is zero or a power of two. Testing both
for nonzero residue modulo three completes the joint screen.

A second squarefree test uses only \(r_Q(8n^4)\bmod3\) for the principal
condition. If any prime is nonprincipal, its fourth power supplies each
of the five ideal classes once. Thus the ideals of norm \(n^4\) are
uniform over the classes and \(r_Q(8n^4)=8\cdot5^{\omega(n)-1}\),
nonzero modulo three. If all primes are principal the count is zero.
The squarefree assumption matters. For example the split control \(n=11\cdot131^2\)
has a nonprincipal prime 11 and principal prime 131. The shifted
fourth-power count is \(8\cdot9=72\), zero modulo three.

## Sanity checks and cost

The replay constructed 1,506 controls by multiplying one through four
known split primes, bounding the product by ten million. The tests
agreed with independent local quintic checks on every control,
including 726 with repetitions. Of the 1,506, 47 passed the principal
condition and five passed the joint one. The compact three-residue test
agreed on all 780 squarefree controls. Direct enumeration separately
verified 31 squarefree fourth-power counts. For even \(j=2,4,\ldots,20\),
two enumerations of \(r_Q(8n)\) agreed. The fourth-power counts at
\(j=2,4\) were 0 and 40. A single-thread run took 0.62 CPU seconds.

To enumerate \(r_Q(8m)\) for \(m=n\) or \(n^4\), solve
\(X^2+127Y^2=32m\), where parity forces \(X\equiv Y\bmod2\).
As \(m=1\bmod127\), the only X residues are 63 and 64 modulo 127.
Each block \([127k,127(k+1))\) supplies one odd X. For every odd X
the quotient \((32m-X^2)/127\) is 1 modulo eight and therefore a square
modulo every power of two. At \(j=332192804\),
\(\sqrt{32n}>(127/2)2^{j/2}\), leaving at least **\(2^{166096401}\)**
positive odd rows even after arbitrarily deep binary square tests.
This rules out direct row enumeration with that filter. The small output
size alone gives no estimate for a different coefficient algorithm.
