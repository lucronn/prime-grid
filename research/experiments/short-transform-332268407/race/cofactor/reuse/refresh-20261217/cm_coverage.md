# CM norm witnesses for the archived cofactors

**All 16 pending Lucas–Lehmer cofactors meet the norm and character conditions** for a proposed CM endomorphism certificate. The nine imaginary quadratic fields of class number one cover 13. Two additional fields of class number three cover the other three. The full archive of 56 factored parents has 51 matches in class number one and five additional witnesses in higher class numbers. The archive includes previously screened records and the undersized cofactor at \(p=332192863\). These counts concern algebraic inputs to a certificate. Constructing and verifying the endomorphism and establishing primality remain open.

Write \(2^p-1=fC\), with \(f\) the product of distinct published factors. For \(K=\mathbf Q(\sqrt{-d})\) the replay checks

\[
\alpha=(a+b\sqrt{-d})/2\in\mathcal O_K,\qquad
a^2+db^2=4f,\qquad \left(\frac{-d}{C}\right)=-1.
\]

The first two conditions give \(N\alpha=f\). The Jacobi symbol gives inertness **if \(C\) is prime**. A composite \(C\) can have the same symbol with a mixture of inert and split prime divisors.

## Coverage by exponent

The third column lists every qualifying \(d\) among \(1,2,3,7,11,19,43,67,163\). The fourth gives a witness field where needed. [Archived cases](../../ll_radicals.json)

| \(p\) | \(C\bmod24\) | Class number one | Class number three |
|---:|---:|:---|:---|
| 332196427 | 23 | 1, 2, 11 | |
| 332221009 | 17 | none | 31 |
| 332247361 | 7 | 1, 2, 163 | |
| 332250749 | 17 | none | 31 |
| 332268133 | 17 | 163 | |
| 332305537 | 7 | 1, 2, 11, 43, 163 | |
| 332313089 | 17 | 163 | |
| 332333819 | 17 | none | 23 |
| 332379847 | 23 | 1, 2, 11 | |
| 332401787 | 23 | 1, 2, 43 | |
| 332501137 | 7 | 1, 2, 11, 19 | |
| 333009373 | 17 | 19, 67 | |
| 333068807 | 17 | 7, 67 | |
| 333260407 | 7 | 1, 2 | |
| 336168817 | 23 | 1, 2, 11, 19, 67, 163 | |
| 337641659 | 17 | 67, 163 | |

The class-number-one scan finds 37 qualifying exponent and field pairs among the 16 pending records and 125 among all 56 parents. Each of the five remaining parents has the following explicit higher-class witness.

| \(p\) | \(d\) | Class number | \(a\) | \(b\) |
|---:|---:|---:|---:|---:|
| 332221009 | 31 | 3 | 156217307032 | 544577315342 |
| 332250749 | 31 | 3 | 999636190078415359828984 | 208937404821187874065994 |
| 332333819 | 23 | 3 | 1207071516864 | 239926005602 |
| 500000009 | 107 | 3 | 747360337370706167925 | 22031102662913833777 |
| 503807377 | 467 | 7 | 5317199236665 | 598580600227 |

For these four higher-class fields the class number is odd. By the main theorem of complex multiplication the ideal class group acts simply transitively on the CM \(j\)-invariants. Complex conjugation acts by inversion with the principal class as origin. For an inert prime \(C\), Frobenius in the Hilbert class field therefore acts as \(x\mapsto u x^{-1}\) on this group. Squaring is bijective, so exactly one class satisfies \(x^2=u\). Its \(j\)-invariant reduces to an element of \(\mathbf F_C\). Finding that element efficiently and constructing the required maps are separate problems.

## Offline replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_coverage.py
~~~

The [script](cm_coverage.py) reads local CSVs and writes JSON to standard output. It checks primality of the 56 small exponents and 63 distinct reported divisors with FLINT, verifies divisibility and \(\gcd(f,C)=1\), and compares the 16 pending cases with the archived list. It evaluates the symbol using

\[
C\bmod 8d = \frac{(2^p\bmod 8df)-1}{f}.
\]

All reported \(q\mid f\) exceed \(d\). An inert \(q\) occurs in a norm with even valuation, ruling out the squarefree product \(f\) whenever one of its factors is inert. For every surviving class-number-one pair the script exhibits an integral generator directly. For the extra fields it checks the indicated witnesses and counts reduced primitive positive binary quadratic forms of discriminant \(-d\) to verify the class numbers.

The script combines both choices of \(\sqrt{-d}\bmod q\) over the factors by the Chinese remainder theorem. Cornacchia's algorithm then works with \(f\) or \(4f\). This permits a product of split factors to generate a principal ideal even in a field where the individual prime ideals need not be principal. Every returned pair is checked against the integer norm equation and the integrality parity conditions.
