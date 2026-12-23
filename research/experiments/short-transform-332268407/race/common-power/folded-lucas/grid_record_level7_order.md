# Removing lower orders from the level-seven grid

Two large groups containing **5,230,653** of the [remaining candidates](grid_record_normscan.md) each have an odd count after removing the lower orders. Both previously had an even count. These groups are much broader than the candidate list. A hit can also be a prime times a square. Neither group singles out a candidate for a full test.

The exact calculation forces **14 distinct primes above \(2^{53}\)** across two exponents, seven at each. It leaves their values and positions unknown. [Replay](grid_record_level7_order.py) · [Finite-field transfer](grid_record_level7.md)

## What is counted

Let \(q=2^D\), consider signed \(z=1\bmod4\) with \(3\nmid z,\ |z|<2\sqrt q\), and write \(N=4q-z^2\). A hit means
\[
         N=p s^2,\qquad p\ \text{prime},\qquad v_p(s)\ \text{even}.
\]
Equivalently the number of positive divisor pairs is odd. Use two rows \(z=\pm(q+1)\bmod7\). Then \(N=7\bmod24\) and \(N=-(q-1)^2\bmod7\). At all degrees here \(D\) is coprime to six, so \(q=2,4\bmod7\). Consequently \(p=7\bmod24\) and \(p\) is a quadratic nonresidue modulo seven. In particular \(p\ne7\).

Two splits in \(\mathbb Q(\sqrt{-p})\). The ideal class of either prime above two has the same order \(d\). The element \((z+s\sqrt{-p})/2\) has norm \(2^D\), and odd trace, so it generates the \(D\)-th power of one of those primes. Thus \(d\mid D\). Count only hits with \(d=D\), reducing the count in each cell modulo two.

| \(D\) | \(z\bmod7\) | \(z\bmod32\) with odd count before | With order exactly \(D\) |
|---:|---:|---|---|
| 332,192,839 | 3 | 9, 25, 29 | **1**, 13, 21 |
| 332,192,839 | 4 | 9, 17, 21, 25 | **1**, 5, 9, 29 |
| 332,192,849 | 5 | 9, 21, 29 | 9, 21, 29 |
| 332,192,849 | 2 | 5, 9, 13, 25 | 5, 9, 13, 25 |

At fixed degree a prime can contribute to at most one cell. Its generator is unique up to sign and conjugation, which leave a unique signed trace \(1\bmod4\). The exact order also separates the two degrees. Since the order divides the class number \(h(-p)\), the [reduced-form bound](grid_sphere_order.md) \(h(-p)\le332066199\) for \(p\le2^{53},\ p=7\bmod24\) rules out every such small prime.

At the first degree the actual strip requires \(z=1+2^{166096393}j\), hence \(z=1\bmod32\) and \(z=1+2j\bmod7\). The two bold cells contain 2,615,305 and 2,615,348 trial survivors. Each also contains about \(2^{D/2}/84\) traces before the strip restriction. The [order argument for the strip](grid_sphere_order.md) proves every hit on the strip has the exact order already. To isolate it we still need the much finer power-of-two restriction.

## Computing the four rows

In the two production cases
\[
 D=11\cdot2389\cdot12641\quad\text{or}\quad D=5641\cdot58889.
\]
Neither degree has a prime factor \(7\bmod24\). For each squarefree \(k\mid D\), start from the two [unrestricted-order rows](grid_record_level7.md) at degree \(m=D/k\). Send a column \(a\bmod32\) to \(a^k\bmod32\), preserving the row sign. Combine the resulting tables by XOR. Omit \(m=1\), where the sole possible prime is 7 and the level-seven condition fails.

To verify the rule, suppose \(d\mid m\). The generator at degree \(D\) is, up to conjugation, the \(k\)-th power of the generator \(\beta=(z_m+s_m\sqrt{-p})/2\) at degree \(m\). The trace of \(\beta\) is odd because its ideal uses only one prime over two. Its sign is chosen to give \(1\bmod4\) and is preserved under odd powering at \(m\ge5\). The same powering works upwards from any hit at \(m\).

* The quotient \((\beta^k-\bar\beta^k)/(\beta-\bar\beta)\) modulo the prime over \(p\) is \(k(z_m/2)^{k-1}\). This is nonzero since \(p\nmid D\) and \(z_m^2=4\cdot 2^m\bmod p\). Thus \(v_p(s_m)\) is unchanged.
* For trace modulo three the two eigenvalues lie in \(\mathbb F_9^\times\). Their ratio is \(-1\) exactly when the trace vanishes. Odd powering permutes this group and fixes \(-1\).
* Modulo seven the eigenvalues lie in \(\mathbb F_{49}^\times\) of order 48. Powering by \(k\) is a bijection. The pairs \(\{1,2^m\}\) and \(\{-1,-2^m\}\) go to the respective pairs at degree \(D\), with unique preimages. This proves the row rule in both directions.
* Modulo 32 the trace recurrence has determinant \(2^m=0\bmod32\), hence \(z_D=z_m^k\bmod32\).

Each hit of order \(d\) is therefore counted once per squarefree divisor of \(D/d\). This number is odd exactly for \(d=D\). The argument also works on the small controls with a possible factor seven in the degree, since the hit prime differs from seven.

The replay verified 36,440 signed traces at degrees 5, 7, 11, 13, 25 and 35 by direct factorization. For each of the 7,918 hits it checked descent both by powering lower traces and by comparing primes at lower degrees. At degrees 25 and 35 the removed counts were one and two. The replay included the actual two large-degree calculations and the saved trial mask in about 1.3 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_order.py
~~~
