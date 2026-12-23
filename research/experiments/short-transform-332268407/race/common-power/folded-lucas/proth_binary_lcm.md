# Storage cost of one common binary modulus

A dense residue modulo the least common multiple of the
[binary candidates](proth_binary_phase.md) needs at least **373.491 TB**
for all 8,994,752 labels or **249.136 TB** for any six million.
Combining shared prime powers saves less than **0.002142%** of the
full product's logarithmic length. This limits the direct approach
of evaluating one modular power and reducing the result at every label.

[Integer replay](proth_binary_lcm.cpp) · [Family count](proth_binary_phase.cpp)

## Incidence of a shared prime

Take any subset of distinct labels. Write \(M=\operatorname{lcm}_i n_i\)
and \(P=\prod_i n_i\). Recall the family parameters
\[
 D=5\cdot13\cdot17\cdot29=32045,\qquad N=10^7,\qquad
 T=DN/4=80\,112\,500\,000.
\]
Each label has positive, coprime, odd coordinates \((u,s)\) with
\(D\mid A=u^2+4s^2\) and \(A\le DN\). From the defining formula
for \(n\), setting \(C=1+2^{m-1}x\) gives
\[
                      An=C^2u^2+4s^2.
\]
Every prime divisor \(p\) of a label exceeds \(N\), so \(u,s\) are
units modulo \(p\). Thus \(C\) is a unit as well and
\((2s/(Cu))^2=-1\bmod p\), giving \(p\equiv1\bmod4\).

For each fixed \(p\) dividing multiple labels, choose the sign of
each \(s\) so that all signed slopes \(s/u\) agree modulo \(p\).
This is possible because their squares equal \(-C^2/4\bmod p\).
For two such signed pairs \((u,s),(v,t)\) the determinant
\(\Delta=sv-tu\) is even and divisible by \(p\). Distinct reduced
positive slopes ensure \(\Delta\ne0\) under either sign choice.
The area bound on the vectors \((u,2s),(v,2t)\) gives
\[
                0<2|\Delta|\le\sqrt{(u^2+4s^2)(v^2+4t^2)}\le DN .
\]
Consequently \(p\le T\). If \(p^2\) divided both labels, subtracting
the two norm equations after multiplying by \(v^2,u^2\), respectively,
would give \(p^2\mid\Delta(sv+tu)\). As \(sv+tu\equiv2sv\ne0\bmod p\),
this forces \(2p^2\mid\Delta\), impossible since \(p^2>T\).
At most one label has valuation greater than one. Hence a prime
dividing \(r_p\ge2\) labels contributes exactly
\((r_p-1)\log_2 p\) to \(\log_2(P/M)\).

## Why the second threshold is \(T/65\)

For each prime \(\ell\mid D\), coprimality makes \(u\) a unit modulo
\(\ell\). Each signed slope is one of two roots of
\(1+4z^2=0\bmod\ell\). If two slopes agree modulo \(d\mid D\), then
\(2pd\mid\Delta\), so \(pd\le T\).

Among any three slopes, for each of the four primes dividing \(D\),
one of the three pairs must agree. Some pair therefore agrees at two
or more primes. Their product is at least \(5\cdot13=65\), so
\(r_p\ge3\) entails \(p\le T/65\). For larger groups, projection
onto the roots modulo \(17\cdot29\), \(13\cdot17\cdot29\) and \(D\)
gives at most 4, 8 and 16 distinct projected slopes respectively.
The last projection is injective since \(pD>T\). Together,
\[
 r_p-1\le
 \mathbf1_{p\le T}
 +2\mathbf1_{p\le T/65}
 +4\mathbf1_{p\le T/493}
 +8\mathbf1_{p\le T/6409}
 \qquad(r_p\ge2).
\]

The replay counts primes \(N<p\le X\) with \(p\equiv1\bmod4\).
Each row bounds their \(\log_2 p\) by the bit length of \(X\).

| Upper endpoint \(X\) | Prime count | Bits | Weight |
| ---: | ---: | ---: | ---: |
| 80,112,500,000 | 1,664,430,742 | 37 | 1 |
| 1,232,500,000 | 30,670,382 | 31 | 2 |
| 162,500,000 | 4,220,663 | 28 | 4 |
| 12,500,000 | 77,128 | 24 | 8 |

Summing count times bits times weight gives
\(\log_2(P/M)<63\,973\,023\,970\). The family size bounds now give
for any \(K\) labels
\[
 K\cdot332\,192\,839-63\,973\,023\,970
 <\log_2 M<K\cdot332\,192\,882.
\]

| Labels | Strict lower bound on \(\log_2 M\) | Minimum bytes per dense residue | Upper bound on \(\log_2(P/M)/\log_2 P\) |
| ---: | ---: | ---: | ---: |
| 6,000,000 | 1,993,093,060,976,030 | 249,136,632,622,004 | 0.003210% |
| 8,994,752 | 2,987,928,229,956,958 | 373,491,028,744,620 | 0.002142% |

## Dense binary powering

For [one shared prime \(q\)](proth_binary_aligned.md), the common
modulus for the denominators \(qn_i\) is exactly \(qM\). Using \(M\)
alone already gives the storage bounds above. The ordinary binary
evaluation of \(2^E\bmod qM\) uses \(\lfloor\log_2 E\rfloor\)
squarings. The [full-scale replay](proth_binary_aligned.py) gives
\(R\) with 816,504 bits. Since \(x\ge 2^k\), \(W>2^{m-2}x\) and
\(E=2^{m-2}R^2xW\),
\[
 \lfloor\log_2 E\rfloor\ge 2(m-2+k+816503)=333\,825\,882.
\]

In a fixed-width implementation that reads and writes one whole
residue per squaring, those two transfers alone total at least
166.336 ZB for six million labels or 249.361 ZB for the full family.
At a sustained aggregate 1 TB/s, this takes over 5,270 or 7,901
years respectively, using decimal units and 365.25 days per year.
Multiplication workspace, reduction and per-label extraction add
costs. The traffic estimate applies specifically to that transfer model.
An algorithm computing only selected output bits could have different
storage and traffic requirements.

## Replay

For each endpoint \(X\), the sieve tracks the two odd residue classes
at small arguments through \(\lfloor\sqrt X\rfloor\) and at
\(\lfloor X/i\rfloor\) for the same range of \(i\). At prime \(p\),
each argument \(y\ge p^2\) loses the surviving multiples \(pj\) with
\(p\le j\le\lfloor y/p\rfloor\). Multiplying by \(p\equiv3\bmod4\)
swaps the classes. Descending updates use the previous stage's
counts. The replay checks the counts at \(N\) and the total loss
bound using integers. It constructs only the sieve counts.

~~~sh
rtk summary clang++ -O2 -std=c++17 proth_binary_lcm.cpp -o /tmp/proth_binary_lcm
rtk proxy nice -n 19 /tmp/proth_binary_lcm
~~~
