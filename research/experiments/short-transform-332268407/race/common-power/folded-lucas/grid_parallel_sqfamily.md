# When exchanging two coordinates gives an exact answer

The sum-of-squares parity over a whole family is **one**. A 28-bit exponentiation modulo 32 locates the odd group at prize size. The same calculation can mislead if interpreted as a prime test. At every prime exponent above three the unique fixed point gives a multiple of five.

Changing to \(e=3\cdot69864217=209592651\) produced a **100,001,109-digit candidate**. It passed all 283,146 trial primes through four million. Primality remains open. Two corrected group parities are odd. Every modular grouping closed under the exchange still leaves more than \(2^{166096365}\) prize-size positions per group under the modulus budget below. [Offline replay](grid_parallel_sqfamily.py)

## An exchange with a single fixed point

Take an odd positive e. With \(T=2\cdot3^e\) use the family
\[
 n_t=T-t^2,\qquad 0<t<\sqrt T,\qquad \gcd(t,6)=1 .
\]
Every label is 5 modulo 24. Write \(G(n)\) for the parity of positive solutions \(x^2+y^2=n\) with x odd. For these labels \(y=2v\) with v odd. In
\[
                     x^2+t^2+4v^2=T
\]
both x and v are units modulo three, by reduction there. Thus exchanging t and x preserves the full set. This differs from the [strip on the earlier sphere](grid_sphere_formprobe.md) where the swapped terms fall outside the requested strip.

The fixed points have \(t^2+2v^2=3^e\). In the norm-Euclidean ring \(\mathbb Z[\sqrt{-2}]\), the two factors of three are \(1\pm\sqrt{-2}\). Rounding both coordinates bounds the squared distance in this norm by \(3/4\), proving the Euclidean property. Using both factors would make t divisible by three. Signs and conjugation therefore leave exactly one positive solution. With
\[
                  a+b\sqrt{-2}=(1+\sqrt{-2})^e,
\]
it is \((t,v)=(|a|,|b|)\). Hence \(\bigoplus_t G(n_t)=1\).

One can separate the exchange into three groups. The possible odd squares modulo 32 are \(1,9,17,25\), and \(4v^2=4\bmod32\). Group t by the orbit of \(t^2\bmod32\) under \(u\mapsto T-4-u\bmod32\). There are two singletons and a pair. The orbit containing \(a^2\bmod32\) has odd parity, while the others have even parity.

## Testing the obvious candidate

The fixed point supplies \(N_e=a^2+4b^2\), with \(3^e<N_e<2\cdot3^e\). For \(w=1+\sqrt{-2}\), Frobenius at five gives \(w^6=3\bmod5\). If \(e=6k\pm1\), then \(w^e\) is proportional to \(1\pm\sqrt{-2}\) modulo five. Thus **every prime exponent above three fails here**. For the prime \(e=209590379\), \(N_e\bmod25=20\) and \(N_e\bmod53^2=954=18\cdot53\). The two primes have odd valuation, so even \(G(N_e)=0\), despite the fixed point.

For \(e=3\ell\) I tested prime indices \(\ell\equiv7,9\bmod16\) starting at \(69863453\). These classes keep the fixed group odd after the corrections below. The first seven indices gave trial divisors \(5021,29,29,22541,23789,349589,337\). At \(\ell=69864217\) none appeared through two million. The decimal logarithm of the fixed label lies between 100001108.62514 and 100001108.92618.

The independent computation used \(S_j=(w^{2j}+\bar w^{2j})/2\) starting at \(1,-1\), with
\[
 S_{2j}=2S_j^2-9^j,\qquad
 S_{2j+1}=2S_jS_{j+1}+9^j,\qquad
 2N_e=3^{e+1}-S_e .
\]
Doubling both neighboring values modulo the odd primorial through two million gave gcd one with that 2,883,352-bit modulus.

For the next 134,213 primes I used the [Prime Grid pixels](grid_parallel_mirrorcheck.md) and checked their product against the ratio of the two primorials. With \(a_k=\operatorname{Re}(w^k)\), the addition formulas give \(a_{2k}=2a_k^2-3^k\) and \(a_{2k+1}=2a_ka_{k+1}-3^k\). Starting with \(a_0=a_1=1\), doubling through the 28 bits of e gave \(\gcd(2\cdot3^e-a_e^2,\prod_{2000000<q\le4000000}q)=1\) with q prime.

## Removing the predictable prime-times-square terms

For \(n=5\bmod24\), \(G(n)=1\) exactly when \(n=p s^2\) with p prime and \(v_p(s)\) even. Indeed n is nonsquare. If any prime 3 modulo four has odd valuation there is no representation. Otherwise twice the positive oriented count is the product of one plus each split-prime valuation by Gaussian factorization. A single factor 2 in that product forces exactly one odd valuation, equal to 1 modulo four. Conversely the proposed p is 5 modulo 24 since \(s^2=1\bmod24\), and splits. This is the [uncorrected Gaussian parity](grid_parallel_squarelift.md) on a different congruence class.

For a mark \(T-t^2=p s^2\) use \(\mathbb Q(\sqrt{-p})\), of discriminant \(-4p\). The prime two ramifies and three splits. The ideal of \(t+s\sqrt{-p}\) must be \(\mathfrak q_2\mathfrak q_3^e\) for one prime over three, since \(3\nmid t\). The prime above two has class order two since norm two is impossible. The class order of \(\mathfrak q_3\) is therefore \(2d\) for some \(d\mid e\). The two conjugate choices and the units \(\pm1\) give at most one positive pair for each p. This adapts the [order argument](grid_sphere_order.md) to a ramified prime and a split prime.

For \(d=1\) or 3, \(\mathfrak q_2\mathfrak q_3^d\) is principal and we get \(u^2+p h^2=2\cdot3^d\) with \(3\nmid u\). At \(d=1\) this gives \(u=1,p=5\). At \(d=3\), \(u=1,5,7\) give \(p=53,29,5\) respectively. All have \(h=1\). Conversely, set \(k=e/d\) and calculate
\[
 t+s\sqrt{-p}=(u+\sqrt{-p})
         \left((u^2-p)/2+u\sqrt{-p}\right)^{(k-1)/2}.
\]
Use absolute values for the two coordinates. Its ideal has the required exponents and \(s=ku^{k-1}/2^{(k-1)/2}\bmod p\) by binomial expansion. In the two examples \(p\nmid k\), so each of these explicit labels contributes a mark.

Both exponents below have \(T=22\bmod32,\ (a,b)=(27,25)\bmod32\). The three orbits are \(\{1,17\},\{9\},\{25\}\). Deleting the small marks flips the indicated parities.

| e | Removed \((p,t^2\bmod32)\) | Odd orbits after removal | Underlying p at any remaining mark |
|---:|---|---|---:|
| 209590379 | (5, 1) | \(\{1,17\},\{25\}\) | \(>2^{48}\) |
| 209592651 | (53, 17), (29, 9), (5, 1) | \(\{9\},\{25\}\) | \(>2^{45}\) |

For the last column, the remaining order is at least \(2e\) in the first row and \(2\ell\) in the second. The class number is at most \(H(1+\log H)\) for \(H=\sqrt{4p/3}\). Indeed reduced forms \([A,2B,C]\) have \(A\le H<p\). For each A there are at most \(2^{\omega(A)}\) choices of \(B\bmod A\) since \(B^2=-p\bmod A\), with no roots modulo four. Summing the larger ordinary divisor count gives the bound. At the stated cutoffs this is below the required order. Each row consequently has at least two further marks, with distinct underlying primes. The square multiplier s remains unknown, and the full orbits include positions below the prize threshold.

## How finely can a modular exchange split the family?

Allow any modulus M, enlarged to a multiple of 96. A mask of t residues must agree at t and x whenever \(t^2+x^2+4v^2=T\bmod M\) for some unit-modulo-six triple. This is a sufficient modular condition to cancel all nonfixed terms by the exchange. Discard isolated residues, which have no local representation. **There are exactly three connected components**, the above orbits modulo 32. This statement concerns masks justified by local congruences. A rule exploiting additional constraints of actual integer solutions may behave differently.

At two, every odd square is 1 modulo eight and all such units lift to odd squares. Thus precisely the pairs \(t^2+x^2=T-4\bmod32\) are edges at every higher precision. At three every pair of units connects since \((T-t^2-x^2)/4=1\bmod3\) and lifts.

At any other prime q put \(\chi=(-1/q)\). First use the graph modulo q with all residues allowed. For \(A=T-t^2\ne0\), the degree counting a loop once is
\[
             (q-\chi)/2+[A\text{ is a square}].
\]
This follows from the \(q-\chi\) ordered pairs summing in squares to A and accounting for \(v=0\). When \(\chi=-1\), temporarily drop vertices with \(t^2=T\), if present. Their only neighbor was zero. Without those vertices the minimum degree exceeds half the remaining size, including at zero, so the graph is connected.

When \(\chi=1\) and T is square, a vertex with \(t^2=T\) connects to every vertex. Otherwise every degree is at least \((q-1)/2\). A smaller component if disconnected must have exactly this size and be complete with loops. For each t in it, \(A=T-t^2\) is nonsquare. Any two such A give identical functions \((A-X^2)^{(q-1)/2}\) over the field, since these values are 1 on neighbors and \(-1\) elsewhere. Their degree is below q, and comparison at degree \(q-3\) forces A equal. This allows at most two t, a contradiction for \(q\ge13\). At five T is square.

Every retained vertex has an edge with v nonzero modulo q, since at most two neighbors require \(v=0\), and a vertex with \(T=t^2,\ \chi=1\) may choose any nonzero x. For such an edge every pair of lifts connects by lifting v. Thus all lifts of one vertex are connected. Every other edge has some lift by adjusting one nonzero coordinate. Any nonisolated lift of a temporarily dropped vertex connects to a lift of zero. A loop persists since \(2t^2+4v^2=T\) has at least \(q-1\) solutions modulo q, at most two with \(v=0\), and a solution with v nonzero lifts. Hence each odd prime-power graph is connected on nonisolated vertices and has a loop. In the Chinese-remainder product, paths at odd primes can be padded to any sufficiently large length via loops. This leaves exactly the three components of the binary graph.

## Size even with arbitrary trial primes

Let M have at most \(2^{80}\) distinct prime factors. For either exponent and each orbit take just one compatible unit residue modulo 48 and \(1\le t\le2^{166096404}\). All labels here exceed \(10^{100000000}\), and the progression has \(J>2^{166096398}\) positions. Require \(\gcd(n_t,M)=1\). Such positions are nonisolated by the local counts and lifting.

Each prime \(q\ge5\) removes at most two residue classes. With \(B=2^{128}\), the sum \(\mu\) of their densities through B is below 13. Indeed
\[
   \sum_{q\le B}\frac1q
   \le \log(1+\log B)+2.
\]
For \(s=1+1/\log B\) the sum of \(q^{-s}\) is at most \(\log\zeta(s)\le\log(1+\log B)\). The difference is at most \(\sum_{q\le B}\log(q)/(q\log B)\le2\), since \(\lfloor B/q\rfloor\ge B/(2q)\) in the factorization of \(B!\).

The local product therefore exceeds \(\exp(-5\mu/3)>2^{-32}\). Odd Bonferroni truncation through 127 loses at most \((13\exp(1)/128)^{128}<2^{-230}\) in density. The count rounding error is below \(128(2B)^{127}<2^{16400}\). Larger prime factors of M remove at most \(2^{-47}J+2^{81}\) positions by the union bound. This leaves over \(2^{-33}J>2^{166096365}\) positions in each component.

## Replay

On 8,036 labels over odd \(1\le e\le17\) the direct factorization gave 1,697 raw marks and 1,446 primes. Positive circle enumeration independently matched the first 893 labels. At \(e=11\), the fixed label 315,485 was composite and its odd group contained 15 marks and 14 primes. The replay also enumerated every projected edge for 40 combinations of exponents and moduli through 2,400. The full-size runs used only the modular powers, small-divisor sieves, parity formulas and inequalities.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqfamily.py
~~~
