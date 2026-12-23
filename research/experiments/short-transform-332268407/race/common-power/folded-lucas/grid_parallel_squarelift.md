# A parity test with two corrections on a reusable prime grid

I transferred the [668,804,305 surviving positions](grid_parallel_mirrorcheck.md) to a family with one random parameter. On a fresh uniform draw, the probability that **even one composite** passes the corrected parity test anywhere on this grid is below \(2.124\times10^{-46}\). Every prime passes. The estimate concerns false positives. The probability that the grid contains a prime remains unknown.

All four parity formulas agreed at 524,288 consecutive small indices using three independent calculations. The full small sieve using the parities took 11.3–12.2 times as long as ordinary sieving. At prize size, evaluating the first parity is still open. A bound below shows why combining high and low parts through a small matrix fails in one approach. [Offline replay](grid_parallel_squarelift.py)

## A random scale preserving all the screened positions

Keep the [smooth multipliers](grid_parallel_smoothcount.md) and [Gaussian multipliers](grid_parallel_transfer.md) \(j\), including the latter's rational denominators. Use the earlier P, \(L_0\), \(L=P L_0\), and \(C=U(1+144U)\) where \(U=2^{160044210}L^2\). Set
\[
 K=P L_0^2,\quad S=\prod_{2000000<q\le4000000,\ q\ {\rm prime}}q,
 \quad m=186140406,\quad Z=2^{140000000}.
\]
Choose the unique \(0<a<6S\) satisfying \(Ka=1\bmod6\) and \(2^mKa=C\bmod S\). The replay verified the CRT condition using the two original terms separately. The big-endian minimal encoding of a has SHA-256 9fac59a7e68c7e3ef62f9eafd7b0abf3d59d3365da7e4fa6419cec07efac3c74.

Draw **one** uniform integer \(Z\le z<2Z\) before looking at any indicators. Use
\[
 D=2^m K(a+6Sz),\qquad n_j=1+D j^2.
\]
The denominator of j divides \(L_0\), so \(Kj^2\) is an odd multiple of P. This preserves the residue 1 at primes 5 through two million. At primes dividing S the denominator is invertible and the residue equals the earlier one. Also \(n_j=17\bmod24\). Consequently the same 31,950,993 exclusions and all the same surviving positions apply for every z. The new numbers require their own prime tests.

The bit length of \(6KS\) is 6,052,406 and \(49\le j<2^{33}\), giving
\[
 2^{332192811}<n_j<2^{332192879}<2^{2m}.
\]
The digit count is 100,000,001 to 100,000,021. A square is impossible modulo three. An odd power \(w^e\) with \(e>1\) would give \(w=1\bmod2^m\) by the odd geometric sum, contradicting the size. In particular every prime power here is a prime.

The final proof is \(3^{(n_j-1)/2}=-1\bmod n_j\) by Euler and Proth. The common exponent \(D L_0^4/2\) also works since \(L_0^2/j\) is an odd integer. At a prime the correction to the Euler exponent is an odd square. Any prime dividing both a label and the common power plus one must be 1 modulo \(2^m\) by the order of three. Its cofactor would also be 1 modulo \(2^m\), so the label is prime.

## Correct the circle by rescaling

For any \(n=17\bmod24\) define \(G_2(n)\) as the parity of positive solutions
\(x^2+y^2=n\), with x odd. Then for \(k=2,4,8,\ldots\) use
\[
 G_{2k}(n)=\bigoplus_{d^k\mid n}G_k(n/d^k).
\]
All divisors d are positive. Each quotient stays 17 modulo 24. Each layer needs only the preceding bit array. In particular
\[
 G_8(n)=\bigoplus_{c^2 d^4\mid n}G_2(n/(c^2 d^4)).
\]

There is a direct description. \(G_k\) counts the same representations modulo two with \(\gcd(x,y)\) a perfect \(k/2\)-th power. This holds trivially at \(k=2\). Scaling a pair from the preceding layer by \(d^{k/2}\) gives an integer pair of norm n. If its gcd is \(v^{k/2}\), precisely the divisors d of v permit this reversal, and any other gcd gives no contribution. The divisor count of v is odd exactly for a square v. This proves the next layer.

At fixed gcd \(t^{k/2}\), the primitive pair count is for \(n/t^k\). For a positive nonsquare \(u=17\bmod24\) the number of primitive pairs with the prescribed orientation is zero if any prime \(3\bmod4\) divides u. Otherwise it is \(2^{\omega(u)-1}\) by unique factorization in the Gaussian integers. For each split prime all copies of one conjugate must be placed together, and conjugation identifies pairs after fixing signs and odd coordinate. Thus
\[
 G_k(n)=\bigoplus_{n=p^e t^k,\ p\ {\rm prime},\, e\ {\rm odd}}1 .
\]
Here \(p=17\bmod24\) follows from the equation. The formula allows p to divide t. At each grid label a false positive requires \(t>1\), since proper powers are impossible. All primes pass at every layer. At \(k=2^{24}\) the result is deterministic on the whole grid since \(t>1\) would exceed four million and \(21\cdot 2^{24}>332192879\).

## Simultaneous error over the new draw

Write a label as \(A+Bz\), with \(B=6S\,2^m K j^2\). Since this is a surviving position, \((A,B)=1\). All prime divisors of B are at most four million and every prime through that limit occurs. The replay gives \(B/\varphi(B)<27.1\).

Any false positive is \(n=p h^2\), where \(h>1\) is free of factors through four million. For \(G_k\), h has the form \(p^i t^{k/2}\) with \(t>1\). For fixed \(h\le2^{256}\) either the case is impossible or h is coprime to B, and p is in one reduced residue class modulo B. Use the interval from \((A+B(Z-1))/h^2\) exclusive to \((A+B(2Z-1))/h^2\) inclusive. Its length is \(BZ/h^2\), so Brun–Titchmarsh bounds the probability by
\[
 \frac{2\cdot27.1}{(140000000-512)\log(2)}\, h^{-2}.
\]
[Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708) · [Earlier affine translation](grid_circle_shortoffset.md)

Let \(E_r=\zeta(r)\prod_{q\le4000000,\ q\ {\rm prime}}(1-q^{-r})-1\). This sums \(v^{-r}\) over the rough integers \(v>1\). The sum of \(h^{-2}\) is bounded by \(E_2\) for the raw parity. For each correction use \((1+E_2)E_k\) by overcounting the possible \(p^i\) by all rough integers, including one.

For \(2^{256}<h\le2^{100000000}\) a single residue class of z modulo \(h^2\) gives probability at most \(h^{-2}+1/Z\). Summing yields at most \(2^{-256}+2^{-40000000}\) per position. For larger h, \(p<2^{132192879}\). Each p gives at most four h since \(h^2=p^{-1}\bmod2^m\) and \(h<2^m\). Each pair fixes z. This last probability is at most \(2^{-7807119}\) per position. Both tails combined contribute less than \(2^{-225}\) after the union over the grid.

| Test | Rough-series value \(E_k\), rounded | Upper bound on any false positive |
|---|---:|---:|
| Raw \(G_2\) | \(1.54827305\times10^{-8}\) | \(5.784\times10^{-6}\) |
| \(G_4\) | \(3.35455443\times10^{-22}\) | \(1.254\times10^{-19}\) |
| \(G_8\) | \(5.68576540\times10^{-49}\) | \(2.124\times10^{-46}\) |

The replay starts from certified zeta intervals at 384-bit precision and rounds outward at a fixed scale \(10^{80}\) after each prime. The bounds use a union bound over positions and apply simultaneously to every subset. The random z is common across the grid. The deterministic prime test remains the final check.

## What a fast parity calculation could buy

Number the surviving positions from zero in any fixed order. Suppose a query gives the XOR of \(G_8\) on a specified subset. Choose uniform independent \(t,v\) in the binary field defined by \(X^{64}+X^4+X^3+X+1\) and take position i when the bitwise dot product of v and the coefficient vector of \(t^i\) is one. The field polynomial was verified irreducible.

If the marked set is nonempty its sum of monomials is a nonzero polynomial of degree below \(2^{30}\). At most that many t are roots. Otherwise v gives an odd sum with probability one half. Two independent masks find an odd one with probability at least \(1-(1/2+2^{-35})^2\). Halve the ordinal interval, querying the selected half's parity each time and retaining an odd half. After 26 halvings at most ten positions remain. Thus at most **28 parity queries and ten ordinary tests** suffice, with success probability at least
\[
 \Pr(\text{at least one prime})\big[1-(1/2+2^{-35})^2\big]-2.124\cdot10^{-46}.
\]
No positive lower bound for the first factor has been established for this family.

There is also an information limit for this particular random draw. The same Brun–Titchmarsh estimate at \(h=1\) gives each fixed position prime probability below \(5.586\cdot10^{-7}\). With only the old mask and 16 binary responses depending on z, a selector making 13 attempts succeeds with probability at most \(13\cdot 2^{16}\cdot 54.2/(140000000\log2)<47.585\%\). Fix the algorithm's coins, count at most \(2^{16}\) paths with every test up to the first hit reporting failure and take a union bound over their choices. This limit allows adaptive questions. A selector using additional information about z is outside this model.

## Test at smaller size

The first 524,288 indices \(n=24i+17\) have 103,045 primes. In the first layer, \(3\nmid xy,\ 4\mid y\). Pack \((x^2-1)/24\) as bits and XOR shifts by \((y^2-16)/24\). Each subsequent correction copies the array and XORs the input onto positions \(d^k i+17(d^k-1)/24\) for \(d>1\) coprime to six. Direct gcd-filtered circle counting and independent prime-power enumeration matched all 2,097,152 bits.

| Layer | Marks | Extra marks |
|---|---:|---:|
| 2 | 117,749 | 14,704 |
| 4 | 103,470 | 425 |
| 8 | 103,052 | 7 |
| 16 | 103,051 | 6 |

These small inputs include odd powers. Removing such powers from the last array matched the direct sieve exactly. The complete parity method used 7.85 and 10.41 ms of CPU time against 0.697 and 0.853 ms for a direct progression sieve. In 30 small Proth groups, all 111 visits, including 29 prime visits, agreed with the shared exponent and separate powers. Two random masks and the narrowing procedure succeeded on 73 of 100 nonempty small windows and 64 of 80 planted supports at full address width. Those tests gave the decoder its input bits.

## Why a coarse circle calculation is still expensive

Consider any nonempty subset of the new grid and any of the parity layers written as a sum of scaled raw circles. Replace exact equality \(s(x^2+y^2)=n_j\) by both conditions
\[
 |s(x^2+y^2)-n_j|<2^{252000000},\qquad
 s(x^2+y^2)=n_j\bmod 2^{80000000}W,\quad W=3PS.
\]
The scale s is one once and at least four otherwise. The binary matrix indexed by positive odd x and positive multiples of four y, summing these tests modulo two, has rank at least \(2^{79999993}\) for every such subset.

Take the largest target N and let \(b=2^{80000000}\). For each prime dividing W choose a pair with sum of squares equal to N modulo that prime. This exists by intersecting the two sets of \((q+1)/2\) squares and N minus squares. Combine the coordinates by CRT. At three both are nonzero. For each positive odd \(u<b/64\) choose \(y=4u\bmod b\) and \(x^2=1-16u^2\bmod b\), possible since the latter is 1 modulo eight. The \(16u^2\) are distinct modulo b, since equal squares would force the odd u values equal up to sign modulo \(b/32\).

Combine each pair with the same W residues and choose both coordinates in the interval of length bW starting at \(\lfloor\sqrt{N/2}\rfloor\). For every cross pair the distance of \(x^2+y^2\) from N is below \(16bW\sqrt N<2^{252000000}\). No larger scale can contribute there. The squared rational multipliers have denominators below \(2^{54}\), so distinct targets differ by more than \(2^{332192811-108}\). Thus only N contributes. The low binary constraint is exactly an identity matrix of order \(b/128\). The replay verified every entry of a 256-square reduced instance.

This rules out a short sum of separate x and y functions that reproduces the whole coarse matrix, even after pooling. Computing only the final scalar, or enforcing more constraints before forming a matrix, could take a different route. The dense producer tested above would already require over \(2^{166096400}\) terms in its first theta array at prize size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_squarelift.py
~~~
