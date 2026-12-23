# Recovering Mersenne factors from a cyclic trace

A single modular power per parent recovered all **409 published divisors of 398 parents** in targeted blocks. Nine parents had multiple published factors in the controls. The largest comparison used 418,815 candidate positions, including adjacent blocks. The batch method used **5.6–5.8 times as much CPU time** as separate powers. The aligned blocks came from the known locations. The runs yielded zero additional divisors and supply no improvement to the discovery estimate.

I also obtained an exact bound on the number of binary linear recurrence coordinates required to match a finite set of hits on all odd prime inputs. For one small-factor screen in the prize range the bound exceeds 111 trillion coordinates. The assumption about all odd prime inputs matters. A formula for one exponent or one finite range remains open.

[Batch and matrix checks](principal_factor_trace.py) · [Proof for prime inputs](principal_prime_period.md) · [Archive and factor-depth model](../../cofactor/reuse/refresh-20261217/proof.md)

## Exact calculation

Fix any nonempty finite list S of positive odd integers and define

\[
 P(Z)=\prod_{j\in S}(1+Z^j),\quad D=\deg P,\qquad
 T_{ab}=[Z^{2b-a}]P,\quad 0\le a,b\le D .
\]

For \(M_n=2^n-1\) and \(m_d=\#\{j\in S:d\mid j\}\),

\[
 \operatorname{tr}(T^n)
 =\frac1{M_n}\sum_{d\mid M_n}\varphi(d)2^{n m_d}.
\]

Indeed, the trace enumerates closed carry chains \(a_i+j_i=2a_{i+1}\), where \(j_i\) has weight \([Z^{j_i}]P\). The weighted digit sum \(\sum 2^i j_i\) equals \(M_n a_0\). Conversely, divisibility of this sum gives the unique carries by taking all cyclic rotations and dividing by \(M_n\). Each rotation stays between zero and \(DM_n\) and is divisible by \(M_n\), since 2 is invertible modulo \(M_n\).

The roots-of-unity filter for the sum uses \(\prod_{i=0}^{n-1}P(Z^{2^i})\). At a root of order \(d\mid M_n\), each j contributes \(\sum_{v=0}^{M_n} Z^{jv}\), equal to \(2^n\) if \(d\mid j\) and one otherwise. This proves the identity. Reducing it modulo \(2^n\) gives

\[
 \operatorname{tr}(T^n)-1\equiv C_n
 =\sum_{d\mid M_n,\ m_d>0}\varphi(d)\pmod{2^n}.
\]

For an odd prime p, every divisor of \(M_p\) is 1 modulo \(2p\). Thus \(S=\{1+2pk\le X:k\ge0\}\) gives exactly the divisors through X in the sum at \(n=p\). Since \(1\le C_p\le M_p\), the residue determines the whole count. The first increase from 1 identifies the smallest prime divisor. Several factors can contribute to the same total. For example, at p = 11, the sets \(\{1,23\}\) and \(\{1,23,89\}\) give 23 and 111. The second result is \(1+22+88\).

For \(n\ge3\) odd, the next bit has a shorter expression. Only \(d=r^e\) for primes \(r\equiv3\bmod4\) have \(\varphi(d)\equiv2\bmod4\). Odd order of 2 also forces \(r\equiv\pm1\bmod8\), leaving \(r\equiv7\bmod8\). Write \(h_d=\operatorname{ord}_d(2)\). Then

\[
 b(n)=\frac{\operatorname{tr}(T^n)-2}{2}\bmod2
 =\bigoplus_{\substack{r^e\mid j\text{ for some }j\in S\\
             r\text{ prime},\ r\equiv7\bmod8}} [h_{r^e}\mid n].
\]

Each distinct power is included once. This equals the second bit of \(\gcd(M_n,\operatorname{lcm}(S))\). A single bit can cancel multiple hits.

## Tests and cost

The matrix test computed 50 trace powers directly modulo \(2^{50}\), comparing with explicit sums over all \(M_n\) group elements. It includes repeated terms, overlapping divisors, and both odd and even indices. It also checked the count and the GCD bit.

For the archive I used the arithmetic divisibility test on the candidate terms. Each known k determined a block of width w, and I also included the adjacent block with its low block-index bit flipped. Blocks for the same p were pooled. The batch computation takes \(A=\prod_j j\), calculates \(\gcd(A,(2^p\bmod A)-1)\), then descends a product tree to distinguish whole-term divisors from partial matches. Each node product divides A, so the GCD is exact even with repeated prime factors across different terms. The comparison uses FLINT modular powers for each j. An additional Python integer pass independently checked every position. Timings cover the arithmetic including the product tree, excluding evidence loading, window construction and the independent pass. The archive run uses no large transfer matrix.

| Block width | Positions | Divisors | Separate CPU seconds, two runs | Batch CPU seconds, two runs |
|---:|---:|---:|---:|---:|
| 16 | 13,087 | 409 | 0.0187, 0.0182 | 0.0368, 0.0338 |
| 128 | 104,703 | 409 | 0.1455, 0.1392 | 0.5332, 0.5075 |
| 512 | 418,815 | 409 | 0.5510, 0.5566 | 3.1057, 3.2143 |

These are single-thread, low-priority local timings. The controls reach 138-bit factors. In the [archive planning model](../../cofactor/reuse/refresh-20261217/proof.md), a 50% chance of finding a prize-sized prime complement among 2,092 archived parents calls for removing factors through about 91,800 bits apiece. A full progression at this depth and \(2p<2^{32}\) has at least \(2^{91768}\) terms. Even a square-root block decomposition at this depth would have at least \(2^{45884}\) positions on its larger side. The archive method still requires testing and proving any proposed prime complement.

## One-bit recurrence for a fixed progression

At \(X=2^{91800}\), four fixed progressions admit a direct certificate that the sequence of bits \(b(n)\) over all odd n requires linear recurrence degree **at least \(2^{91771}\)** over \(\mathbb F_2\). This also holds along each progression \(n=Wt+c\) of odd indices with \(\gcd(W,c)=1\) and every prime divisor of W at most 1,000,000,007. This is an infinite sequence bound. The frequencies used here can disappear when restricted to primes. The [separate prime-input argument](principal_prime_period.md) addresses that restriction.

For each row choose a safe prime \(R=2s+1\equiv7\bmod8\), where \(s>1,000,000,007\), and the largest a for which \(R^a\mid j\) for some j in S. The test for support of d is \(d(d^{-1}\bmod 2p)\le X\) when d is invertible. The checks \(2^s=1\bmod R\) and \(2^s\ne1\bmod R^2\) give \(h=h_{R^a}=sR^{a-1}\) by prime-power lifting.

| p | R | a | All other possible m with a divisor of \(1+2mh\) shown in parentheses |
|---:|---:|---:|---|
| 332,268,407 | 2,169,224,207 | 2,959 | 35572529 (3) |
| 337,223,773 | 2,266,074,719 | 2,953 | 13 (5), 1905 (13) |
| 404,001,473 | 2,200,996,079 | 2,957 | 67192913 (3) |
| 1,000,000,007 | 2,200,996,079 | 2,957 | 1 (5119) |

For any other contributing \(r^e\) with \(h\mid h_{r^e}\), \(r\ne R\) implies \(R^{a-1}\mid r-1\). The inequality \((2R^{a-1}+1)^2>X\) forces \(e=1\). Thus \(r=1+2mh\equiv7\bmod8\) and some \(\ell\) satisfies \(r\ell\le X,\ r\ell\equiv1\bmod 2p\). Put \(K=\lfloor(X-1)/(2h)\rfloor\). Either m or \(\ell\) is at most \(\lfloor\sqrt K\rfloor\). For small m test the least eligible multiplier. For small odd \(\ell\) solve for m modulo p and check the remaining candidates above the split. Every candidate in the table is composite. The [replay](principal_factor_trace_rank.py) verifies this enumeration against 66 small exhaustive cases.

Over the algebraic closure of \(\mathbb F_2\) the indicator of divisibility by an odd h is the sum of the nth powers of all hth roots of unity. No other contributing order is divisible by h, so every primitive hth root survives. On a progression as above, periods sharing a factor with W disappear, and W permutes the roots of each surviving order. The \(\varphi(h)\) distinct primitive frequencies each require a root of the recurrence polynomial, by independence of distinct exponential sequences. In all four cases \(\varphi(h)\) has 91,772 bits.

The following scripts use Python 3.12, python-flint 0.9.0 and NumPy 2.5.5 from this directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_factor_trace.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_factor_trace_rank.py
~~~
