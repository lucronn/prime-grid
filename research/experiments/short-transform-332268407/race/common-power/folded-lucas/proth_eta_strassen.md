# A blocked product for exact interval decisions and fractional values

One Strassen product gives a group decision and identifies affected descendants by gcd alone. A second calculation can recover the whole [scaled fraction](proth_eta_fraction_bit.md), including when new primes occur several times in the product. Both calculations take the label product as input. On eight reduced Proth labels the group decision took 52 milliseconds. Recovering the fraction took another 24 milliseconds using square lifts. The width of the polynomial still grows exponentially with the cutoff in bits.

[Replay](proth_eta_strassen.py) · [Balanced polynomial construction](proth_shared.py) · [Harmonic identity](proth_eta_harmonic.md)

## One group decision

Let \(X=2^a,\ Y=2^{a+d}<X^2,\ d\ge1,\ J=2^d-1\). The product \(P\) of the selected labels has no prime factor through \(X\). Set
\[
 T(z)=\prod_{X<r\le Y}(z+r),\quad A=T(0),\quad B=T'(0),\quad
 G=\gcd(P,A\bmod P).
\]
For every prime \(p\mid P\) with \(p\le Y\), the interval contains \(j_p=\lfloor Y/p\rfloor\) multiples of \(p\) and no multiple of \(p^2\). Thus \(v_p(G)=\min(v_p(P),j_p)\). Larger primes are absent. A child product \(P_0\mid P\) has a hit exactly when \(\gcd(P_0,G)>1\). This decision works for every allowed gap and is independent of any harmonic cancellation.

For interval length \(N=Y-X\) take \(w=\lceil\sqrt N\rceil\). Construct
\(F(z)=\prod_{i=1}^w(z+i)\) by balanced multiplication. Evaluate it at \(X+kw\) for \(0\le k<\lfloor N/w\rfloor\) with a multipoint remainder tree, then multiply the values and the fewer than \(w\) remaining terms. For \(B\) evaluate \(F'\) at the same points and combine blocks by the product rule. Monic remainders work modulo composites, even where differences between points are nonunits.

With fast polynomial arithmetic the blocked calculation uses \(\widetilde O(\sqrt N)\) ring operations. The initial ring has modulus \(P\). Each ring operation incurs big-integer costs, and the decision already suffices to remove all affected labels.

## Two ways to recover the exact phase

For \(S>0\) divisible by \(\operatorname{lcm}(1,\ldots,J)\), the [harmonic projection](proth_eta_reconstruct.md) gives
\[
 \theta=\left\{-S\frac{\binom{P^2-1}{Y}-1}{P^2}\right\}
 =\left\{\sum_{\substack{p\mid G\\p\ {\rm prime}}}
 \frac{S H_{j_p}}p\right\},\qquad H_j=\sum_{i=1}^j1/i .
\]
Braces denote fractional part. Under the size conditions of the scaled test the sum is at most \(1/4\). The empty group and \(G=1\) have phase zero.

**Single lift.** Evaluate \(A,B\) modulo \(G^{J+1}\). Set \(D=\gcd(A,G^J)\), taking the gcd with the computed residue. Since \(v_p(A)=j_p\le J\) for \(p\mid G\), \(D\) takes the full \(p\)-part of \(A\). Then
\[
 \theta=\frac{[S(GB/D)(A/D)^{-1}]_G}{G},
\]
where the brackets denote the least nonnegative residue. Each summand in \(B\) omits one factor, so \(D\mid GB\). Both divisions are exact and retain precision modulo \(G\) since \(D\mid G^J\). The remaining \(A/D\) is invertible modulo \(G\).

To verify the formula, write \(B/A=\sum_{X<r\le Y}1/r\). For a prime \(p\mid G\) the terms at its multiples sum to \(H_{j_p}/p\). The sets of multiples are disjoint by \(Y<X^2\). Terms with denominators coprime to \(G\) vanish modulo \(G\) after multiplication by \(G\). Scaling by \(S\) clears the harmonic denominators and gives the displayed residue.

**Square lifts.** Start with \(Q=G\). Process \(j=J,J-1,\ldots,1\) in order, restricting \(T\) to
\[
 I_j=(\lfloor Y/(j+1)\rfloor,\lfloor Y/j\rfloor],\qquad
 A_j=T_j(0),\quad B_j=T'_j(0).
\]
Compute \(g_j=\gcd(Q,A_j\bmod Q)\). All smaller crossing primes have already been removed from \(Q\). A prime \(p\in I_j\) occurs exactly once since \(2p>Y/j\). Therefore \(g_j\) is the squarefree product of the new primes in \(I_j\). For \(g_j>1\) compute \(A_j,B_j\bmod g_j^2\) and add
\[
 \frac{[(S H_j) B_j(A_j/g_j)^{-1}]_{g_j}}{g_j}
\]
to the phase modulo 1. The same derivative argument now gives weight \(SH_j\) on the unique occurrence of each prime. Replace \(Q\) by \(Q/\gcd(Q,g_j^j\bmod Q)\) to remove every power of these primes. Stop when \(Q=1\). The combined block widths are \(O(\sqrt Y(1+\log J))\) since \(|I_j|\le Y/(j(j+1))+1\) and \(J<\sqrt Y\).

**Child values.** For a reduced phase \(u/v\), \(v\) is squarefree. Its factors are exactly the primes with \(p\nmid SH_{j_p}\). For \(E=\gcd(P_0,v)>1\), the child phase is
\[
 \theta_0=\frac{[u(v/E)^{-1}]_E}{E}.
\]
Multiplying the parent sum by \(v\) makes every excluded term vanish modulo \(E\). For \(E=1\) the child phase is zero. This projection needs only \(P_0\bmod v\). A phase computed to limited precision generally loses the denominator required here.

## Measurements and limits

The replay checked 316 blocked products and derivatives against ordinary integer sums and products over composite rings. It compared both lifts with 90 exact binomials, including 84 hits and 40 gcds containing a repeated prime. The sum lay within \(1/4\) for 38 cases. All 486 child projections including empty groups agreed with direct rational sums.

The timing inputs are reduced progressions \(1+2^m(2+3t)\) chosen to include all multiplicities \(1,\ldots,J\) among the interval terms. FLINT factored the individual labels independently after the timed calls. The timings are one low-priority single-threaded run. The two phase columns give alternative costs after the initial gcd.

| \(m,a,d\) | Labels | \(P\) bits | Terms | Width | \(G\) bits | \(G^{J+1}\) bits | Gcd pass | Single lift | Square lifts |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 35,14,2 | 4 | 163 | 49,152 | 222 | 44 | 176 | 4.33 ms | 4.97 ms | 3.06 ms |
| 55,18,3 | 8 | 506 | 1,835,008 | 1,355 | 153 | 1,222 | 51.97 ms | 205.09 ms | 24.49 ms |

The smaller group had three affected labels and three distinct new primes. The larger had seven affected labels and eight primes. A serial Python modular product and gcd took 5.96 ms on the smaller interval. These measurements concern reduced inputs. The [production sieve](proth_eta_band34.md) uses a different native algorithm sharing the prime loop over all labels.

At \(34\to35\) the width is 131,072. At that first step the exact positive block values fit in \(35\cdot131072\) bits apiece. Holding them all as ordinary integers takes roughly 73–75 GB of packed payload. A vector of residues stored at the full 332,192,835-bit label bound would occupy 5.44 TB, or 2.39 PB at the bound for a 439-label group. These sizes depend on representation and scheduling. For a stage ending at depth 166,096,418, \(N\ge 2^{166096417}\) forces \(w>2^{83048208}\) in this implementation. The square-root reduction in interval length still leaves the final stages infeasible.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_strassen.py
~~~
