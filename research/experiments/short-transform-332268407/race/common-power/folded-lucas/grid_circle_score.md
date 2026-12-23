# A single coefficient for each prime pixel

A single nonnegative count recovered all **829 primes among 5,461 diagonal pixels** and matched direct Proth tests at **13,440** more positions. The direct test took about one tenth the CPU time on the diagonal. Explicit extraction still has exponential cost in the exponent. This result reduces the number of outputs needed from the [two-coefficient construction](grid_circle_sections.md).

[Replay](grid_circle_score.py) · [The visual diagonal](grid_circle_overlay.md) · [One-bit screen for a new random offset](grid_circle_offset.md)

## Decision rule

Use the [original progression](proth_eta.md)
\[
 n=1+(2+3t)2^m,\qquad 0\le t<T,\qquad N=1+(3T-1)2^m.
\]
Here \(m=332192807,\ T=2^{26}\). All entries are 17 modulo 24, so all are odd nonsquares. Form
\[
 F(z)=\left(\sum_{\substack{a\ge0\\(2a+1)^2\le2N}}z^{a(a+1)/2}\right)
 \left(\sum_{\substack{j>0\\16j^2\le N}}2z^{2j^2}
 +\sum_{\substack{j>0\\8j^2\le N}}(3z^{j^2}+2z^{-j^2})\right).
\]
Set \(P_0=1,P_1=3,P_{i+2}=6P_{i+1}-P_i,\ c_i=(P_i+1)/2\).
The first few \(c_i\) are \(1,2,9,50,289\). Then
\[
 S=[z^{(n-1)/8}]F,\qquad k=\max\{i:(c_i-1)n\le N\},
 \qquad n\text{ prime}\iff S\in\{5+2k,7+2k\}.
\]

Write \(x=2a+1\). The three contributions to the coefficient are \(2A+3B+2R\). A counts positive solutions of \(x^2+y^2=n\) with x odd. B counts positive solutions of \(x^2+2y^2=n\). R counts positive solutions of \(x^2-2y^2=n\) with \(2y^2\le N\). The last cap implies \(x^2\le2N\). Reducing the norms modulo eight forces y to be divisible by 4, 2 and 2, respectively.

Let C count real solutions with \(2y^2\le n\). In the [unit interval proof](grid_circle_sections.md), each real orbit contributes exactly one point between \(c_i n\) and \(c_{i+1} n\) in the coordinate \(x^2\). The new cap is \(x^2\le N+n\), giving \(kC\le R\le(k+1)C\). Since \(n\le N\), we have \(k\ge1\).

For prime n, all three fields split, giving \(A=B=C=1\) and one of the two specified scores. Conversely, an accepted score is odd, so B is odd. The ideal count for \(2B\) is zero if an inert prime has odd exponent. Otherwise it is the product of \(e+1\) over split prime powers. Therefore exactly one prime p has odd exponent, and its exponent is 1 modulo 4. The other factors are squares. Hence \(p\equiv n\equiv1\bmod8\), so p splits in all three fields and A, B, C are all positive odd integers.

If n is composite, raising the exponent of p above one brings all three counts to at least three. Any other prime factor has even exponent and splits in at least one field since the three splitting signs multiply to one. At least one count then reaches three. The excess above \(5+2k\) is at least \(4,6\) or \(4k\), respectively. All exceed the allowed excess of two.

## Saturation and ordinary residues

The full index range has \(1\le k\le11\). After the [sixteen-layer screen](grid_straight_runs.md), the distribution is

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Eligible | 4,191,320 | 501,533 | 81,026 | 13,706 | 2,366 | 442 | 72 | 10 | 4 |

The integer threshold for \(i\ge2\) is \(2+3t\le\lfloor(3T-2)/(c_i-1)\rfloor\) through the first failure. This follows by expanding both sides of \((c_i-1)n\le N\). The extra constant \(c_i-2\) is positive and smaller than \(2^m\).

All operations in a direct nonnegative convolution can saturate at 30 for the full range, or 26 for these eligible labels. Reducing modulo 32 instead can give a false hit. At \(m=29,\ T=40000,\ t=2136\),
\[
 n=3441342545921=7^6\cdot29250929,\quad k=2,\quad
 (A,B,C,R)=(1,1,7,18),\quad S=41\equiv9\bmod32.
\]
The replay checks the factorization and directly counts the real points for this example.

For ordinary modular convolution, a single random prime also works as a screen. First fix the eligible list. Then draw a prime uniformly from \((2^{127},2^{128})\). Every remaining label has all prime factors above \(2^{34}\), so the count with multiplicity satisfies \(\Omega(n)\le\lfloor(m+28)/34\rfloor=9770377\). Each of A, B, C is at most \(\tau(n)/2\), hence
\[
 S\le14.5\,\tau(n)<2^{\Omega(n)+4}.
\]
Each nonzero difference between S and a target has absolute value below \(2^{9770377+4}\). It has at most \((9770377+4)/127\) distinct prime divisors in the interval. The [Rosser–Schoenfeld bounds, Theorem 1](https://doi.org/10.1215/ijm/1255631807) give at least \(2^{128}/(2\cdot128)\) primes there since \(1-1.25506\cdot64/127>\log(2)/2\). Summing over both targets and all 4,790,479 labels bounds the probability of any false modular pass by \(5.546\times10^{-25}<2^{-80}\). Every prime passes for every modulus. Final verification uses the base-three Proth test.

## Sparse extraction

For \(d=1,2,-2\), choose \(b\ge3,\ 2b\le m\), \(M=2^b,\ H=M/2\). Allow signed \(x\equiv1\bmod4\) and fold the sign of y so its residue s lies in \([0,H]\). When \(s=0,H\) take only positive y. Enumerate
\[
 (r,s)=\frac{(1-dw^2,2w)}{1+dw^2}\bmod M,\quad 0\le w<H,
\]
taking even w for \(d=1\). Differences of s have 2-adic valuation \(1+\nu_2(w-w')\) before reduction since \(1-dww'\) is odd. Thus every permitted s occurs once. The unique \(r\equiv1\bmod4\) satisfies \(r^2+ds^2\equiv1\bmod2M\). As in the [circle sweep](grid_octic_circle.md), with \(x=r+Ma,\ y=s+Mj\), the congruence modulo \(M^2\) is
\[
 a\equiv -dsr^{-1}j + \frac{1-r^2-ds^2}{2M}r^{-1}\pmod H .
\]
There are \(5M/8+3\) rows across the three forms. A modular minimum search skips empty intervals within each row. Test the exact norm for every emitted point and add its weight if it belongs to the progression. Even the first form has the exponential row or point cost of the circle sweep at prize size.

A dense Laurent multiplication agreed with factored ideal counts and direct real enumeration on 4,749 coefficient checks. Every admissible cut on two small progressions matched the dense product. The following single-thread CPU times are in seconds. The first row also matches the viewer's prime mask byte for byte.

| m | Positions | b | Prime flags | Rows | Points | Score | Direct Proth |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 5,461 | 7 | 829 | 83 | 144,225 | 0.04284 | 0.00412 |
| 19 | 128 | 9 | 26 | 323 | 3,407 | 0.00344 | 0.00007 |
| 25 | 1,024 | 12 | 128 | 2,563 | 27,111 | 0.04616 | 0.00162 |
| 31 | 4,096 | 15 | 399 | 20,483 | 108,530 | 0.20650 | 0.00936 |
| 35 | 8,192 | 17 | 761 | 81,923 | 217,227 | 0.60604 | 0.02159 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_score.py
~~~
