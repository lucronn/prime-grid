# Fixed-base relations for a shared Proth power

On the [dense grid](grid_parallel_pelldiskmiddense.md), a degree-four
relation at every ordinary base-three squaring could fit a one-year
write budget only if **more than 98.3933%** of the selected modulus's
logarithmic size comes from an explicit exceptional integer. A short
window of those relations would also identify a list of at most
**147,119** candidates containing every selected prime. Both statements
charge five dense coefficient slots per state. The actual exceptional
share and the cost of obtaining such relations are unknown.

A deterministic variant with one multiplication by three every 32
steps eliminates the exception. For this variant the same writes cost
**over 42.97 years** for the prefix alone, even granting free arithmetic.

[Replay](grid_parallel_pelldiskmiddensefixedpower.py) ·
[Randomized-base analysis](grid_parallel_pelldiskmiddensejointtest.md)

## Setting

Use \(q=332192812,\ N_j=1+(1+30j)2^q,\ 0\le j<2^{27}\).
Let L be the least common multiple of any subset of at least
9,156,169 [screened labels](grid_parallel_pelldiskmiddensereuse.md).
All their prime divisors exceed 71,582,789. As in the
[shared-power bound](grid_parallel_pelldiskmiddensejointtest.md#a-large-part-of-l-avoids-short-orders),
a common prime divides the position difference and occurs in at most
two labels with only one shared layer. Thus
\[
 \log_2 L>B=9156169q-27\cdot2^{27}=3041609903378572.
\]
Set \(s=83066437\). The [divisor exclusion](suffix.md#divisor-exclusion)
applies with multiplier width 32 and descent length 1,139 since
\(q=1\bmod3\). The degree-four terminal test needs \(s+1\) squarings.
Analyze just its input prefix, the \(T=q-s-1=249126374\) states starting
at \(t=0\). This same prefix length is used at each degree cap below.

At each state x, supply a nonzero integer polynomial \(F_t\) of degree
at most D with \(F_t(x)=0\bmod L\). Its largest coefficient has magnitude
bit length \(h_t\). Charge either \(h_t\) or \((D+1)h_t\) written bits.
A 365-day year at 320 GB/s provides \(A=80732160000000000000\) bits.
The bounds concern explicit per-state relations. Skipping states or
calculating a terminal relation directly remains open.

## Ordinary powers

Let \(y_t=3^{2^t}\bmod L\). Define
\[
 U_D=\operatorname{lcm}\{m\ge1:m\text{ odd},\ \varphi(m)\le D\},
 \qquad E=(3^{2^{s-1}U_D}-1)^D .
\]
For degree four \(U_D=15\). For each prime p dividing L, all
cyclotomic factors in a single relation together consume at most
\(v_p(E)\) layers of p.

Indeed if \(p^a\mid\Phi_n(y_t)\) then the order of three modulo
\(p^a\) divides \(2^tn\). The odd part of n divides \(U_D\).
For a proper prime divisor of a label, \(v_2(p-1)<s\) by exclusion,
so the order also divides \(2^{s-1}U_D\). There are at most D
cyclotomic occurrences. At a prime label, three is a nonsquare since
the label is 5 modulo 12. Its order has two-part \(2^q\), too large
for either E or a cyclotomic occurrence in the prefix since
\(n\le2D^2\) by \(\varphi(n)^2\ge n/2\). The factor X is a unit
everywhere.

In a window of \(W=54+2\lceil\log_2 D\rceil\) states form C by
multiplying all absolute contents and all nonzero absolute resultants
\(\operatorname{Res}(f(X),g(X^2))\) between consecutive states,
including each pair of primitive irreducible occurrences other than
X and cyclotomic factors. If \(h_t+5<2^{49}\) throughout, then
\[
 L\mid CE,\qquad
 \log_2 C\le(3D+1)\sum h_t+(W-1)(D^2+15D).
\]

To see divisibility, reserve \(v_p(E)\) layers once per prime and
the sum of the content valuations across the window. At every state
the remaining layers fit among the eligible factors with capacities
\(v_p(f(y_t))\). Assign them separately at each state and follow
each layer across the window. Each zero resultant doubles the root's
absolute logarithmic height in bits. It starts
[above \(1/(16D^2)\)](grid_subset_relations.md#height-along-an-exact-path).
After \(W-1\) doublings it would exceed \(2^{49}\), impossible
since \(\log_2 M(F_t)\le h_t+5\) for Mahler measure M and \(D\le256\).
Every layer therefore crosses a nonzero resultant. Its p-adic
valuation covers all layers using that pair by the integral Bézout
identity. The size bound follows from the
[product over complex roots](grid_parallel_pelldiskmiddensejointtest.md#transport-between-relations).

Choose the cheapest of \(\lfloor T/W\rfloor\) disjoint windows.
Under a year of writes with b slots, the sum of the widths is at most
\(\lfloor A/(b\lfloor T/W\rfloor)\rfloor\), below the height threshold
for all rows. Substituting gives a cap H on \(\log_2 C\).
Since prime labels are coprime to E, each selected prime divides C.
At most \(\lfloor(H+27\cdot2^{27})/q\rfloor\) screened labels can
divide C by the same duplicate-layer bound. Also
\(\log_2\gcd(L,E)/\log_2 L>1-H/B\) for positive H.

| Degree | Slots | Window | Maximum labels dividing C | Minimum exceptional share |
|---:|---:|---:|---:|---:|
| 4 | 1 | 58 | 735,553 | 91.9666% |
| 4 | 5 | 58 | 147,119 | 98.3933% |
| 16 | 17 | 62 | 174,342 | 98.0960% |
| 32 | 33 | 64 | 183,527 | 97.9957% |
| 256 | 257 | 70 | 204,338 | 97.7684% |

The list requires constructing C and checking divisibility. Neither
operation has a demonstrated cheap implementation at prize size.

## Periodic quotient exponents

For a period w with \(d=2^w-1>D\), set
\[
 z_t=3^{\lfloor2^t/d\rfloor},\quad r_t=2^{t\bmod w},\quad
 a_t=\lfloor2r_t/d\rfloor.
\]
Then \(z_0=1,\ z_{t+1}=3^{a_t}z_t^2\) and
\(y_t=3^{r_t}z_t^d\) modulo L. The last identity recovers the
ordinary input using \(O(w)\) additional modular operations.

Include every primitive irreducible occurrence other than X and use
\(\operatorname{Res}(f(X),g(3^{a_t}X^2))\). A zero edge takes a
root \(\alpha_t\) to \(\alpha_{t+1}=3^{a_t}\alpha_t^2\).
Irreducibility makes this true for every conjugate. Along a path put
\(\beta_t=3^{r_t}\alpha_t^d\), so \(\beta_{t+1}=\beta_t^2\).
In the number field generated by the initial root, of degree \(n\le D\),
\[
 v_3(\operatorname{Norm}\beta_t)
 =nr_t+d\,v_3(\operatorname{Norm}\alpha_t)\ne0
\]
because \(r_t\) is coprime to d and \(0<n<d\).
After \(W-1\) edges the absolute valuation is at least \(2^{W-1}\).
Yet the norm of a root is a signed ratio of constant and leading
coefficients raised to the field extension degree. Both coefficients
have magnitude at most \(M(F_t)\) for each eligible factor. Thus the
absolute valuation is at most \(Dd(h_t+6)\). Taking
\(W=50+w+\lceil\log_2D\rceil\) precludes an all-zero path whenever
\(h_t+7<2^{49}\) throughout.

For factors of degrees i and j, the scaled product over complex roots
bounds the absolute resultant by \(4^{ij}M(f)^{2j}M(g)^i\).
The same layer count now gives \(L\mid C\) and
\[
 \sum h_t > \frac{B-(W-1)(2D^2+15D)}{3D+1}.
\]
An individual width hitting the threshold already exceeds this bound.
Multiply by \(\lfloor T/W\rfloor/A\) and the number of slots for the
following lower bounds in years, rounded down.

| Degree | Period | Window | Largest only | Dense slots |
|---:|---:|---:|---:|---:|
| 4 | 3 | 55 | 13.127 | 65.635 |
| 4 | 32 | 84 | 8.595 | 42.975 |
| 4 | 64 | 116 | 6.224 | 31.120 |
| 16 | 32 | 86 | 2.227 | 37.864 |
| 32 | 32 | 87 | 1.112 | 36.702 |
| 256 | 32 | 90 | 0.135 | 34.853 |

## Reduced controls

For \(q=20,24,\ldots,40\) and \(144,148,\ldots,204\), use the first
eight labels avoiding the primes through 127. Choose s by the simple
size condition \((2^s-1)^2>\max N_j\), which suffices since a
complementary divisor would have the same sign modulo \(2^s\).
The ordinary chain and periods 3 and 32 matched direct powering on
8,892 states. All 176 label decisions agreed with FLINT primality,
including 27 primes.

The replay built 54 full windows using reduced polynomial rows or
deliberately injected cyclotomic factors, with 506 zero resultant
edges. Twelve of 22 batches had \(\gcd(L,E)>1\). In ten injected
windows C alone missed part of L. All ordinary windows satisfied
\(L\mid CE\), all recoded windows satisfied \(L\mid C\), and every
prime label divided C in both schedules.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensefixedpower.py
~~~
