# Two rounds with three independently drawn lines

Two simultaneous parity queries choose one of three lines. A second
batch of 23 binary queries on that line locates a candidate. With an
extra screen through 107 on the chosen line, the success lower bound
is **50.1305%** including the final proof. With 24 queries in the
second batch, the unscreened version reaches **55.6688%**.

These are bounds for exact answers. The first batch needs ordinary
prefix parities, and the second needs parities on masks of addresses.
The cost of extracting the coefficients at full size remains open.
[Interval bounds and reduced replay](grid_order_new_theta36_axispilot.py)

| Total bits | Lines | Extra screen through | Positions per line | Total positions | Success above |
|---:|---:|---:|---:|---:|---:|
| 26 | 3 | none | 11,900,000 | 35,700,000 | 50.0236% |
| 26 | 3 | none | 16,777,216 | 50,331,648 | 55.6688% |
| 25 | 3 | 107 | 12,270,000 | 36,810,000 | 50.1305% |
| 25 | 3 | 191 | 11,900,000 | 35,700,000 | 50.1561% |
| 24 | 3 | 16,001 | 12,350,000 | 37,050,000 | 50.1544% |
| 23 | 3 | \(2^{28}\) | 12,350,000 | 37,050,000 | 50.0982% |
| 25 | 4 | 1,009 | 8,000,000 | 32,000,000 | 50.0692% |
| 25 | 5 | 65,536 | 6,150,000 | 30,750,000 | 50.0913% |

## What to query

Use the [long-stride sampling ranges](grid_order_new_theta36_axisprefix.md#sampling-and-decisions)
with \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+S/2\)
and \(K=\lceil X/S\rceil\). Share the fresh certified q. Draw an
independent pair \((A,B)\) for each line, uniform in
\([K,2K)\times[2K,3K)\). For \(0\le i<w\) the label and address are
\[
 n_i=r+S(A+iB), \qquad k_i=(n_i-13)/24=b+id,\qquad d=SB/24 .
\]
Over the binary field write \(P(t)=\prod_{j\ge1}(1-t^j)^{13}\).
Its [mark](grid_order_new_theta36_line.md#which-coefficient-to-read)
at \(k_i\) is one for every prime and certain primes times squares.

1. With g lines, query \([t^{k_{w-1}}]P(t)/(1+t^d)\) on each of
   the first \(g-1\) lines in parallel. This is the parity of all
   raw marks because \(0\le b<d\). Choose the first odd line, or
   the last line when all replies are even.
2. With a k-bit total budget set \(s=k-g+1\) and \(C=2^s\). On
   the chosen line only, remove labels divisible by a screening prime
   \(19<p\le Y\). This uses 20 extra primes at \(Y=107\). Without a
   screen retain all positions. If more than C remain, keep a uniform
   subset of size C. List their original indices in increasing order
   as \(i_0,\ldots,i_{m-1}\). Fail if empty.
3. Let \(T=k_{w-1}\). In parallel for \(0\le j<s\), read
   \[
   [t^T]P(t)\sum_{\substack{0\le h<m\\
                      \lfloor h/2^j\rfloor\ {\rm odd}}}t^{T-k_{i_h}}.
   \]
   The output word is the XOR of the zero-based ranks of retained marks.
   Fail if the word is at least m. Otherwise submit the label at that
   rank to the [order and discriminant proof](grid_radial_order_tree.md#certificate)
   using one independent uniform base. A singleton at rank zero works
   even though an empty set also gives zero.

The second batch in a screened run requires forming masks on retained
ranks. At width \(2^{24}\) without screening the j-th mask instead
uses the same elementary blocks of \(2^j\) consecutive positions,
alternating between excluded and included blocks.

## Coupling singleton success to multiple odd hits

Condition on good q. The lines are independent including their strides.
The [first and factorial moments](grid_order_new_theta36_axisprefix.md#one-shared-stride-and-ten-independent-starts)
give \(EJ\ge wa_-\) and \(E[J(J-1)]\le U_w\) for the prime count J on
one line. Set \(p=\Pr(J=1)\), \(t=\Pr(J\ge3\text{ odd})\) and
\(p_0=wa_--U_w\). The pointwise inequality
\[
 [J=1]-3[J\ge3\text{ odd}]\ge J-J(J-1)
\]
gives \(p\ge p_0+3t\). This accounts for two-prime lines, whose
parity sends the decision onward.

Let D bound the probability of dropping any prime in thinning a fresh
line. Use \(c=wf'\) for the expected number of composite marks and
\(c_Y\) for the expectation after screening. The default line supplies
the lower bound \(L_1=p_0-c_Y-D\), since every prime survives the
screen. For a preceding line, let L be the bound from all later lines.
With only prime marks and before thinning, the lower bound is
\(p+(1-p-t)L\). A singleton succeeds and every even count continues.

In all recurrences \(0\le L\le1/2\) before prepending a line. Each
composite mark can cost at most \(1-L\) in the following aggregate
accounting. On a singleton, one extra mark flips the answer to even
and the independent continuation still has value L. Two or more
extras cost at most one, covered by \(2(1-L)\). On an even line the
most at risk is L. An odd multiple-prime line already receives zero
credit. Charge D independently as an upper bound on any prime loss
on the current line. Consequently
\[
 L_{\rm next}\ge p+(1-p-t)L-c(1-L)-D
 \ge L+(p_0-c)(1-L)-D .
\]
The final step discards \((3-4L)t\ge0\). Iterate \(g-1\) times
starting from \(L_1\), then charge the global q and witness loss once.
The independent choice of B matters because the pair estimate is
averaged over B.

### Thinning and the default line

The [thinning calculation](grid_order_new_theta36_axisprefix.md#thinning-an-oversized-group)
applies to a fresh line even when the decision to screen depends on
its answer. Bound the unconditional risk on each line when reached.
With \(z\ge w\prod_{19<p\le Y}(1-1/p)/C\) and \(z\le1\), the loss is
\[
 D=wa_+G+\sqrt{(wa_++U_w)(z/C+2^{-700})}.
\]
For G use the smaller of the existing 100th-moment bound and a
bound on \(E(1-1/(zC_B))_+\), where
\(C_B=\prod_{19<p\le Y,\ p\mid B}p/(p-1)\).
For small screens \(1-1/C_B\le\sum_{19<p\le Y,\ p\mid B}1/p\)
gives \(G\le\sum_{19<p\le Y}1/p^2+2^{-800}\) after rounding.
The \(2^{28}\) screen uses the earlier 0.010641 alternative.
With no screen \(D=0\).

For the last line an extra mark \(n=p m^2\) survives only if every
prime divisor of m exceeds Y. In the
[shifted prime bound](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
sum over these m up to \(2^{47}\). Extending that positive sum gives
\[
 c_Y\le w\left[a_+(1+2^{-16})\left(
 \zeta(2)\prod_{p\le Y}(1-p^{-2})-1\right)+2^{-47}+2^{166096419-221243920}\right].
\]
The coefficient \(1+2^{-16}\) covers all relative error factors.
For \(Y=2^{28}\) use the upper bound \(1/Y\) for the parenthesis,
by summing over every integer \(m>Y\). Without a screen use \(c_Y=c\).

## Independent reduced checks

At \(W=6,\ q=257,\ X=2^{16},\ K=11\), the replay compared 90,593
dense Euler coefficients with direct prime-times-square enumeration.
Across 1,536 draws the native quadratic-form reader checked each
first-round parity. Masked Euler coefficients returned all 4,608
second-round bits in agreement with direct XORs of the marked ranks.
The cases included 323 defaults and 183 thinned lists. Of 1,475
proposals, 695 passed the base-two proof. FLINT plus the base-order
condition agreed on every proposal. These smaller labels have different
mark densities from the prize-size draws.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axispilot.py
~~~
