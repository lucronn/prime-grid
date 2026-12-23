# A shared trace for counting and locating primes

A **58-bit** weighted trace determines the exact number of prime labels in the [exponent window](principal_window.md) and locates a hit when there is just one. A **115-bit** version locates a prime deterministically using at most \(1+\lfloor\log_2 c\rfloor\) interval queries when there are \(c>0\) hits. A single query certifies an empty interval. The proof of a recovered prime can use the usual base-three Proth test.

The trace has a geometric sum with logarithmically many matrix operations. The matrix dimension is prohibitive. Arithmetic evaluation one column at a time gave the right answer for 3,773 scaled label occurrences, including 239 prime occurrences. In the largest timed comparison it cost about 1.6 times as much as direct Proth testing. A separate [diffusion and cancellation experiment](principal_transfer_diffusion.md) tests a route to a faster scalar evaluation.

[Matrix replay, count, locator and timings](principal_transfer.py) · [Independent odd modulus calculation](principal_transfer_projection.py)

## Two orientations of one digit calculation

Take odd \(A\ge3\), odd \(T\in[A,3A-2]\), and labels \(m=A+2i\) through T. Write \(B_m=5\cdot2^m,\ N_m=B_m+1,\ E_j=5\cdot2^j\). For positive E put \(L=3^E-1\). A row of radix b acts on the E ternary digits of \(0\le x\le L\) by the rule
\[
 b\,a+c=a'+3c',\qquad 0\le a,a'<3,\quad0\le c,c'<b .
\]
Use the final carry as the initial carry. Summing the digit equations with their place values gives the row matrix
\[
 T_b(x,y)=[y=bx-Lc\text{ for some }0\le c<b],\qquad 0\le y\le L .
\]
Both representations of zero, the all-zero and all-two words, are included. The product of two rows gives \(T_bT_d=T_{bd}\) by the unique mixed-radix carry \(dc_b+c_d\). The complement \(J(x)=L-x\) commutes with each row. Neither endpoint contributes to the trace with J. The remaining solutions to \(B_m x=-x\bmod L\) give
\[
 \operatorname{Tr}(JT_5T_2^m)=\gcd(N_m,L)-1.
\]

Read the digits by columns instead. Stack m binary rows and one radix-five row. Encode the input and output carries in their mixed radices as \(0\le C,C'<B_m\). A ternary input a leaves as \(2-a\) because of the complement. Hence
\[
 3(C'+1)=(B_m+1)a+C+1.
\]
The column permutation on \(C+1=1,\ldots,B_m\) is multiplication by \(3^{-1}\bmod N_m\). Its E-th power has the same trace. The row version shares the operators across m, while the column version uses the same small local gate across E.

## Reading the weighted result

Subtract the trace at \(E_{A-1}\) from that at \(E_T\). For a composite label the two gcds agree. Indeed the extra factors in the upper power have all odd prime divisors \(1\bmod2^A\), impossible for a composite label by the [two-factor bound](principal_window.md). For a prime label, 3 is a nonsquare, its order has two-part \(2^m\), and the gcds are 1 and \(N_m\). Thus the difference is precisely \(B_m[N_m\text{ prime}]\).

Choose \(D=3^{18}\) or \(3^{36}\) and work modulo \(D^2\). Put \(w=(1+D)/4\) in that ring and \(n=(T-A)/2+1\). For each E use
\[
 U_E=\operatorname{Tr}\left(JT_5T_2^A
                    \sum_{i=0}^{n-1}(wT_2^2)^i\right).
\]
For \(P=Z^h,\ S=\sum_{i<h}Z^i\), doubling the length gives \(P^2,\ S+PS\), without dividing by \(1-Z\). Appending a term uses the current power and one multiplication by Z. The normalized answer is
\[
 \frac{U_{E_T}-U_{E_{A-1}}}{5\cdot2^A}
   =\sum_{i:\ N_{A+2i}\ {\rm prime}}(1+D)^i
   =c+D\sum_{i:\ N_{A+2i}\ {\rm prime}}i \pmod {D^2}.
\]
For \(A=332192807\), \(n\le A<3^{18}\) and the sum of all possible indices is below \(3^{36}\). The smaller choice always gives c exactly and the sum modulo \(3^{18}\). The larger gives both integers exactly. These are sizes of answers. The row matrices have dimension \(3^{E_j}\).

For multiple hits, split immediately after the floor of their mean index. Distinct indices imply a hit on each side. Query the left side, obtaining the other by subtraction, and keep the side with fewer hits. When moving to a subinterval starting at global index l, add \(lc\) to its local sum. Each round at least halves the number of hits. When only one remains, its index equals the sum.

## Validation and cost

* Explicit row matrices passed 95 fixed-point checks and 36 weighted sums. A separate column implementation built both orders of the radix-five row and checked 84 powers. An independent replay also reproduced the trace differences across 98 batches.
* The arithmetic checks compared the trace differences with direct Proth powers and FLINT primality for odd A through 99 using both \(2A-1\) and \(3A-2\) as endpoints. The 115-bit locator used at most three queries on 24 actual small windows. In 55 synthetic target-length tests with zero through 512 hits it used at most nine queries. A synthetic case marking all 332,192,807 labels used 29. Synthetic tests exercise the decoder only.
* The table gives single low-priority CPU runs in milliseconds. The trace implementation computes two endpoints along one power chain **per label** and accumulates the 58-bit answer. The product method uses a single chain modulo the product of all labels. The direct column reports the ordinary individual primality checks.

| A | Weighted trace | Direct Proth | Product gcd |
|---:|---:|---:|---:|
| 31 | 0.065 | 0.037 | 0.171 |
| 63 | 0.333 | 0.189 | 1.404 |
| 127 | 1.816 | 1.067 | 21.169 |
| 191 | 5.630 | 3.507 | 97.733 |

## What must be compressed

The column implementation uses one large power per label. The full row matrix is larger still. Even the mask of accepted ternary words after cancellation has exponential rank whenever a prime is present.

To see this, write \(L=3^{E_T}-1,\ L_0=3^{E_{A-1}}-1\). Embed the shorter words into the longer ones by \(x\mapsto xL/L_0\), repeating digits. The accepted positions for each gcd g are \(kL/g,\ 0<k<g\). Composites cancel completely and prime labels leave all positions \(kL/N_m\). Split the words into low and high parts with radices R and S, both powers of three larger than \((\max N_m)^2\). Distinct fractions \(k/N_m\) differ by at least \(1/(\max N_m)^2\), so their high digits are distinct. Their low digits are \(-k/N_m\bmod R\). Coincidence would force the cross-difference to vanish since its magnitude is below R. Thus the nonzero entries of the reshaped mask occupy distinct rows and columns. Its rank over any field preserving the nonzero weights is exactly \(\sum_{\rm hits}5\cdot2^m\).

This leaves open a calculation that goes directly to the scalar without preserving the mask. The [shift and diffusion checks](principal_transfer_diffusion.md) address that possibility for two classes of scalar methods.
