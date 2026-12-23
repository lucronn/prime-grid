# All 26 adjacent primality bits from one product

One 26-bit word on a product of [scalar grid](grid_gaussian_scalar.md) labels recovers **every prime flag** in a strip of 26 consecutive columns. Two fixed decoder keys work across the grid. Direct evaluation on even the smallest full strip takes more than \(2^{8,637,014,060}\) square visits. The missing step is an efficient way to produce the word. [Replay](grid_gaussian_scalar_reciprocal.py)

This extends the [single-label quadratic XOR](principal_xor.md) to a product, using the multiplier 3. It exploits the exact spacing of column leading bits and coprimality within each strip. The product can have either Jacobi sign and repeated prime factors. The decoder needs no bound on the number of prime labels.

## A word on any odd product coprime to three

Let \(P\) be the product. Write \([z]_P\) for the least nonnegative residue. Define \(W(r)=r\mathbin{\mathrm{XOR}}(r-1)\), using all ones when \(r=0\). Bit j of W indicates divisibility by \(2^j\). Form
\[
 C(P)=\bigoplus_{x=1}^{(P-1)/2}
 \left(W([x^2]_P)\oplus W([3x^2]_P)\right).
\]
Every bit above bit zero agrees with
\[
 \bigoplus_{\substack{p^e\parallel P\\p=5,7\bmod12}}
 \ \bigoplus_{i=1}^e p^i.
\]

For a nonzero residue r of additive order \(d=P/\gcd(P,r)\), consider solutions of \(u x^2=r\bmod P\) for \(u=1,3\). In a prime-power component \(p^e\parallel P\) with \(p\nmid d\), each count is \(p^{\lfloor e/2\rfloor}\), odd. If \(p^i\parallel d\), then \(v_p(r)=e-i\) must be even. After dividing out this power, a square unit gives \(2p^{(e-i)/2}\) roots, otherwise none. Restricting x to the half interval divides the total count by two. Odd combined parity requires \(d=p^i\), even \(e-i\), and \((3/p)=-1\).

Equivalently, for each such inert p use all subgroups of orders \(p,p^2,\ldots,p^e\). An r of order \(p^i\) occurs \(e-i+1\) times. Omit zero throughout, since the two square lists have the same multiplicity at zero. The nonzero elements of the subgroup of order \(p^i\) are \(kP/p^i\) for \(1\le k<p^i\). The step is odd. For \(j>0\) the number divisible by \(2^j\) is \(\lfloor p^i/2^j\rfloor\), proving the XOR formula. This proof also covers a product with Jacobi sign \(+1\).

## Why the grid decodes

At fixed t, put \(U=2^s W c_t u_t\) in the scalar grid notation. The labels have
\[
 N_h=1+U(1+3\cdot2^{24+h}).
\]
If a prime divides labels at \(h>g\), it divides \(2^{h-g}-1\), since it divides neither \(6U\) nor any power of two. All prime divisors exceed \(2^{26}\). Thus 26 adjacent labels are pairwise coprime.

Take a strip starting at a and containing \(w\le26\) columns. Write \(\epsilon=\operatorname{popcount}(t)\bmod2\) and
\[
 b=332192836+328t+24\epsilon+a,\qquad
 K_0=51115501,\quad K_1=51115504.
\]
For \(0\le j<w\) the label satisfies
\[
 \left\lfloor N_{a+j}/2^b\right\rfloor
 =K_\epsilon\mathbin{\mathrm{>>}}(25-j)=k_j,\qquad
 2^j\le k_j<2^{j+1}.
\]
In particular \(N_{a+j}<2^{b+26}\). For a composite label every prime-power divisor is proper by the scalar grid's power exclusion. Its complementary factor exceeds \(2^{26}\), so the prime power is below \(2^b\). Coprimality between columns ensures those powers never accumulate across labels. Each prime label is 5 modulo 12, so contributes its own value.

Consequently the w bits of \(C(P)\) starting at b are precisely the XOR of \(k_j\) over prime columns. Read the highest bit. If set, mark that column and XOR its key away. Repeat down the strip. These w bits distinguish all \(2^w\) possible masks. Each of 32,768 rows splits into nine strips of 26 and a final strip of 22.

### Certifying the keys

Put \(D=96805592+24\epsilon\), \(A=3\cdot2^{24}W c_t/2^D\). Exact integer arithmetic gives \(\lfloor2^{63}A\rfloor=14050522075487699562\) or \(14050522912964076780\), respectively. Since \(1\le u_t/2^{328t}<1+2^{-327}\), the scaled label lies between
\[
 2^j A\quad\text{and}\quad
 (2^j+1/(3\cdot2^{24}))A+2^{-63}.
\]
The upper bound uses \(a\ge0\) and absorbs the row excess and last +1. Using the lower and upper 64-bit bounds on A gives identical floors at all 52 choices of parity and j.

## Checks and cost

The direct XOR agreed with the prime-power formula on all 1,364 odd inputs from 5 through 4,095 coprime to three. Six reduced strips used \(N_h=1+4W(1+3\cdot2^{1+h})\) with the necessary size and coprimality inequalities checked separately. The decoder agreed with FLINT in every case. Bit zero in each mask corresponds to the first label.

| Labels | Input word | Decoded mask |
|---|---:|---:|
| 29, 53, 101 | 4 | 7 |
| 773, 1541 | 1 | 1 |
| 197, 365 | 1 | 1 |
| 365, 677 | 2 | 2 |
| 869, 1613 | 3 | 2 |
| 1901, 3725 | 1 | 1 |

The final product includes \(3725=5^2\cdot149\). Its 3,540,612 visits took about 16 ms. At full size \(\log_2 P>26\cdot332192836+\sum_{j=0}^{25}j=8637014061\) in any full strip. The lower bound on direct enumeration follows. Computing only the high bits by another method remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar_reciprocal.py
~~~
