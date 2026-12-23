# Counting and locating prime labels with two integer sums

Let \(M\) be the product of any subset of the [6,072,399 screened octic candidates](grid_octic_strips.md). Two integer sums have an exact difference of 2-adic valuations equal to the number of prime labels in that subset. With a single hit, **27 bits of the normalized ratio** identify its position on the original grid. A wider setting recovers the polynomial of up to 398 hits at once.

The [replay](grid_octic_weighted.py) checks the two sums on smaller inputs. The known implementation visits exponentially many coprime triples on the full grid. The short output is useful only if the sums can be obtained much more cheaply. The [frequency method](grid_octic_frequency.md) is a separate way of measuring the count with ordinary divisors.

## The two sums

A unitary divisor \(u\parallel b\) is a positive divisor with \(\gcd(u,b/u)=1\). Let \(U(b)\) count these, including 1 and \(b\) when distinct. Let \(\chi(a)=(a/7)\) be the Legendre symbol. For a positive integer \(L\) define
\[
 B_L(M)=\sum_{\substack{abc=M\\ a,b,c\ {\rm pairwise\ coprime}}}
             \chi(a)a\,U(b)^L
       =\prod_{p^e\parallel M}\big(1+\chi(p)^e p^e+2^L\big).
\]
The equality holds because each maximal prime power is assigned wholly to one of the three positions, and \(U(b)=2^{\omega(b)}\) with \(\omega\) counting distinct prime divisors. Equivalently the sum over \(a\parallel M\) has weight \(\chi(a)a(1+2^L)^{\omega(M/a)}\).

Use the [gap for proper divisors](grid_octic_row.md#a-gap-in-the-orders-of-the-divisors),
\[
 k=3R+3=124572225,\quad h=110730944,\quad k-h=13841281.
\]
For any prime \(p\) from a composite label, both \(\nu_2(p-1)\) and \(\nu_2(p+1)\) are below \(h\). For even \(e\) the valuation of \(1+\chi(p)^e p^e\) is one. For odd \(e\) it equals \(\nu_2(1+\chi(p)p)\), also below \(h\). This covers arbitrary sharing between labels. A prime label \(p=N_v\) occurs just once and satisfies \(\chi(p)=-1\). Its local constant is
\[
 1-N_v=2^k D_v,\qquad D_v\equiv v^3\bmod 2^{R-2}
\]
by expansion of the octic. In particular \(D_v\) is odd.

Choose an integer \(b\ge1\) with \(b<k-h\) and take \(L=k-b\). On comparing \(B_L\) with \(B_{L-1}\), every component from a composite leaves the same valuation. A prime label contributes \(L\) and \(L-1\), respectively. Thus the count \(m\) and odd ratio \(Z\) satisfy
\[
 m=\nu_2(B_L)-\nu_2(B_{L-1}),\qquad
 Z=\frac{B_L}{2^m B_{L-1}}
 \equiv\frac{P(2^b)}{P(2^{b+1})}\pmod{2^{k-b-h}},\qquad
 P(X)=\prod_{N_v\ {\rm prime}}(1+v^3 X).
\]
Indeed the ratio for a composite component with constant \(c\) differs from one by \(2^{L-1}/(c+2^{L-1})\), of valuation at least \(L-h\). For a prime component remove the common powers of two before replacing \(D_v\) by \(v^3\). The replacement error has valuation at least \(b+R-2>k-b-h\). All divisions in the resulting congruence use odd denominators.

## Reading the labels

* **One hit.** With \(b=1\), \(Z\equiv(1+2v^3)/(1+4v^3)\bmod 2^{27}\). Therefore \(v^3\equiv ((1-Z)/2)/(2Z-1)\bmod2^{26}\). Cubing is invertible on odd residues, with inverse exponent \(3^{-1}\bmod 2^{24}\). Then \((v-134217731)/2\equiv7j\bmod2^{25}\). There is only one possible grid index \(0\le j<28758602<2^{25}\). This is a count plus 27 bits, not a calculation of the two sums to just 27 bits. Their common low zeros must first be removed.
* **Arbitrary count.** With \(b=108\), \((1-Z)/2^{108}\bmod 2^{108}\) gives the sum of the cubes of the prime labels. The [full-grid block bound](grid_octic_powers.md#an-aggregate-with-a-small-exact-output) shows this sum is strictly below \(2^{108}\). Regardless of the count, at most 23 further subset counts suffice to isolate one hit by bisection.
* **Several labels at once.** For a chosen capacity \(s\), take \(b=87(s-1)+23,\ f=87s\). If \(1\le m\le s\), the coefficient \(c_j=[X^j]P\) for \(1\le j<m\) is below \(2^b\), since \(\binom m j\le m^{m-j}\), \(m<2^{23}\), \(v^3<2^{87}\). The last coefficient is below \(2^f\). Use the first \(mb+f\) bits of \(Z\). In the identity
\[
 0\equiv Z-1+\sum_{j=1}^m (2^j Z-1)c_j 2^{bj}\pmod{2^{mb+f}},
\]
each multiplier \(2^j Z-1\) is odd. Subtract the already known lower terms from the opposite side, divide out the power \(2^{bj}\), and solve for \(c_j\) modulo \(2^b\), using \(2^f\) at the last step. Factoring this small polynomial over the rationals gives the \(1+v^3X\) factors. Each coefficient yields its label by an ordinary integer cube root.

For \(s=398\) the required \((s+1)b+f=13824864\) fits the gap, while this choice at 399 exceeds it. The bound is for the specific packing rule. At 398 hits the normalized ratio needs 13,790,302 low bits. Arithmetic on the original sums can require much more precision.

## Checks and costs

1. Direct scans of all possible divisors through the square root, followed by coprime triple sums, handled \(F(4),F(-24),F(32)\). The counts were 1, 0 and 1.
2. Using the [two scaled batches](grid_octic_row.py) at \(R=93,3\), the replay evaluated 55,328 coprime triples in 48 subsets. It verified the full sums against the independent product formula and the counts against primality checks. The second batch includes both a repeated factor and a shared factor. In the first batch the composite local valuations are at most three. With \(b=32\), all cube sums agreed exactly.
3. At \(R=270\) the replay certified the three prime candidates with labels **627, 2797 and 5793** by both the Euler criterion and FLINT. The test multiplied them by \(97^2\) to include an additional repeated component. With \(b=80\) and a 104-bit final slot, 344 bits of the odd ratio recovered all three labels, using \(2b+104\le R-2\). A uniform 64-bit slot had truncated the larger coefficients. These primes have 2,240 to 2,265 bits.
4. A synthetic decoding check packed 16 labels at the upper end of the actual range and recovered them exactly. It also checked single-hit decoding near both endpoints and inside the grid. These are arithmetic controls with specified hits. The prime statuses of the prize-size inputs remain open.

The cost of explicitly enumerating the triples is \(3^{\omega(M)}\). For the full grid the [distinct-prime lower bound](grid_octic_frequency_noise.md#factors-and-phases) gives \(\omega(M)\ge6072188\). This eliminates direct enumeration as a practical method. The replay uses one low-priority thread with Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.

~~~sh
python -B grid_octic_weighted.py
~~~
