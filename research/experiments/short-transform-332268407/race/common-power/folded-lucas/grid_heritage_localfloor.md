# Two exact Bernoulli readouts without ordinary rounding of the input

One unsigned **134,217,728-bit** window of an integer modulo a Mersenne number recovers every prime position on the [127 grid](grid_heritage_binary.md). A second formula uses one extra bit of the unrounded 2-adic expansion of a Bernoulli difference. The second window starts beyond bit \(2^{466410566}\). An explicit signed sum or a short linear recurrence faces the bounds below. Producing either window by another method remains open.

On 11 reduced windows the two methods agreed with individual Proth tests and FLINT on every position, including four prime occurrences. Producing the exact Bernoulli inputs and reading the 2-adic residues took 0.951 CPU seconds in one run. Base-three Proth tests took 0.00010 seconds. [One-thread replay](grid_heritage_localfloor.py)

## The two inputs

Set
\[
 c=127,\quad L=332192803,\quad H=L+2^{27},\quad r=7,\quad
 m=c2^L,\quad n=c2^H,\quad X=\mathcal B_n-\mathcal B_m.
\]
Here r is the bit length of c. Write \(p_j=1+c2^j\). For the sums below use exactly the j with \(L<j<H\) and \(p_j\) prime. Set
\[
  S=\sum_j 1/p_j,\quad D=\prod_j p_j,\quad V=\sum_j 2^{H-j}.
\]
Between L and H there are no powers of two, and the odd exponents give multiples of three. By von Staudt–Clausen \(J=X+S\) is an integer. The reduced denominator of X is exactly D, as each distinct prime in the sum contributes a single pole. Also \(D\mid 2^n-1\), by Fermat's theorem and the known predecessors. V is even. Both methods recover V including the case with no hits.

**Cyclic integer.** Let \(M=2^n-1\) and use the Genocchi numbers \(G_k=2(1-2^k)\mathcal B_k\), which are integers by the same denominator theorem. Then
\[
 C=\left(\frac{G_n-(M/(2^m-1))G_m}{2}\right)\bmod M
   = ((1-2^n)X)\bmod M=M S .
\]
The numerator is even since \(MX\) is an integer. Read the unsigned word \(u=\lfloor C/2^{n-H-r}\rfloor\) of width \(H-L\). Only this slice of the residue is needed.

**Unrounded dyadic difference.** Put \(T=(H+r+1)n\), \(A=X\bmod 2^T\) in the range \([0,2^T)\) using the odd denominator of X. Read
\[
            \lfloor A/2^{T-H-r}\rfloor\bmod 2^{H-L+1}
\]
as a signed binary integer u. This asks for consecutive bits of a rational's 2-adic expansion, with no ordinary floor of a Bernoulli number. Since \(n\mid T\), the integer \(J+(2^T-1)S\) represents A. Thus \(A/2^T=S+X/2^T\bmod1\).

Both readers use the same small final operation
\[
                     V=2\left\lfloor\frac{cu+2^r}{2^{r+1}}\right\rfloor.
\]
To prove it, the geometric series at even exponents gives \(0\le S<2^{-L-r}\), using \(3c>2^{r+1}\). Also
\[
       0\le V-c2^H S<2^{H-2L}/(3c).
\]
The cyclic word truncates \(2^{H+r}(1-2^{-n})S\). The signed word truncates \(2^{H+r}(S+X/2^T)\), with value −1 in the empty case. Indeed \(-2^{-n}<X/2^T<0\) by the magnitude bounds below. Both quantities fit the specified widths. The error in \(cu/2^r\) relative to V is at most
\[
       c/2^r + 2^{H-2L}/(3c) + c\,2^{H-n}<1
\]
since \(H<2L\) and \(c\le 2^r-1\). Rounding to the nearest even integer is therefore exact.

## Cost of jumping to the dyadic window

The identity \(|\mathcal B_n|=2n!\zeta(n)/(2\pi)^n\) and \(n!\ge(n/e)^n\) give \(|\mathcal B_n|>2(n/32)^n\). Here \(m\le n/4,\ n\ge896\), so \(4m^m<(n/32)^n\). Both Bernoulli numbers are negative. Consequently
\[
          2^{(H+r-6)n}<|X|<2^{(H+r)n},\qquad X<0.
\]

The preperiod of the 2-adic digit sequence of X begins counting from bit zero, least significant first. If an infinite periodic tail begins at bit b, the rational
\[
             (X-(X\bmod2^b))/2^b
\]
lies in \([-1,0]\), because repeating a nonnegative d-bit word W represents \(W/(1-2^d)\). Conversely every rational in this interval with odd denominator has such a purely periodic expansion by choosing d with denominator dividing \(2^d-1\). Thus the least start b exceeds \((H+r-6)n>2^{466410566}\). Taking \(2^b>|X|D\) always suffices. In that case the displayed rational is larger than \(-1-1/D\), nonpositive and a multiple of \(1/D\).

Any fixed linear recurrence over any field generating this entire binary sequence has order at least b. For an eventual period d, the difference of the sequence and its shift by d vanishes eventually. Its nonzero part must end before the order of the recurrence, by canceling the power of x in the characteristic polynomial and running the remaining recurrence backwards. This concerns generation of the sequence. A direct calculation of selected digits need not generate its prefix.

## A short recurrence for the cyclic word is also insufficient

Suppose at least one hit occurs. The exact period d of the n-bit cyclic word C repeated indefinitely equals the multiplicative order of two modulo D, since \(C/(2^n-1)=S\) is reduced with denominator D. The same is true of the periodic part of X. Each \(p_j-1\) divides \(n/2\), giving \(d\mid n/2\).

For a hit let e be the order of two modulo \(p_j\). It divides \(127\cdot2^j\). It is even because \(p_j>2^{127}\) excludes odd order dividing 127. Thus −1 belongs to the subgroup generated by two, and \(127=-2^{-j}\bmod p_j\) belongs as well. Take \(k=\lfloor(j+5)/14\rfloor\). All residues
\[
     \pm2^a127^b,\qquad |a|\le7k,\quad |b|\le k,\quad |a+7b|\le7k
\]
are distinct. For any difference of exponent pairs \((u,v)\), each of \(u_++7v_+\) and \(u_-+7v_-\) is at most \(14k\) by the three inequalities, where the subscripts are positive and negative parts. Clearing negative exponents therefore leaves two positive integers whose sum is at most \(2^{14k+1}\le2^{j+6}<p_j\). An equality with signs modulo \(p_j\) must be an ordinary equality, forcing the same sign and exponents.

Counting the points gives
\[
 e\ge 2(21k^2+9k+1)\ge23646869364905486>127\cdot2^{47}.
\]
Hence \(2^{48}\mid e\mid d\). Over \(\mathbf F_2\) a linear recurrence of order at most \(2^{47}\) can have a periodic part with at most \(2^{47}\) as the two-part of its period. Indeed, all nonzero eigenvalues have odd order and raising the Jordan blocks to \(2^{47}\) kills the nilpotent components. This excludes such a recurrence even on **one** n-bit word C. The word contains at least two periods, and any recurrence of order less than d on that word holds at every cyclic phase. One bit per coordinate at order \(2^{47}\) would fill 16 TiB.

## A bound for signed shifted words

For any integer B with \(BC\ne0\bmod M\), suppose
\[
       BC=\sum_{i=1}^t a_i2^{b_i}\pmod M,\qquad |a_i|\le2^{64}.
\]
The exponents may be arbitrary, even negative. This includes cross-multiplication of a proposed rational representation whenever the numerator residue retains the signal.

Among the exponents on the circle of length n a gap g is at least \(n/t\). Rotate by a common power of two so all exponents lie from 0 through \(n-g\). The rotated ordinary sum is a nonzero multiple of \(M/D\), because \(C=MS\) and \(M/D\mid M\). Thus \(2^{n-1}/D<t2^{64+n-g}\). The pre-sieve bound from every even j is \(\log_2 D<2^{26}((L+H)/2+7)=26796681735438336\). Therefore
\[
      n/t\le g<\log_2 D+65+\log_2 t .
\]
Substitution forces \(t>2^{466410483}\). This bound applies to the expanded sum. It permits products or other compact circuits and procedures computing only a slice.

## Checks

The reduced replay varies c over 7, 13, 31, 43 and 61, with odd endpoint pairs selected from (5, 7), (9, 11) and (9, 13). It checks both words, the exact preperiod, reduced denominator and periodic order. At the first two small index pairs it independently generates Genocchi numbers from \((e^x+1)\sum_k G_k x^k/k!=2x\). For \(c=7,\ L=5,\ H=7\) the first periodic bit is 5,128, the period is 224 and both methods recover 449. The short-product count also passed at 36 actual primes for the six tested coefficients including 127, through exponent 511.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_localfloor.py
~~~
