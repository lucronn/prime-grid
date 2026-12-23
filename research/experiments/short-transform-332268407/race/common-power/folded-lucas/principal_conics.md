# Covering a wider divisor interval with one conic calculation

The six-dimensional calculation reduces one interval to **at most four odd divisors to check for the entire multiplier list**. On two 16,777,216-wide intervals at exponent 153, this took 0.308 CPU milliseconds. The [previous interval solver](principal_intervals.md) needed 4.952 ms at its guaranteed step or 1.331 ms at a larger verified step. The new method was 16.1 or 4.3 times faster on this task.

At the prize exponent, the guaranteed width increases from \(2^{55,365,425}\) to \(2^{62,286,111}\). A uniform cover of one band still costs \(2^{103,810,291}\) calls. An interpolation bound below also limits pooling disconnected intervals and raising the polynomial degree. This route cannot fit the discovery budget. All [4,798,574 eligible inputs](principal_euler.md) remain unresolved. [Implementation and checks](principal_conics.py)

## The calculation

Let \(W=2^m,\ n=1+kW,\ 2\le k\le K<A,\ p=A+t,\ 0\le t\le L\).
For an actual divisor put \(q=n/p,\ y=q/k,\ R=py-W=1/k\).
Seek an integer conic
\[
 F=a p^2+d p+f+e y+c y^2+b(py-W).
\]
Since \(k^2 F\) is integral at a hit, a sufficiently small value forces it to vanish. Write
\[
 p^2F=G(p)+R H(p)+cR^2,\quad
 G=a p^4+d p^3+f p^2+eWp+cW^2,\quad H=bp^2+ep+2cW.
\]
Use the five coefficients of \(G(A+Lz)\) and the value \(H(A)\), all divided by \(A^2\), as six coordinates. The six unit choices of \(a,d,f,e,c,b\) give a lattice of determinant
\[
 \mathcal D=W^3 L^{10}/A^{10}=\alpha^3 L^{10}/A^4,\qquad \alpha=W/A^2.
\]
In the code all rows are multiplied by \(A^2\). Each row used for extraction passes the exact integer check
\[
 K^2 \|G(A+Lz)\|_1+K\|H(A+Lz)\|_1+|c|<A^2,
\]
where the norm sums absolute coefficients. This check also works outside the uniform parameter guarantee. Failure to obtain enough relations raises an error.

## Sufficient uniform parameters

Put \(\tau=1/(8K^2)\). Assume
\[
 \alpha\ge1,\quad L\ge16,\quad L^3\ge4096 A,\quad L^2/A\le \tau,\qquad
 2^{14}\alpha^3 L^8/A^3\le \tau^5 .
\]
Let T be the largest magnitude of the six normalized coordinates. Introduce \(s=y-\alpha A+\alpha t\) and write
\[
 F=f_0+Dt+Ct^2+Es+Bts+cs^2,\qquad ps=R+\alpha t^2.
\]
Thus \(G=(f_0+Dt+Ct^2)p^2+\alpha t^2(E+Bt)p+c\alpha^2 t^4\) and \(H=(E+Bt)p+2c\alpha t^2\). Coefficient comparison gives
\[
 |f_0|\le T,\quad |D|\le3T/L,\quad |E|\le AT,\quad
 |C+\alpha E/A|\le8T/L^2,\quad |C+\alpha B|\le12TA/L^3,
\]
\[
 |C|\le9\alpha T,\quad |B|\le21T,\quad |c|\le13TA^2/(\alpha^2L^4).
\]
For example the cubic term first bounds \(2C+\alpha E/A+\alpha B\) and subtracting \(C+\alpha E/A\) gives the bound for \(C+\alpha B\). The quartic term bounds \(C+\alpha B+\alpha^2 c\). Since \(L/A\le1/4096\), the coefficient norm of \(H(A+Lz)/A^2\) is at most
\((1+21L/A)(1+L/A)T+26T/(\alpha L^2)<2T\).
Hence \(T\le\tau\) suffices for the integer check.

For the first two LLL vectors let \(r_1,r_2\) be their Euclidean lengths in normalized coordinates. The Gram–Schmidt lengths decrease by at most a factor \(\sqrt2\) per step and both \(r_1,r_2\) are at most \(\sqrt2\) times the second Gram–Schmidt length for the stated LLL defaults. Multiplying the six lengths gives
\(\max(r_1,r_2)^5\le256\mathcal D/r_1\).
If \(r_1>L^2/(64A)\), both vectors therefore pass. If \(r_1\le L^2/(64A)\), the first passes, and the next argument suffices even if every other vector fails.

## How the exceptional case is resolved

For \(T\le L^2/(64A)\) the integer \(B^2-4cC=b^2-4ac\) has magnitude at most \(909T^2 A^2/L^4<1\), so it vanishes. If \(c=0\) then \(B=b=0\) and \(|a|=|C|\le12TA/L^3<1\), giving a line. Otherwise \(C=B^2/(4c)\) and \(|B|\le21T<1\), so
\[
 |B|\le16TA/(\alpha L^3),\qquad
 |E|\le8AT/(\alpha L^2)+64T^2 A^3/(\alpha^3 |c|L^6).
\]
The discriminant in y is unchanged by translating y by a linear function of t. Its quadratic coefficient is zero. Its linear coefficient is an integer of magnitude
\[
 |2BE-4cD|\le412T^2 A^2/L^5+2048T^3 A^4/(|c|L^9)<1 .
\]
The discriminant is thus constant. A nonsquare excludes rational y. A square gives rational lines.

For any first conic with \(T\le\tau\), a primitive integer line factor \(l=up+vy+w\) can be processed without looping over k. To see this put \(p=A+Lz,\ R=z^5,\ y=(W+R)/p\) formally and define \(T_j(F)=(p/A)^j F(p,y)\). Distinct powers of R occupy disjoint coefficient ranges for \(T_2(F)\), so its coefficient maximum is at most \(2T\). For a line the four coefficients of \(T_1(l)\) are
\[
 uA+vW/A+w,\quad (2u+w/A)L,\quad uL^2/A,\quad v/A .
\]
Writing M for its coefficient maximum gives \(|u-\alpha v|\le2M/L\), and \(M\ge L^2/A\) even when \(u=0\), by this inequality or the nonzero constant term for a constant line. For a product of two lines the product of the two maxima is at most \(200\sqrt{11}\,T<664T\). Indeed each degree-five polynomial has coefficient maximum at most 10 times its Mahler measure, Mahler measure is multiplicative, and the measure of \(T_2(F)\) is at most its Euclidean coefficient norm. Gauss's lemma allows integral factors with any extra constant content at least one. Use a constant second factor when F is linear.

Consequently \(|u-\alpha v|\le1328TA/L^3<1/2\), so both coefficients are nonzero and \(|v/u|\le3/2\) for a nonconstant line. At a hit \(up^2+wp+vW=-v/k\), and the product of distances to its two roots is at most \(3/4\). The real part of one root is within \(\sqrt{3/4}\) of p. Certified absolute error below \(1/8\) leaves exactly one nearest odd proposal per root since \(\sqrt{3/4}+1/8<1\).

In the remaining case the first conic is irreducible over the rationals and a second independent conic passes the check. Their resultant eliminating y is nonzero, with degree in p at most four. A polynomial solely in p is handled directly. Each odd proposal in range supplies a unique possible \(k=-W^{-1}\bmod p\) since \(p>K\). Direct division verifies every returned pair.

With \(m=332192807,\ K=2^{28},\ 2^{166096402}\le A<2^{166096403}\) we have \(\alpha\le8\). The displayed width conditions hold at \(L=2^{62286111}\). These are mathematical bounds. There was no prize-sized lattice reduction.

## Why combining more intervals still costs too much

Fix even one k and let \(n=1+kW\). Consider **any** nonzero integer polynomial \(P(p)\) whose coefficient of \(p^i\) is divisible by \(n^{s-i}\) for \(i<s\), used at odd positions \(p<B\) where \(|P(p)|<p^s\). This includes the conic after clearing denominators, \(P=k^2p^2 F(p,n/(kp))\), with \(s=2\). It also includes mixed polynomials of order s at \((0,-1/W)\) after specialization to k, by Gauss's lemma. A specialization identically zero supplies no restriction on p.

Strip \(p^\ell\) from P and call the remaining polynomial U of degree D. Put \(r=s-\ell\). If \(r\le0\) only the at most D actual roots can pass. Otherwise \(|U(0)|\ge n^r\) and each covered p has \(|U(p)|<B^r\). A constant U cannot pass when \(B<n\).

Suppose N distinct odd positions pass, even in disconnected sets. For \(N>D\ge1\) set \(q=\lfloor(N-1)/D\rfloor\). Select indices \(0,q,\ldots,Dq\) in sorted order starting at zero. Their distances are at least \(2q|i-j|\). Lagrange interpolation at the leading coefficient and at zero, using \(\sum_i 1/(i!(D-i)!)=2^D/D!\), gives
\[
 1\le|\mathrm{lc}(U)|<\frac{B^r}{q^D D!},\qquad
 n^r\le|U(0)|<\frac{B^{r+D}}{q^D D!}.
\]
Taking the first bound to weight \(1-\log B/\log n\) and the second to weight \(\log B/\log n\) after dividing by \(n^r\) yields
\[
 q (D!)^{1/D}< B^{\log B/\log n},\qquad
 N\le D+e\,B^{\log B/\log n}.
\]
This limits total coverage of one specialized restriction even if its coefficients were chosen after inspecting arbitrary positions.

At \(B=2^{166096403}, n>2^{332192808}\) we have \((\log_2 B)^2/\log_2 n<83048201.000001\). For any \(D\le2^{83048201}\) the bound is \(N<2^{83048203}\). The classical Rosser–Schoenfeld bounds \(x/\log x<\pi(x)<1.25506x/\log x\) at these sizes give \(\pi(B)-\pi(B/2)>0.37B/\log B>2^{166096374}\). A method that covers all possible prime divisors in this band by these restrictions therefore needs **more than \(2^{83048171}\) restrictions** even for one label. The bound concerns explicit coverage. It leaves open algorithms that compute a global statistic or a primality proof by other means. [Related bound for residue classes](proth_eta_capacity.md)

## Verification

The solver agreed with an exhaustive inverse scan on 97 intervals of width 4,096, including 32 with the known factor 286,039,436,467,069 of \(1+11\cdot2^{97}\). The raw lattice determinant was checked independently in all 97 cases.

For \(r=540,650,768\) and \(x=2^r\), the factorization \(1+4x^4=(2x^2-2x+1)(2x^2+2x+1)\) supplies an explicit divisor by dividing the factor divisible by five by five. It divides \(1+8\cdot2^{4r-1}\). All 18 planted offsets including both endpoints were recovered, at widths \(2^{364},2^{447},2^{535}\), respectively. Three additional controls at exact dyadic centers exercised the common-line branch. The largest planted divisor had 1,535 bits.

The timing at exponent 153 used one interval containing 103,619,899,436,615,956,771,129 for \(k=11\) and one empty interval. The two old step sizes were \(2^{16}\) and \(2^{18}\), requiring 256 and 64 calls per interval. Each conic covered \(2^{24}\) in one call with its own exact norm check. All three runs returned exactly the same pairs. The full replay used 0.45 seconds elapsed and under 39 MB peak on one low-priority CPU thread.
