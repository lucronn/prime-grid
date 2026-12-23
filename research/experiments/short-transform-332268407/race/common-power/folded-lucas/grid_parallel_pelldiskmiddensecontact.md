# Hecke contractions for the last 216 bits of the dense grid

Each of the eight [field values](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
is a sum of **16 constant terms**. They use 32,769 row series and 63,624
column series for 134,217,728 labels. These counts describe the formula.
Each series extends to an exponential index. Explicitly expanding the
Hecke traces and merging equal indices still leaves **more than
\(2^{332192588}\)** nonzero formal multipliers per field value.
This bound allows a faster method using identities among the series.
The [replay](grid_parallel_pelldiskmiddensecontact.py) evaluates reduced
cases and counts blocks at full width.

## Correcting the shift

Work in characteristic two. Let \(q=332192812,\ Q=2^q,\ H=2^{27}\),
\(k_j=1+30j,\ K=k_{H-1}=4026531811\). Define
\[
 \Delta=\sum_{x>0,\ x\ \mathrm{odd}}z^{x^2},\quad
 J=1/\Delta,\quad c_m=[z^m]J,\quad
 G=\sum_{b\ge0}\Delta^{1+8\cdot4^b}
   =\Delta\sum_{y>0}z^{8y^2},\quad g_M=[z^M]G .
\]
For \(N=1+Qk_j\), the [representation parity](grid_parallel_pelldisklog.md#compressing-the-marks)
\(g_N\) equals the [grid mark](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5).
The [Faber polynomial](grid_parallel_pelldiskmidfaber.md#what-the-faber-trace-computes)
has \(F_n(J)=z^{-n}+O(z)\), with coefficient \([z^n]\Delta^h\) on \(J^h\).
For odd n and m its trace gives
\[
 [z^m]F_n(J)=\sum_{d\mid\gcd(m,n)} c_{mn/d^2}.
\]
For all positive w and e, the coefficient \([z^e]F_w(J)\) vanishes
unless \(v_2(w)=v_2(e)\) and \(w+e=0\bmod8\).
Indeed \(F_{2w}=F_w^2\), odd indices have only odd powers, and
\(c_t=0\) unless \(t=-1\bmod8\). After removing common twos the two
odd indices must be negatives of one another modulo eight.

For odd \(k=a+e\le K\), \(a\ge0,\ e\ge1\), write \(n=1+Qa\). Then
\[
 T_{a,e}=\sum_{0<M<Qe}g_M[z^{Qe-M}]F_n(J)
 =g_{1+Qk}+\sum_{w=1}^a[z^e]F_w(J)\,g_{1+Q(a-w)}.                   \tag{1}
\]
The last sum vanishes whenever \(a<2^{v_2(e)}\). Dropping it for all
shifts causes 22 errors among 93 small cases.

To prove (1), evaluate \([z^{Qe}]GF_n(J)\) twice. The pole contributes
\(g_{1+Qk}\) and the positive part gives \(T_{a,e}\). In the expansion
in powers of \(\Delta\), a contributing exponent \(1+8\cdot4^b-h\)
must be a nonzero multiple of Q. Every term of \(\Delta^v\), including
negative powers v, has index of valuation \(v_2(v)\) for \(v\ne0\).

For \(8\cdot4^b\ge Q\), write \(8\cdot4^b=Qc\) with c even. Then
\(h=1+Qd,\ 0\le d\le a\), and
\[
 [z^{1+Qa}]\Delta^{1+Qd}=[z^a]\Delta^d .
\]
Indeed the next positive odd x after 1 with \(x^2=1\bmod Q\) is
\(Q/2-1\), whose square exceeds \(1+QK\) since \(K<Q/4-1\).
The displayed coefficient requires \(d=a\bmod2\), whereas
\([z^e]\Delta^{c-d}\) requires \(d=e\bmod2\). Thus this range vanishes.

For \(8\cdot4^b<Q\) only negative powers \(-Q\ell\) can contribute.
Take \(h=1+8\cdot4^b+Q\ell\) and split off \(\Delta^{Q\ell}\) in
the Faber coefficient. Summing gives
\[
 \sum_{\ell\ge1}[z^e]J^\ell
   \sum_{w=1}^a [z^w]\Delta^\ell\, g_{1+Q(a-w)} .
\]
Here \(w=\ell=e\bmod2\), so \(a-w\) is odd. The same square bound
and parity argument show that adding back the higher b terms in G
at this index contributes zero. Summing over \(\ell\) proves (1).

## Rectangles with no correction

Set \(u=2^{15}\) and \(j=r+ut,\ 0\le r<u,\ 0\le t<H/u\). Write
\[
 1+30r=2u b_r+a_r,\qquad 0<a_r<2u,\qquad e_{b,t}=2u(b+15t).
\]
Then \(b_r\) ranges from 0 to 14, and \(k_j=a_r+e_{b_r,t}\).
For each b and root \(\rho\) take
\[
 [z^0]\left(\sum_{r:b_r=b}\rho^r(F_{1+Qa_r}(J))_{>0}\right)
 \left(\sum_{t:e_{b,t}>0}\rho^{ut}(z^{-Qe_{b,t}}G)_{<0}\right).
\]
All these pairs have \(a_r<2^{v_2(e_{b,t})}\). The 2,185 remaining
labels have \(b_r=t=0\). They form one more rectangle with the single
row \((F_1(J))_{>0}\) and columns
\(\rho^r(z^{-Qk_r}G)_{<0}\), using \(a=0\) in (1).
The total equals \(\sum_j \rho^j g_{1+Qk_j}\).
Taking the eight roots and their binary conjugates determines the
remainder modulo the degree-216 filter, hence the requested tail.

## What survives explicit index merging

Take any linear combination of the \(T_{a,e}\) over a field of
characteristic two, with \(0\le a,\ 1\le e,\ a+e\le K\). Combine
equal pairs first and assume some weight remains. Expand each trace
in the formal symbols \(c_t\). The following argument counts nonzero
weights before using identities among the values \(c_t\).

Fix any supported positive a if one exists, otherwise take \(a=0\).
For this a choose the largest supported e. For every prime
\(p=1\bmod8,\ p<Q/2\), we have \(g_p=1\). Its \(d=1\) term has index
\(I=nm,\ m=Qe-p>Qe/2\). The smaller e terms at this a have smaller
indices, as do terms with \(d>1\) at this e. Different p give different
indices. This proves uniqueness when the only anchor is zero.

For \(a>0,\ I>Q^2/2\), so anchor zero cannot reach I. At any other
positive anchor \(a'\), let \(n'=1+Qa'\). A collision
\(n'm'/d^2=I\) forces \(d<2K\) by \(n'm'<K^2Q^2\).
Also \(n'\mid nmd^2\) and \(\gcd(n,n')\mid a-a'\). Hence m must be
divisible by
\[
 \frac{n'}{\gcd(n',nd^2)}>\frac Q{4K^3}.
\]
At fixed \(a',d\) there are at most \(1+4K^3\) such m in our interval
of length below Q, across all other extraction indices. Fewer than
\(2K^2(1+4K^3)<2^{166}\) primes can collide. The elementary count below
gives more than \(2^{q-223}\) primes, leaving more than \(2^{q-224}\)
formal symbols with nonzero weights. This includes each of the eight
values above because each distinct label uses its own pair.

## A finite count of primes equal to one modulo eight

Put \(x=Q/2\) and use natural logarithms. Let \(\chi_i\) be the three
nonprincipal characters modulo eight, taking signs \(+-+-\), \(+--+\)
and \(++--\) on \(1,3,5,7\). Use Dirichlet convolution and set
\[
 h=\chi_1*\chi_2*\chi_3,\quad a=\mathbf1*h,\quad
 A(t)=\sum_{n\le t}a_n,\quad H_0(t)=\sum_{n\le t}h_n .
\]
At odd p the local generating function for \(a_{p^k}\) is
\((1-z)^{-4}\) for \(p=1\bmod8\) and \((1-z^2)^{-2}\) otherwise.
At 2 it is \((1-z)^{-1}\). Thus \(a_n\ge0\).

Each character has partial sums bounded by 2. Splitting a two-factor
sum at \(\sqrt t\) bounds it by \(4\sqrt t+4\). In the three-factor
sum some coordinate is at most \(t^{1/3}\). Inclusion-exclusion gives
\(|H_0(t)|\le50t^{2/3}\) for \(t\ge1\). Each single-coordinate sum is
bounded by \(12t^{2/3}\) using the two-factor bound. Each pair costs
at most \(2t^{2/3}\) and the triple at most 8.

Let \(C=\sum h_n/n=\prod_i L(1,\chi_i)\), by continuity from \(s>1\).
Using the first period and an error at most \(2/8\) for each character
gives \(1/64<C<8\). Partial summation bounds the tail after Y by
\(200Y^{-1/3}\). In the sum of \(h_n\lfloor t/n\rfloor\) through Y
the floor error is bounded by \(\sum_{n\le Y}d_3(n)\le Y(1+\log Y)^2\).
The rest is a sum of \(H_0(t/m)-H_0(Y)\) over \(m\le t/Y\), bounded
by \(200tY^{-1/3}\). Thus
\[
 |A(t)-Ct|\le400tY^{-1/3}+Y(1+\log Y)^2
             <2^{23}t^{3/4}\qquad(2^{56}\le t\le x)
\]
by choosing \(Y=t^{3/4}/2^{42}\) and using \(1+\log x<2^{28}\).

For prime powers put \(b_{p^k}=(1+\sum_i\chi_i(p)^k)\log p\) and
put b zero elsewhere. Logarithmically differentiating the local
factors gives \(a_n\log n=(a*b)_n\). Also \(0\le b_m\le4\Lambda(m)\),
where \(\Lambda\) is the von Mangoldt function. Summing
\(\sum_{u<m\le2u}\Lambda(m)\le\log\binom{2u}{u}\le2u\log2\)
on dyadic intervals up to the next power of two gives
\(\sum_{m\le t}b_m\le16t\).

Write \(B(t)=\sum_{n\le t}a_n\log n\). Positivity gives
\[
 B(x)-2B(x/2)\ge\log(x/2)(A(x)-2A(x/2))+\log2\,A(x/4)>x/2^{10}.
\]
Indeed the linear terms give more than \(x/2^9\) and the error
is below \(2^{54}x^{3/4}\). The same difference equals
\(\sum_{m\le x}b_m(A(x/m)-2A(x/(2m)))\).
Through \(y=x/2^{176}\) the absolute contribution is at most
\[
 2^{25}x^{3/4}\sum_{m\le y}b_m m^{-3/4}
 \le2^{31}x^{3/4}y^{1/4}=x/2^{13}
\]
by partial summation. Each remaining positive term is at most
\(2^{30}A(2^{176})<2^{210}\). More than \(x/2^{221}\) terms must
therefore be positive. Removing at most \(q\sqrt{x}+1\) proper prime
powers and the prime 2 leaves more than \(x/2^{222}=2^{q-223}\)
primes equal to one modulo eight.

## Reduced experiments

At \(q=8,\ k=1,31,61\), the corrected expression matched all 93 splits
against direct counts of \(5x^2+12y^2\). All 11 cases meeting the
sufficient shift bound had zero correction. All 22 nonzero corrections
occurred at \(k=61\). Separately, 5,760 positive Faber coefficients
matched the divisor sum. Adding all 61 uncorrected traces at the last
label produced 24,450 terms, 23,729 different indices, and 23,134
indices with odd multiplicity.

At \(q=12\), both \(u=2,4\) gave all eight field values for the first
eight grid labels, including the boundary rectangle. The two marks
matched direct enumeration. A two-by-two test used rows \(a=1,7\)
and columns \(e=120,360\), with weights \(\rho^{(a+e-1)/6}\).
The two permitted norm residues 17 and 113 modulo 120 gave three marks
and agreement for all eight roots.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensecontact.py
~~~
