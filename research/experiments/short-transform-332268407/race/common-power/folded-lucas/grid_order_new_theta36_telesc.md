# How many cumulative coefficients can telescope into a masked answer?

For the six-line [random mask query](grid_order_new_theta36_weak.md),
a simultaneous one-position translation changes the true bit with
probability above **43.14%**. Each ordinary cumulative coefficient
changes with probability below \(2.566\cdot10^{-8}\). A predictor
using preselected translations of those prefixes needs at least
**9,019,062 terms** for 90% accuracy. Even with more general prefixes
that mix and rescale line addresses, it needs at least **3,003,369**.
The comparison permits arbitrary nonlinear processing of the readings.

The bounds use the actual Euler product and average over fresh starts,
strides and masks on every good q. A guarantee for every population
implies this average guarantee. The estimates count available terms
in a translation formula. They leave open algorithms using the full
start addresses, other denominators, or direct evaluation of a
factored expression without expanding its numerator.
[Interval arithmetic and reduced checks](grid_order_new_theta36_telesc.py)

| Lines | Target accuracy | Ordinary terms required | General terms required |
|---:|---:|---:|---:|
| 6 | 99% | 16,034,637 | 5,339,571 |
| 7 | 95% | 13,670,119 | 4,552,181 |
| 6 | 90% | 9,019,062 | 3,003,369 |
| 8 | 85% | 6,416,181 | 2,136,603 |
| 8 | 80% | 2,518,639 | 838,713 |

## Exact telescoping and its cost

Use the original [affine distribution](grid_order_new_theta36_line.md#lines-and-queries)
with squarefree q, \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq\),
\(r=1+2Wq,\ K=\lceil X/S\rceil\). Each line draws independent
uniform integers \(A\in[K,2K)\) and \(1\le B\le K/(2^{18}L)\).
Take \(P=E^{13}\) for \(E(x)=\prod_{j\ge1}(1-x^j)\) over the binary
field. Write
\[
 k(A)=(r+SA-13)/24,\qquad b(A)=P_{k(A)},\qquad
 F_d(A)=[x^{k(A)}]\frac{P(x)}{1+x^{d SB/24}}.
\]
A negative index gives zero. For weights \(w_i\) on \(0\le i<L\),
put \(w_{-1}=w_L=0\). A direct computation using the same denominator
throughout is
\[
 Y(A)=\bigoplus_{i=0}^{L-1} w_i b(A+iB)
     =\bigoplus_{i=0}^L(w_{i-1}+w_i)F_1(A+(i-1)B).
\]
Thus the number of weight transitions, including the ends, is a
sufficient term count. For a single interval just two terms survive.
For the 24-bit random linear mask the mean count is 8,388,608.5
per line. The question is how far a different formula can compress it.

## Access to shifted prefixes

Use M independent lines with common q and let T carry every start
\(A_j\) to \(A_j+B_j\) at once. Fix the strides, the masks, q and
any independent random coins. They may determine all prefix terms
before seeing the starts. Allow arbitrary processing of the readings
and arbitrary extra information unchanged by T, such as all
\(A_j\bmod B_j\) and relative differences \(B_iA_j-B_jA_i\).
If processing chooses terms adaptively from a preselected set, the
bound counts the whole set. A change in the output requires a change
in some term.

* **Ordinary.** A term is \(F_1(\pm A_j+v)\) on line j. Translation
  exposes one new or removed mark. Require that its label stays in
  \((X,3X)\) throughout the K choices of the start. The
  [single-position bounds](grid_order_new_theta36_line.md#numerical-bounds)
  apply to these consecutive addresses in either direction.
  The change probability is at most
  \(\rho_0=a_++f<2.566\cdot10^{-8}\), where \(a_+\) and f bound
  prime and composite-mark probabilities.
* **General.** Take the coefficient at integer degree
  \(J=v+(S/24)\sum_j u_j A_j\) of \(P(x)/(1+x^D)\) for \(D>0\),
  with arbitrary integer v and integer slopes \(u_j\), at least
  one of which is a signed power of two. Let
  \(\Delta=J(TA)-J(A)=(S/24)\sum_j u_jB_j\).
  When \(D\mid\Delta\), charge \(|\Delta|/D\) terms, the number of
  raw coefficients in the difference. Require \(24i+13\le2^{N+2048}\)
  for each such exposed degree i. Each term costs at most
  \(\rho_1<7.705\cdot10^{-8}\) in change probability, as shown below.
  A sparse numerator is covered monomial by monomial, including
  shifts outside the original progression.

Both models may additionally use up to \(2^{55000000}\) general
terms with P replaced by \(E^{2^j}\) or \(E^{3\cdot2^j}\),
\(j\ge0\). Euler, Jacobi and Frobenius put the support on scaled
pentagonal or triangular indices. Holding all starts but one fixed,
each exposed degree is injective in that remaining start. With
\(H=(N+2048)/2\), fewer than \(2^{H+3}\) possible degrees are
supported. Thus all these extra terms together cost less than
\(2^{-1000}\) by \(K>2^{221243920}\).

## Why even a nonreduced degree shift changes rarely

Hold all starts fixed except one with a signed dyadic slope.
The integer \(n=24i+13\) at an exposed degree runs in an arithmetic
progression with step \(\pm 2^a S\). A true bit requires \(n=p m^2\)
with p prime. Cases with \(p\mid S\) use at most
\((216697+8)2^H\) starts, by fixing p and m. Otherwise let
\(G=\gcd(n,S)\), constant on this progression. The odd part of S
is squarefree and n is odd. Hence the primes of S dividing m are
exactly the primes of G and \((m^2,2^a S)=G\).

For fixed \(m\le2^{1000}\), divisibility selects one class of the
start modulo \(m^2/G\). The resulting p values advance by
\(2^a S/G\) up to sign, over at most \(KG/m^2+1\) slots. Restrict to
positive values and enlarge the interval to that length in slots.
The prime class is reduced since \(p\nmid S\). The
[Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
gives a probability at most
\[
 \frac{2(S/\varphi(S))(1+2^{-2000})}{(221243920-2000)\log 2}
 \frac{G}{m^2}.
\]
Summing the last factor over m with this prescribed support costs at
most \(\zeta(2)\prod_{p\le19}(1-p^{-2})\). Indeed removing every
prime of S from m gives a reciprocal-square sum bounded by this
quantity. Each required prime in G adds a factor
\(p/(p^2-1)<1\). For larger m pay at most \(G/m^2+1/K\) per m.
Over multiples of G above \(2^{1000}\), the reciprocal part is at
most \(2^{-999}\), by summing \(1/(G j^2)\) for \(Gj>2^{1000}\)
and splitting at \(G=2^{1000}\). The rounding term uses at most
\(2^H\) choices. Using \(q/\varphi(q)<1+2^{-492}\) gives the
general change bound.

## A lower bound from all weight transitions

For one line the translation difference of Y is
\[
 Y(A+B)+Y(A)=\bigoplus_{i=0}^{L}(w_{i-1}+w_i)b(A+iB).
\]
Let h be the number of terms in this difference. For any fixed
subset of h positions among \(0,\ldots,L\), \(L\le18400000\),
the chance of odd parity is at least
\[
 H_L(h)=h(a_- - f)-C(1+2^{-18})a_+^2
                  \left(h^2+2.003\,hL/668\right),
 \qquad C=\prod_{p=23,29,31,37}p/(p-1).
\]
Here \(a_-\) lower-bounds the per-position prime probability.
In the [random-stride pair argument](grid_affine_depth.md#prime-count-on-one-attempt)
with \(4W\) replacing W, each gap has at most four prime divisors
above 19, since the first five have product larger than L. Its
extra totient ratio is at most C. Exceptional gaps are multiples
of a common integer at least 668. For each fixed index at most
\(L/668\) others have such a gap, counting both sides. Including
index L still gives \(LB\le K/2^{18}\) in the interval enlargement.
This proves the displayed factorial-moment upper cost for arbitrary
supports. Use \([J\text{ odd}]\ge J-J(J-1)\) for prime count J,
then remove the composite-mark risk. The corresponding upper bound
on odd probability is \(h\rho_0\).

For \(L=2^{24}\) take a uniform affine binary mask
\(w_i=c+\sum_{j=0}^{23} u_j i_j\bmod2\). At internal index i
the switch bit is \(u_0+\cdots+u_{v_2(i)}\). The 24 prefix XORs
are independent fair bits, since the transformation is invertible.
Their multiplicities are \(2^{23},\ldots,1\). Thus the internal
count is uniform on \(0,\ldots,L-1\). The two outer transitions
add exactly one for an odd internal count and either zero or two
with equal probability for an even count. Consequently
\[
 E h=(L+1)/2,\qquad E h^2=(L+1)(2L+1)/6+1/2.
\]
The change probability per line is between
\(p=E H_L(h)>0.14091967\) and \(\rho_0 E h<0.216\).
The lines and masks are independent conditional on q, giving a
pooled XOR change probability at least
\[
                   Q_M=(1-(1-2p)^M)/2 .
\]
In particular \(Q_6>0.43140386\).

If the prediction error is \(\epsilon\), the translated error is
at most \(\epsilon+M2^{-18}/L\) by the total variation cost of
shifting each start by its stride. The union bound for the predictor
and its two errors gives the term budget n in the opening table,
\[
            n\rho\ge Q_M-2\epsilon-M2^{-18}/L-2^{-1000}.
\]
These estimates concern the specified mask distributions and leave
open more efficient searches using other measurements.

## Conversion to another stride

For the [residue locator](grid_order_new_theta36_residue.md)
take one line with \(L=18400000\) and ask instead for \(F_d(A)\),
\(2\le d\le32\). Allow any fixed flip depending on \(A\bmod dB\).
Write Z for this corrected target and \(G(A)=Z(A+B)+Z(A)\).
With \(m=1+\lfloor(L-2)/d\rfloor\), two translations give
\[
 G(A-dB)+G(A+(m-1)dB)
 =\bigoplus_{j=0}^{m-1} \left(b(A+jdB)+b(A+(jd+1)B)\right).
\]
The periodic correction cancels. The \(2m\) positions are distinct
and lie in the prescribed range. Thus the left side has probability
at least \(H_L(2m)\) of being one. Moving both G evaluations back to
A costs \(md\,2^{-18}/L\) in total variation. For prediction error
\(\epsilon_d\), one more translation of the prediction gives
\[
 n\rho+2\epsilon_d\ge
 H_L(2m)/2-(md/2+1)2^{-18}/L-2^{-1000}.
\]
The two sides compare target stride dB with prefixes whose denominators
telescope under one base shift B. A direct call to \(F_d\) lies outside
the access model for \(d>1\).

| d | Ordinary terms for 0.1% error | General terms for 0.1% error |
|---:|---:|---:|
| 2 | 4,025,816 | 1,340,606 |
| 4 | 3,197,039 | 1,064,621 |
| 8 | 1,865,293 | 621,147 |
| 16 | 970,080 | 323,039 |
| 32 | 465,139 | 154,893 |

For a common cap of n terms per prediction, average the positive
parts of the resulting error lower bounds with the residue locator's
weights. At cutoff 32 the 0.1% weighted target requires **more
than 1,410,000 ordinary or 470,000 general terms**. At cutoff 23
the corresponding limits are 1,940,000 and 646,000.

## Checks

For widths \(2^1\) through \(2^9\) all 2,044 affine masks gave the
predicted transition counts and both moments. The reduced calculation
uses \(q=127,\ W=6,\ K=87\), eight positions, all starts and strides
1 through 8. It forms the cumulative products by polynomial inversion.
Independent prime-times-square enumeration checked 2,088 prefix
changes, 11,136 mask translations and 4,176 double differences including
a nonconstant periodic flip.

Of the 11,136 mask cases, 5,056 changed their true parity. The three
features \(F_1(A), F_2(2A), F_1(3K-A)\) stayed fixed on 1,968 such
pairs with both starts in range. An optimal lookup by these features,
the mask, B and \(A\bmod B\) made 2,982 errors, counting the smaller
class in each cell. These finite results test the identities and
the restricted predictor separately from the full-size bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_telesc.py
~~~
