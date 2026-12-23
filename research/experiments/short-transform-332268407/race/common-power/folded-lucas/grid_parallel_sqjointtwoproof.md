# Two circles at one total

At \(N=2\cdot17^5=2,839,714\), one rational coefficient identified
**4,922 ordered prime pairs** from 24,432 prime first coordinates.
It took 175 ms to construct and decode, versus 1.96 ms to check the
same complements directly. A second test using only a product of
directions matched 31,590 comparisons.

For a fixed N with 1,594,323 ordered splits into two numbers above
100 million digits, a reduced rational coefficient and a product of
the supplied directions each need **over 38.56 decimal TB for the
denominator alone**. This bound applies to the explicit exact numbers
below. Sparse modular evaluations and parity counts remain possible
alternatives. [Single-threaded replay](grid_parallel_sqjointtwoproof.py)

## A rational coefficient that isolates prime pairs

Take \(N=34\bmod48,\ N\ge2^{21}\). Throughout, both labels
\(n+m=N\) are 17 modulo 24. Let \(\mathcal R(n)\) be the positive
pairs \(x^2+y^2=n\), x odd, and \(C(n)=|\mathcal R(n)|\). Define
\[
 H=1+\lfloor\sqrt N\rfloor,\qquad
 D(m)=\sum_{(u,v)\in\mathcal R(m)}(H+u),\qquad
 R_N=\sum_{n+m=N}\frac{C(n)D(m)}{n}=\frac AB
\]
in lowest terms. Given **any prime \(p>N/25\)** in the first
coordinate, test \(p\mid B\). If so recover
\[
 d=A(B/p)^{-1}\bmod p,\qquad 0\le d<p.
\]
The second label \(m=N-p\) is prime exactly when the divisibility
test passed, \(H<d<2H\), and \(\gcd(m,d-H)=1\).

Indeed if p divides n, then \(n/p=1\bmod24\), so the only possible
term is \(n=p\). Its numerator is \(D(m)\). To bound this weight,
any nonempty circle here has
\[
 C(m)=\tfrac12\prod_{q^e\parallel m,\ q=1\bmod4}(e+1).
\]
All inert exponents must be even. Conjugation pairs the Gaussian
allocations since \(m=2\bmod3\) is nonsquare. For \(q\ge17\),
\(e+1\le q^{e/4}\). At five and thirteen the maximum of
\((e+1)q^{-e/4}\) occurs at e equal to two and one respectively, by
successive ratios. Consequently
\[
 C(m)\le \frac{3m^{1/4}}{\sqrt5\,13^{1/4}},
 \quad D(m)<1.5N^{3/4}<N/25 .
\]
Thus a nonempty complement leaves a simple pole at p and its residue
is exactly \(D(m)\). The interval detects one representation and
returns u. A singleton has one split prime to the first power and
possibly inert primes to even powers. Every inert prime divides both
coordinates. The gcd removes precisely these remaining composites.
This uses the [singleton weight](grid_parallel_sqjointkernel.md)
at the *opposite* label of a rational coefficient.

The series for \(D(17+24j)\) is
\[
 \left(\sum_{x>0,\ (x,6)=1}(H+x)t^{(x^2-1)/24}\right)
 \left(\sum_{4\mid y,\ y>0,\ 3\nmid y}t^{(y^2-16)/24}\right).
\]
Replacing the first weight by one gives C. Divide coefficient j of
that series by \(17+24j\), then multiply by the D series and take
index \((N-34)/24\) to obtain \(R_N\).

The replay evaluated both theta products and checked them against a
separate enumeration. Of 118,321 slots, 32,297 had nonzero terms.
The reduced numerator and denominator had 372,960 and 372,949 bits.
Remainder trees at p and \(p^2\) detected 12,401 poles and 5,290
singleton complements. The gcd rejected 368 composites. FLINT
agreed on all 24,432 complements. The first and last accepted p were
113,657 and 2,839,601. Timings in CPU milliseconds were 91.59 for
the theta products, 40.49 for rational accumulation and 42.95 for
decoding. Selecting the shared prime inputs took another 9.97 ms.

## A single angular equality certifies both labels

For n,m coprime, each supplied with a primitive representation, let
z and w be their supplied Gaussian coordinates. For every representation,
including the supplied ones, use odd positive real part and choose the
sign of the imaginary part to make the product of the coordinates
one modulo three. Put \(\theta(z)=z/\bar z\). Then
\[
 \boxed{\quad
 \prod_{a\in\mathcal R(n),\,b\in\mathcal R(m)}
       \theta(a)\theta(b)=\theta(z)\theta(w)
 \quad\Longleftrightarrow\quad n,m\ \text{both prime}.\quad}
\]
This also combines multiple pairs into one equality when all the
labels are pairwise coprime.

To see this, consider \(U(n)=\prod_{a\in\mathcal R(n)}\theta(a)\).
All prime factors of n split by primitivity. Call q distinguished
when \(q=2\bmod3\). For a Gaussian prime over q with odd real part,
switching to its conjugate changes its square modulo three by a sign
exactly for distinguished q. This follows by writing out the square
in the two cases of one zero coordinate and two nonzero coordinates
modulo three. For a full allocation \(\gamma=x+iy\) the square is
\(-ixy\bmod3\), so that sign determines the orientation.

At each q choose one prime above q and let \(a_q\) of the \(e_q\)
copies use it. Twice the exponent in U at this Gaussian prime is
the sum over all allocations of \(2a_q-e_q\) times the orientation
sign. The factor two accounts for conjugate choices. The sum vanishes
at every nondistinguished prime by symmetry. At a distinguished prime
it vanishes if any other distinguished exponent is odd, by the
alternating sum over that exponent. There are an odd number of odd
distinguished exponents since \(n=2\bmod3\). Hence U has Gaussian
prime support above **at most one rational prime**.

The left side is \(U(n)^{C(m)}U(m)^{C(n)}\). The primitive angles on
the right contain every prime of the two labels with full signed
exponent. Coprimality prevents cross-cancellation. Equality therefore
requires \(n=p^e,\ m=q^f\) with e,f odd. The absolute exponent in
U at the first prime is \((e+1)/2\), by the alternating sum of
\(2a-e\) for \(0\le a\le e\). This is also the representation count.
Comparing the two exponents gives
\((e+1)(f+1)/4=e=f\), hence \(e=f=1\). A prime pair satisfies the
equality directly.

The replay used \(N=34+48\cdot53t<100000\) and all primitive reference
choices on coprime splits with \(n\le m\). Among 31,590 comparisons
there were 3,792 prime pairs and 36 comparisons involving a proper
power. This calculation used the angles themselves, with integer
cross multiplication. It extends the [single-circle orientation
argument](grid_parallel_sqjointmoment.md) to pairs.

## A fixed total with many large Gaussian splits

Let L be the product of the thirteen primes one modulo twelve through
313. Put
\[
 L=594303340701436467815598001,\quad
 M=(2^{24})\#/6,\quad a=141899179,\quad F=2^aM,\quad
 N=2+2(FL)^2 .
\]
Here \(B\#\) denotes the product of primes through B. For each solution
\(j^2+v^2=L^2,\ v>0\), use
\[
 \alpha_j=1-Fj+iFv,\qquad
 n_j=\alpha_j\bar\alpha_j=1+F^2L^2-2Fj,\qquad
 m_j=n_{-j}.
\]
There are \(K=3^{13}=1594323\) distinct signed j values, by the three
allocations of each Gaussian prime pair. For each generator \(x+iy\)
in the replay, \(12\mid2xy\). Thus every j is a multiple of twelve,
and v is a unit at three. The labels are 17 modulo 24 and one modulo
every prime from five through \(2^{24}\). The bit lengths of M and
L give \(2^{166096407}<FL<2^{166096409}\), whence
\(2^{332192812}<n_j<2^{332192818}\).
The single central split has equal labels. The other splits occur in
both orders.

On this shell **primitive representation parity is exact**. A nonzero
primitive count requires every prime to split and gives
\(2^{\omega(n_j)-1}\) by choosing one orientation per prime power.
Only a prime power can have odd count. If \(n_j=p^e\), e is odd and
the supplied Gaussian integer is up to signs \(p^h\rho^{e-2h}\)
with \(\rho\) a Gaussian prime of odd real part above p.
An odd power preserves the binary valuation of the even imaginary
coordinate by binomial expansion. Thus \(2^a\mid\Im\rho\), giving
\(p>2^{2a}\). Already \(p^3\) exceeds the label. This argument
allows an imprimitive supplied pair. Obtaining these primitive
parities efficiently remains open.

## Denominator size after every possible cancellation

For a subset of r signed addresses put
\[
 D_j=\prod_{k\ne j}\frac{|j-k|}{12},
 \qquad T_j=n_j/\gcd(n_j,D_j).
\]
Each gap factor is
below \(L/6<2^{87}\), so
\(T_j>2^{332192812-87(r-1)}\).
If \(p^\kappa\parallel n_j\) and \(d=\nu_p(D_j)<\kappa\), then
\[
 \sum_{k\ne j}\nu_p(n_k)\le d .
\]
In fact \(n_j-n_k=-2F(j-k)\), with \(p\nmid24F\). An equal or
higher valuation at any k would already cost \(\kappa\) in the gap
product. Every lower valuation contributes its exact amount.
In particular the \(T_j\) are pairwise coprime.

For any signed integer weights \(w_j\), set \(R=\sum_j w_j/n_j\).
The reduced denominator of \(n_jR\) is a unit modulo \(T_j\), and
\(n_jR=w_j\bmod T_j\) since every other term vanishes. Thus the
denominator of R is divisible by
\(\prod_j \frac{T_j}{\gcd(T_j,w_j)}\). Nonzero weights of magnitude below
\(2^t\) require more than
\(r(332192812-87(r-1)-t)\) bits.

In particular use \(w_j=C(n_j)C(m_j)\) over the entire shell. Each
weight is positive, and its prime factors are at most
\(1+\lfloor332192818/24\rfloor<2^{24}\) by the representation
formula. It is therefore a unit at \(T_j\). The weight is smaller
than \(T_j\), since each representation count is bounded by
\(2^{332192818/24}\) via the number of prime factors with multiplicity.
One exact rational number consequently determines all weights.
On primitive supplied pairs, a weight of one certifies both primes.
Its denominator needs over **308,480,452,247,754 bits**.

The same argument limits a direct product of supplied angles with
any independently chosen signs of the imaginary coordinates. Let
\(g_j=\gcd(1-Fj,v)\le L\). At a split prime above p, the absolute
exponent in \(\theta(\alpha_j)\) is
\(\kappa-2\nu_p(g_j)\). All other labels combined can cancel at most
d. Thus the common positive integer denominator of the real and
imaginary parts must contain
\[
                  \prod_j \frac{T_j}{\gcd(T_j,g_j^2)}.
\]
An inert prime contributes nothing to this bound because both
coordinates contain its full half-exponent. For all K addresses
the denominator needs over **308,480,168,458,260 bits**, even
allowing all conjugations. This bound is for the reference angles
themselves. It leaves open computations comparing the two sides
without forming either exact ratio.

On twelve smaller shells, factorizations gave 468 coefficient weights.
The rational decoder recovered all of them, including 156 labels with
a common factor elsewhere on their shell. It verified eleven ordered
prime pairs after the two primitivity checks. Four conjugation patterns
per shell verified the angular denominator divisibility 48 times.
The full replay took 0.57 CPU seconds. At target size it checked the
constants, wheel and size inequalities. Prime counts remain unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointtwoproof.py
~~~
