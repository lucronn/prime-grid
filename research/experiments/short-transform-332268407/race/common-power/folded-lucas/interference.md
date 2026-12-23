# Can quantum interference reveal a factor of a Mersenne number?

For **2,047**, a superposition of 22 binary patterns increases the chance of
finding a factor from **5.37% to 8.79%** per measurement. At the
[benchmark](../../broad-screen/ranking.json) exponent \(p=337223773\), both
families of states below give a chance below **\(2.08\cdot10^{-19}\)**.
That estimate assumes the archived trial factoring through 84 bits is
complete. The probability concerns finding a proper factor in a single
measurement. A failed attempt leaves primality open.

Let \(N=2^p-1\). Apply an ideal additive quantum Fourier transform of
length \(N\), measure frequency \(K\) and return \(\gcd(K+s,N)\) for a
fixed integer \(s\). The comparison draws \(K\) uniformly instead.
The two bounds concern the distribution of that gcd. Keeping the full
frequency, combining amplitudes across different moduli or using other
measurements would require separate analysis.

| Input to the Fourier transform | Upper bound on the sum of absolute differences in gcd probabilities |
| --- | ---: |
| Arbitrary amplitudes on sums of at most one million signed powers of two, with a common translation | \(2^{-142}\) |
| Equal magnitudes on all nonzero residues, sign given by binary digit parity | \(2^{-3732}\) |

Even the uniform probability of a proper factor is at most
\(m/2^{84}\), by summing over the prime factors, where
\(m=\lfloor p/84\rfloor=4014568\). The difference in probability
for any event is at most half the sum in the table.

## A case where interference helps

Take \(p=11\) and \(s=0\). Use equal amplitudes on the 11 cyclic
rotations each of \(5=1+2^2\) and \(17=1+2^4\). For any \(d\mid N\),
orthogonality gives the following probability for normalized amplitudes
\(a_x\), using the positive Fourier sign.

\[
 \Pr(d\mid K+s)=\frac1d
   \sum_{r\bmod N/d}\left|\sum_{x\equiv r\bmod N/d}
             a_x e^{-2\pi i sx/N}\right|^2.
\]

Here \(N=23\cdot89\), and \(17\equiv 5\cdot2^7\bmod89\) and
\(17\equiv5\cdot2^3\bmod23\). Modulo either factor, the two orbits
match in pairs. The proper-factor probability is
\(2/23+2/89-2(22/2047)=180/2047\), compared with \(110/2047\)
for a uniform frequency. Trying the 11 ordinary gcds of
\(5\cdot2^j-17\) with 2047 also recovers both factors.

## From frequency classes to exact gcds

Let \(E_d\) bound the absolute deviation from \(1/d\) for the
class \(K\equiv-s\bmod d\). Write \(\omega(d)\) for the number of
distinct prime factors. Möbius inversion for each exact gcd, then
the triangle inequality, bounds the sum of absolute differences by

\[
 \sum_{d\mid N,\ d>1}2^{\omega(d)} E_d.
\]

Indeed each class for \(d\) enters with nonzero coefficient for
the gcds \(d/a\) where \(a\) runs over the squarefree divisors of \(d\).
A bound used twice below is

\[
 \sum_{d\mid N}2^{\omega(d)} d^{-1/4}
 \le\prod_{q\mid N,\ q\ {\rm prime}}\left(1+\frac{2}{q^{1/4}-1}\right)
 \le \exp\left(\frac{2m}{2^{21}-1}\right)<2^{5.524}.
\]

## Sparse signed powers

Use any superposition supported on residues
\(c+\sum_{i=1}^{v}\epsilon_i2^{j_i}\bmod N\), where
\(\epsilon_i=\pm1,\ v\le w=10^6\). This includes all strings within
a million flipped bits of a common template. Subtract the common
translation, which only changes Fourier phases. Reduce exponents
modulo \(p\), cancel opposite terms and carry equal terms cyclically
until each digit belongs to \(\{-1,0,1\}\). Each reduction decreases
the term count. Choose one representation per residue.

Let \(C_d\) be the largest number of supported residues in one class
modulo \(N/d\). The measurement operator for the frequency class on
a block of size \(b\) is a phase conjugate of the all-ones matrix
divided by \(d\). Its difference from \(I/d\) has norm \((b-1)/d\)
for \(b\ge2\) and zero for \(b=1\). Thus \(E_d=(C_d-1)/d\) works
for arbitrary phases and amplitudes.

### A collision requires a large divisor

Suppose two distinct supported residues agree modulo \(N/d\).
Their difference divided by \(N\) equals \(a/d\) modulo one.
The signed expansion of the difference has \(1\le n\le 2w\)
nonzero digits. Its cyclic gaps \(g_i\) between consecutive nonzero
digits sum to \(p\). Rotate the expansion to start the fractional
digits just after each nonzero digit. Division by \(2^p-1\) repeats
the signed digits indefinitely. The first \(g_i-1\) digits vanish,
so the distance to the nearest integer is at most \(2^{1-g_i}\).

These distances are distinct positive multiples of \(1/d\).
In fact 2 has order exactly \(p\) modulo the reduced denominator of
\(a/d\), since that denominator exceeds one, divides \(N\), and \(p\)
is prime. No power of 2 modulo this odd denominator equals \(-1\)
because the order is odd. Thus different rotations agree neither
directly nor up to sign. Multiplying the distance bounds gives

\[
 \frac{n!}{d^n}\le 2^{n-p},\qquad
 \log_2 d\ge p/n-1+\log_2(n/e)>187.
\]

The last expression decreases through \(n=2w\), where it exceeds
187.10. This proves exact uniformity of every frequency class
for \(1<d\le2^{187}\).

### Larger divisors

Set \(L=\lceil\log_2 d\rceil\), \(b=L+1\). In a single class modulo
\(N/d\), any cyclic window of \(b\) signed digits identifies its
residue. If \(b\le p\), rotate to put the window first. Equal windows
would leave an integer difference of magnitude at most
\(2(2^{p-b}-1)<N/d\), forcing equality. For \(b>p\) the whole
word is present.

For one window at most one word can have zero weight. Summing over
all \(p\) windows therefore gives \(p(C_d-1)\le C_d b w\).
For \(L\le223\) this implies \(C_d\le2\). Each divisor through
\(2^{223}\) has at most two prime factors counted with multiplicity.
The contribution up to this cut is at most
\((2m+2m^2)2^{-187}\), counting the primes, squares and distinct pairs.

For the tail, give each signed window of weight \(j\) a weight
\(512^{-j}\). The sum over all possible windows at any one position
is \((1+2/512)^b\). Across all positions the average digit count
per window of our \(C_d\) words is at most \(bw/p\).
The arithmetic-geometric mean inequality gives

\[
 C_d\le 2^{b h},\qquad
 h=\log_2(257/256)+9w/p<0.033.
\]

Since \(b\le\log_2 d+2\), for \(d>2^{223}\) this yields
\(d^{1/4}E_d\le2^{225h-223(3/4)}\). Adding the tail using the divisor
sum above gives a total below \(2^{-142}\).

## A dense state with alternating signs

Start with weights \((-1)^{\operatorname{popcount}(x)}\) on the
\(2^p\) binary strings and fold \(0,N\) to the same residue. The
endpoint signs cancel for odd \(p\). The squared norm is \(2^p-2\).
This grants ideal preparation. The Fourier amplitude is proportional
to \(\prod_{j=0}^{p-1}(1-z^{2^j})\), \(z=e^{2\pi i K/N}\).
Two bounds cover the possible sizes of \(d\).

**Small divisors.** For a nonzero offset \(u=tN/d,\ 0<t<d\), write
\(u=\sum u_j2^j\). The normalized cyclic autocorrelation at \(u\) is

\[
 \frac{2^p}{2^p-2}\operatorname{tr}\left(\prod_{j=0}^{p-1}T_{u_j}\right),
 \qquad
 T_0=\begin{pmatrix}1&0\\-1/2&-1/2\end{pmatrix},\quad
 T_1=\begin{pmatrix}-1/2&-1/2\\0&1\end{pmatrix}.
\]

Rows and columns give the carries into and out of a digit when
adding \(u\). Average over the input bit with a minus sign if it
changes. The trace matches the end carry to the start, allowing
both representations of zero whose signs cancel. At offset zero
the normalized correlation is one by definition.

The binary digits of \(u/N=t/d\) repeat cyclically. Every rotation
is at least \(1/d\) from either endpoint of the unit interval.
Every \(L\)-digit window therefore contains both digits.
The maximum absolute row sum of each \(T_i\) is one, and that of
\(T_iT_{1-i}T_j\) is \(1/2\) for either choice of \(i,j\).
Each consecutive block of \(L+1\) digits contains such a triple.
The trace is at most twice the maximum absolute row sum in magnitude.
A frequency class probability is the average of the \(d\)
autocorrelations at offsets \(tN/d\) with phases of modulus one.
Thus \(E_d\le4\cdot2^{-\lfloor p/(L+1)\rfloor}\).
For \(L\le30000\), there are at least 11,240 blocks and
\(d^{1/4}E_d\le 2^{-3738}\).

**Large divisors.** Bound the highest \(L\) factors of the Fourier
product in adjacent pairs. Since
\(\sin^2 x\sin^2(2x)\le16/27\), their squared magnitude is at most
\(4^L(16/27)^{\lfloor L/2\rfloor}\). The remaining polynomial has
\(2^{p-L}\le N/d\) coefficients of magnitude one. On the \(N/d\)
frequencies in any one class modulo \(d\), Parseval gives a sum of
squares of \((N/d)2^{p-L}\) for that polynomial. Dividing by
\(N(2^p-2)\) after including the high factors bounds the probability by

\[
 \frac{2^L}{d}\frac{2^p}{2^p-2}(16/27)^{\lfloor L/2\rfloor}
 <4(16/27)^{\lfloor L/2\rfloor}.
\]

For \(L>30000\), multiplying this last bound by \(2^{L/4}\) gives
its maximum at 30001, since \(\sqrt2(16/27)<1\). Both the weighted
probability and \(d^{-3/4}\) fall below \(2^{-3738}\). The absolute
difference is bounded by the larger of the two. Applying the divisor
sum gives the claimed \(2^{-3732}\) bound.

## Reproduction

[Code](interference.py) · [Recorded results](interference.json)

The small CPU simulations used 192-bit interval arithmetic for the
Fourier transforms. The 2,047 example was compared with exact counts
of pairs. Enumeration checked 179,592 nonzero signed differences for
exponents 3, 5, 7 and 11. Direct Fourier calculations at exponents
3, 5, 7, 9, 11 and 13 agreed with the carry matrices at all 10,908
nonzero offsets and checked 11,106 frequency classes against both
dense bounds. The prize-size calculations use inequalities and the
archived factor cutoff. No prize-size amplitude array is needed.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B interference.py
