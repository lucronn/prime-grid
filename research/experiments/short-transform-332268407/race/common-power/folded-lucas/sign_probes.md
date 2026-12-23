# Coherent Legendre probes for one hidden sign

In the [sign game](sign_game.md) on a prime \(p\), the hidden target
is \(\chi(t)\) for uniform nonzero \(t\bmod p\), where \(\chi\) is
the Legendre symbol. The public parameter \(d=r^2\ne0\bmod p\)
is supplied without a root. The ratio of the two labels is
\(y=t+d/t\bmod p\).

Suppose a quantum circuit probes \(\chi(y-a)\) at addresses encoding
shifts \(a\). If the shifts avoid \(a^2=4d\bmod p\), the absolute
correlation of its prediction with \(\chi(t)\) is below
**\(2^{-100000}\)** in every row of this table. A circuit reaching
higher correlation must put measurable query weight on shifts from
which a root of \(d\) can be read directly.

| Address bits | Fixed catalogue, maximum query count | Upper bound on \(\log_2\) of Walsh coefficient absolute sum |
| ---: | ---: | ---: |
| 28 | unrestricted | 134,217,728 |
| 29 | 40,900,000 | 165,950,531 |
| 32 | 18,440,000 | 165,960,000 |
| 64 | 3,860,000 | 165,980,000 |
| 128 | 1,537,000 | 165,996,000 |

With a different 128-bit catalogue specified for each query slot,
the bound is **\(2^{-80000}\)** through **1,297,000** queries.
These are address and query limits. The argument permits unlimited
additional workspace and computation.

## Access model

Condition on \(p,d\), independent randomness and any side information
independent of \(t\), including the masked label \(Z=ut\) for independent
uniform nonzero \(u\). A query uses a publicly decodable map from its
address \(i\) to a shift \(a_i\). The clean oracle XORs two bits into
arbitrary target registers,
\[
 |i,b,c\rangle \longmapsto
 |i,\ b\oplus[\chi(y-a_i)=-1],\ c\oplus[y-a_i\ne0]\rangle .
\]
The unit bit distinguishes zero from a positive sign. The oracle returns
all scratch registers clean and supplies no extra input-dependent phases.
One can ignore the unit bit, or use the sign bit for phase kickback.
Multiplication of an affine probe by a known nonzero scalar only needs
a known sign correction on units.

The circuit can control each call, repeat shifts, use superpositions,
make measurements and adapt later addresses to prior answers. It can
apply arbitrary intervening gates independent of the hidden input.
Pad stopped branches with disabled calls. Output a sign with conditional
mean \(F\) in \([-1,1]\), scoring abstention as zero. All probabilities
include every branch of the computation.

Each fixed catalogue contains at most \(2^b\) distinct shifts in total.
For the moving version the union of the possibilities **in each slot**
contains at most \(2^b\) shifts. Both promises hold after conditioning
on the independent information above. A small register with an
unrestricted classical transcript selecting new tables may violate
these promises. The oracle is the sole access to \(y\). Direct arithmetic
on \(X=Zy\), joint access to both challenges of a scoring pair, and
square testing from \(p,d\) alone are outside this bound.

## Finding a root in a successful circuit

Call an address exceptional when \(a^2=4d\bmod p\).
In a comparison circuit replace every exceptional reply by the fixed
positive unit reply. Let \(\epsilon\) be the correlation bound for that
circuit proved below. If the real circuit has absolute correlation
\(c=|\mathbb E F\chi(t)|\) and uses \(T>0\) query slots, do the following.

1. Draw an ordinary challenge and a uniform slot in \(\{1,\ldots,T\}\).
2. Run the real circuit up to that call. Measure the enable and address
   registers immediately before the oracle.
3. For an enabled address decode \(a\). If \(a^2=4d\bmod p\), return
   \(a/2\bmod p\).

The chance of returning a checked root is at least
\[
 \boxed{\displaystyle \frac{\max(c-\epsilon,0)^2}{16T^2}} .
\]
This also holds for correlation averaged over the public parameters,
with success averaged over the same draws. The [paired score](sign_game.md)
with independent calls and uniform units needs \(c\ge\sqrt{0.9}\)
for 95% success. At \(T=1537000\) with a fixed 128-bit catalogue,
the resulting lower bound exceeds \(2.38\cdot10^{-14}\) per attempt.
This extraction locates the source of correlation. Its guaranteed
probability at the upper query limit is very small.

To prove the bound, purify the circuit and let \(w_j\) be the squared
norm on enabled exceptional addresses before slot \(j\) in the real run.
The two oracle unitaries differ there by operator norm at most two
and agree elsewhere. Telescope, taking a real prefix and a modified
suffix at each replacement. The final states differ in norm by at most
\(2\sum_j\sqrt{w_j}\). A sign observable has norm at most one, so
its mean changes by at most twice that distance. Averaging and using
Cauchy–Schwarz gives
\[
 c-\epsilon\le4\sum_j\mathbb E\sqrt{w_j}
 \le4T\sqrt{\mathbb E\sum_j w_j/T}.
\]
The last average inside the square root is exactly the measurement
success probability. The comparison circuit is only a proof device.
The procedure pays for running the real prefix and decoding and
checking the measured shift.

## Correlation after replacing the exceptional replies

Let \(A\) be the union of all remaining shifts, \(m=|A|\).
Each equation \(y=a\) has at most two possible \(t\). Thus replacing
all remaining zero replies by positive units changes the correlation
by at most \(4m/(p-1)\), even for repeated coherent access.

Write \(h_a(y)=1-2[\chi(y-a)=-1]\). For any \(k\) distinct remaining
shifts, \(k\ge1\), the [signed fiber identity](sign_game.md) gives
\[
 (p-1)\mathbb E_t\chi(t)\prod_{a\in S}h_a(y)
  =\sum_y(\chi(y-2r)+\chi(y+2r))\prod_{a\in S}h_a(y).
\]
Replacing \(h_a\) by \(\chi(y-a)\) costs at most \(2k\) in the sum.
The result is the sum of two complete quadratic character sums of
squarefree polynomials of degree \(k+1\), since the exceptional shifts
were removed. Each has magnitude at most \(k\sqrt p\) by the Weil
bound. The empty product has zero correlation.

On the entire sign cube indexed by \(A\), give the circuit arbitrary
signs and set every unit bit to one. Each query matrix is affine in
the signs, including on controlled calls. Starting from an independent
state, amplitudes have degree at most \(T\). Measuring a sign gives a
multilinear polynomial of degree at most \(2T\), reducing squares to
one. The mean sign lies in \([-1,1]\) for every assignment because
the oracle is unitary on the whole cube. Parseval therefore bounds
the squared Walsh coefficient sum by one. If at most \(N\) Walsh
monomials can appear and \(L=\min(m,2T)\), Cauchy–Schwarz and the
moment estimate yield
\[
 \epsilon\ \le\ \frac{4m}{p-1}+
       \sqrt N\,\frac{2L(\sqrt p+1)}{p-1}.                    \tag{1}
\]
Here \(\epsilon\) may be taken to be the right-hand side.

## Numerical bounds

For \(M=2^b\) fixed addresses take
\(N=\sum_{j=0}^{\min(2T,M)}\binom Mj\). At 28 bits use \(N\le2^M\).
For \(0<x\le1\) the binomial theorem gives
\(N\le(1+x)^M x^{-2T}\). At 29 bits take \(x=3/16\) and use
\((19/16)^4<2\) and \((16/3)^{12}<2^{29}\).
For 32, 64 and 128 bits evaluate the bound at the indicated maximum
\(T\) using \(x=2T/M\). This gives
\(\sqrt N\le(eM/(2T))^T\). Using \(e<11/4\) bounds its base by
\(2^9,2^{43},2^{108}\), respectively.

With changing catalogues, every amplitude monomial chooses one of at
most \(M\) addresses or the constant in each slot. Products of two
amplitudes therefore use at most \((M+1)^{2T}\) monomials. Thus
\(\sqrt N\le(M+1)^T<2^{128T+1}\) in the moving row.

In the [Riesel block](paired_band.md), \(\sqrt p>2^{166096419}\).
In all rows \(8L\le2^{31}\) and \(8m<2^{153}\). Thus the first
term in (1) is below \(2^{153}/p\) and the second is bounded by
\(2^{31}\sqrt N/\sqrt p\). Substitution gives the stated bounds.

## Multiplicative addresses

There is also an exact obstruction to encoding the local square
classes with one multiplicative Jacobi phase. For known units \(a_i\)
and binary \(x_i\),
\[
 \chi_n\left(s\prod_i a_i^{x_i}\right)
   =\chi_n(s)(-1)^{\sum_i x_i[\chi_n(a_i)=-1]} .
\]
When \(\chi_n(s)=1\) every such phase is independent of the square
class of \(s\). A Fourier measurement over the binary addresses
recovers the already computable parity vector. For example, modulo
55 the full Jacobi tables at \(2x\) and \(4x\) agree for every \(x\),
although only 4 is a square. This identity concerns those phase labels.
A map distinguishing the separate local characters would give a
different oracle.

## Checks

The [replay](sign_probes.py) checks 7,776 signed moments over six
small primes, an explicit multiplicative collision, and the exponents
in the table. Integer-amplitude simulations evaluate 1,200 sign truth
tables for ten controlled circuits with up to three oracle slots.
They check Walsh degree and Parseval, compare the predicted correlation
with direct enumeration over hidden inputs, and check both the unit-bit
correction and the extraction inequality. [Recorded checks](sign_probes.json)

    rtk proxy nice -n 19 uv run --offline --no-project --python 3.12 python -B sign_probes.py
