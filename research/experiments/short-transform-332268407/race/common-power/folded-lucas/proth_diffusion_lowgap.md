# A second evaluation of the same upper paths

At exponent \(m=332192807\) the low-gap band \(B_{2,1}\) is
**one**, as is \(B_{3,1}\). The same calculation gives a second
linear equation for each multiplier with known representation
parity at \(9+h2^m\). These equations combine the original
bands without introducing another low-residue test.
[Replay](proth_diffusion_lowgap.py)

## Signed response

Write \(M=2^{m-4}\), \(1\le h\le H<M\), \(M\ge4\).
Use the [upper paths](proth_diffusion_bands.md) with
\(x>0,\ [t^A]D_x(t)=1\). Count their parities as \(B_{d,e}\)
after the same low-residue disjointness check. In detail, set
\(\sigma=\operatorname{lowbit}(x)\), require \(\sigma\) to be a
power of four, and write
\[
 x-4A-\sigma=-dM+y_0,\qquad
 3x-4A-\sigma=-eM+z_0,\qquad
 0\le y_0,z_0<M,\qquad y_0\,\&\,z_0=0.
\]
Always \(1\le e\le d\le3e\). For the second equation include
all \(e\le H\), so \(d\) can exceed \(H\). The bound
\(4A-3x\ge A\) allows truncation to \(A\le HM<M^2\).

In the transformed variable \(T\), a pair contributes at index
\(u\) according to the following table. Negative operands use
infinite two's complement.

| Shift in \(h2^m+\text{shift}\) | Pair test |
|---|---|
| 1 | \(u\ge d,\quad (u-d)\,\&\,(u-e)=0\) |
| 9 | \(u\ge e,\quad (u-d)\,\&\,(u-e)=0\) |

Include the same empty-path term at \(u\) in each row when \(uM\)
is a power of four. Substitute \(T=\Delta(q)\) and read
\([q^h]\) to obtain the parity of positive odd/even two-square
representations for the indicated integer.

For \(3\mid h,\ 9\nmid h\) the second parity vanishes since
\(9+h2^m\) has valuation one at three. At \(h=9r\) the second
parity equals the first parity at \(r\), by dividing both
coordinates by three.

## Derivation

Let \(t=\Delta(q)\), \(L=\sum_{j\ge0}t^{2^j}\), so
\(L(1+L)=t\). The [Lambert product](../tower.md) gives
\[
 X(q^4,q)=t(1+L)^2,\qquad X(q^4,q^3)=tL^2.
\]
Indeed the two residue classes of odd divisors up to sign
modulo eight give sum \(t\) and product \(t^4\). The first
series starts in degree one and the second in degree three.
The [bivariate identity](proth_eta_split.md) then gives
\[
 \Theta(q^4,q^a)=\sum_{i\in\mathbb Z}q^{4i^2+ai}
  =\sum_{x\ge0}D_x(t^4)t^{-3x}
  \begin{cases} L^{2x}&a=1,\\ (1+L)^{2x}&a=3.\end{cases}
\]
Multiplying by \(S(t)=\sum_{j\ge0}t^{4^j}=\sum_{n>0}q^{n^2}\)
and taking degree \(hM\) counts
\[
              (8i+a)^2+(4n)^2=h2^m+a^2 .
\]
Every positive odd/even solution appears once. Reducing
modulo eight forces the even coordinate to be divisible by four.
The odd coordinate has a unique sign giving
residue \(a\bmod8\) by reducing the equation modulo sixteen.

For a fixed \(x,A,\sigma\) from the series, put
\(z=uM-4A+3x-\sigma,\ y=z-2x\). Negative \(z\) gives zero.
For \(z\ge0\) formal residue substitution \(t=L(1+L)\)
has derivative one in characteristic two and gives
\[
 [t^z]\,(1+L)^{2x}=[L^z]\,(1+L)^{2x-z-1}.
\]
By Lucas this is one exactly when \(z\) is a binary submask of
\(2x-z-1=\mathord{\sim}y\), giving \(y\,\&\,z=0\).
For a negative exponent the same test follows by adding a
power of two larger than \(z\) and the absolute exponent. The
factor this introduces has constant term one and its next term
above the required degree. For \(L^{2x}\) the coefficient is
zero when \(y<0\), and for \(y\ge0\) the same substitution
gives \([L^y]\,(1+L)^{-z-1}\), again the disjointness test.

The [valuation argument](proth_diffusion_bands.md) still applies.
For \(k=\nu_2(x)\), the upper digits force \(2^k\mid A\)
and \(4^k\le A<M^2\). Thus the first set bit of \(x\)
lies below \(M\). If the shift from \(S\) differs from that
bit, \(y,z\) share the smaller of the two bits, regardless of
the sign of \(y\). Consequently the shift is forced and the
high test is exactly the one in the table. The substitution
after taking the \(M\)-section is legitimate since
\(\Delta\) has only odd exponents and \(M\) is a power of two.

### Difference of the two responses

For \(\delta=d-e\) set \(\ell=\sum_{j\ge0}T^{2^j}\).
The XOR of the two row polynomials is
\[
       T^e Q_\delta(T),\qquad
 Q_\delta=(1+\ell)^\delta+\ell^\delta,\qquad
 Q_0=0,\quad Q_1=1,\quad Q_{j+2}=Q_{j+1}+TQ_j .
\]
This follows by the same coefficient calculation with \(2x\)
replaced by \(\delta\). For \(\delta>0\) only degrees
\(r<\delta\) with \(r\,\&\,(r-\delta)=0\) survive, and
\(r\subseteq\delta-r-1\) even gives \(2r<\delta\).
Thus gap zero cancels and gap one contributes precisely \(T^e\).
The other gaps enter through explicitly known polynomials.

## The first gap-one band

At \(h=1\) the XOR just derived equals \(B_{2,1}+B_{3,1}\).
In \(B_{3,1}\), \(d=3,e=1\) requires \(x>M/2\), while
\(4A-3x+\sigma\le M\) gives \(x\le M-1\).
Write \(x=M/2+r\). Since the first digit \(d_0\le x<M\)
is a submask of \(2x+1\), it satisfies \(d_0\le2r+1\).
Then \(A\ge2x-d_0\ge M-1\). Substitution back into the
inequality gives \(x=A=M-1\). Its only path has \(d_0=M-1\)
and all later digits zero. The low residues are \(2,0\).
Hence \(B_{3,1}=1\).

At the target exponent the two parities vanish. In each row
below the integer \(N\) has \(p\) to exactly the first power
and \(N/p\) is a nonsquare modulo \(q\). Thus the number of
divisors of \(N\) divided by two is even, which gives the
[two-square parity](../tower.md).

| \(N\) | \(p\) | \(N\bmod p^2\) | \(q\) | \((N/p)\bmod q\) |
|---|---:|---:|---:|---:|
| \(1+2^m\) | 3 | 6 | 5 | 3 |
| \(9+2^m\) | 19 | 190 | 3 | 2 |

This proves \(B_{2,1}=1\) for this exponent. The bit depends on
the exponent and is zero at \(m=9,11\).

## Checks

The replay verifies 512 coefficients of each theta specialization
by expanding the two powers of \(L\) and \(1+L\). It checks both
band responses against independent integer square enumeration
for 172 outputs, using all multipliers through 29, 29, 13, 9,
5 and 1 at exponents 9, 10, 11, 12, 13 and 15, respectively.
The checks include the unique boundary path, the identities at
multiples of three and the target modular certificates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_lowgap.py
~~~

The low-priority single-thread replay used 0.3813 internal CPU
seconds, 0.50 seconds elapsed and 37,912,576 bytes peak resident
memory. GPU and Colab use was zero. The remaining band sums at
multiplier 29 still require evaluation.
