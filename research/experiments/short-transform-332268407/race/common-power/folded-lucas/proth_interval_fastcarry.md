# A single nonzero trit in the coefficient index

The [deterministic interval coefficient](proth_interval_carry.md) used a
run of over 209 million twos. Two fixed binomial series per label
allow one aggregate read at a pure power of three. After removing the
initial zero trits, each top argument needs **93 trits** for the
75-bit output or **123 trits** for the 99-bit output. This shortens
the terminal arithmetic. The direct method still needs distant
digits for each label. [Replay](proth_interval_fastcarry.py)

## Fixed prize-size parameters

Keep \(A=6i+5,\ Y=2^mL^2,\ n=1+Y/A,\ E=Y/2\) from the
[Proth interval](proth_binary_interval.md). Define
\[
 d=2^{316},\quad K=209590549=7\cdot2137\cdot14011,\quad D=3^K-1,
 \qquad \beta=\frac{2n-1}{dn},\quad \gamma=-\frac{15A}{D}.
\]
With \(W=1+X\) and either \(r=47\) or \(62\), the identity is
\[
 [X^{3^{E-r+1}}]\big(W^{\beta+\gamma}-W^\beta\big)
       \equiv [n\text{ prime}]\pmod {3^r}.
\]
The added series exponent is linear in the label. Its 3-adic trits
repeat the short word \(15A\), zero-padded to length \(K\). Since
the three displayed factors of \(K\) are pairwise coprime, coprime
to six and below the interval limit, \(K\mid L\), hence \(K\mid E\).
Use the [integer weights](proth_interval_kummer.md#decoding) on the
differences before summing. At \(r=47\) the decoder requires at most
three prime labels. At \(r=62\) it also gives the count for arbitrary
subsets, allowing subdivision if the count exceeds three.

## Two aligned cuts

More generally let \(B=3^e,\ R=3^{2r-2},\ M=B/R\), with \(e\ge2r-2\).
Write \(b=2n-1,\ \gamma=-z/D\) and \(y=z(B-1)/D\).
Assume \(n>1\), \(\gcd(3,dn)=\gcd(d,n)=1\), and
\[
 D\mid B-1,\quad 3\mid z,\quad B\equiv b\bmod d,\quad
 d>4R,\quad B>Rb,\quad B/(dn)<y<3B/(dn).
\]
Under these conditions the coefficient with \(e\) in place of \(E\)
detects \(B=-1\bmod n\). For the prize inputs \(n=B=1\bmod d\)
by the large powers of two in \(n-1\) and \(E\). Interval arithmetic
on \(2^{332192841}<Y<2^{332192842}\) gives \(6<D/(dY)<13\).
Thus \(y\,dn/B=15d(Y+A)(1-1/B)/D\) lies between 1.1 and 3.
The interval's Proth equivalence gives the prime condition.

Use least residues of 3-adic numbers and put
\[
 h=[-b/B]_{dn},\qquad a=[\beta]_B=(Bh+b)/(dn).
\]
Here \(0<h<dn\), \(h=-1\bmod d\), and \(h=dn-1\) precisely at
\(B=-1\bmod n\) by the Chinese remainder theorem. Furthermore
\(\gamma-y=-zB/D=0\bmod 3B\). Thus adding \(\gamma\) amounts to
adding \(y<M\) to the residue, through the trit at position \(e\).

The cuts at \(jM,\ 1\le j\le R\), separate consecutive blocks.
For any cut above \(a\),
\[
 jM-a=\frac{M(jdn-Rh)-b}{dn}.
\]
The integer \(jdn-Rh\) is positive and equals \(R\bmod d\).
If it equals \(R\), then \(R\mid j\) since \(dn\) is prime to
three. This forces \(j=R,\ h=dn-1\). The distance to that cut is
\((B-b)/(dn)<y\). In all other cases the integer is at least \(d+R\)
and the distance exceeds \(3B/(dn)>y\) since \(b<M,\ d>4R\).
Consequently the only crossing is the cut at \(B\) on a hit.

## Reduction to the short tops

Put \(u(\alpha)=(\alpha-[\alpha]_M)/M\). By factorial cancellation
of the low \(e-2r+2\) trits,
\[
 \binom{\alpha}{3^{e-r+1}}
 \equiv \binom{u(\alpha)}{3^{r-1}}\pmod{3^r}.
\]
Indeed \(\binom{3x+c}{3j}\equiv\binom xj\bmod3^r\) for \(0\le c<3\)
and \(3^r\mid3j\), by cancelling full unit periods in the product.
By [Vandermonde's identity](proth_interval_kummer.md#removing-the-long-factorial-prefix)
the reduced top is needed only modulo \(3^{2r-1}=3R\).

The cut calculation gives
\(u(\beta+\gamma)-u(\beta)=0\bmod3R\) on a miss and \(1\bmod3R\)
on a hit, since \((\gamma-y)/M\) is a multiple of \(3R\).
At a hit, \(a=B-\Delta\) with \(0<\Delta<y<M\), so
\[
 u(\beta)=-1+R/(dn).
\]
By Pascal's identity the difference of the two reduced binomials
is \(\binom{u(\beta)}{3^{r-1}-1}\). For \(r>1\) this last top needs
only \(2r-2\) trits, giving \(\binom{-1}{3^{r-1}-1}=1\).
For \(r=1\) the lower argument is zero.

## Checks and remaining cost

Six pairs of literal rational products covered a hit and a miss at
each of \(r=1,2,3\). At \(Y=2^{783}\operatorname{lcm}(5,11,\ldots,47)^2\)
the replay used \(K=736,\ z=6A\). Separate modular evaluations of both
tops on all eight labels gave 41165804103842537 at \(r=47\) and
590684294666254906057061 at \(r=62\). Both decoded labels 0 and 3,
the two primes by FLINT and independent Proth checks.

These checks use a direct jump. For \(0<p<q<M\) prime to three in the
denominator, the reduced top for \(p/q\) is \(-[{-p}/M]_q/q\).
The residue in this expression still involves a power at distance
\(e-2r+2\). The smaller top sizes measure the information needed after
this operation. The actual prize-size coefficient is unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_fastcarry.py
~~~
