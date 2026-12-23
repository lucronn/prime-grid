# One unperiodized complex Mellin coefficient for the entire finite list

There is a deterministic tradeoff for the [wide Proth list](proth_cm58wraplogroot.md).
One complex number encodes a separate decision for every one of
the \(2^{28}\) positions. Decoding works with adjacent primes,
any number of primes, or none. The coefficient is a finite
Dirichlet logarithm at a single large real argument. A four-phase
twist separates the two index parities and gives opposite signs
to successive bits on each channel.

The [replay](proth_cm58wraplogmellin.py) decoded all 208 labels
across five overlapping small lists. The approach trades the
[Gaussian scan's](proth_cm58wraplogscan.md) 2,305 or 7,041
frequencies for a much higher precision requirement. A sufficient
working precision for a direct balanced product is **2,681,930,547
bits per real mantissa** with separate exponents. The initial
residue space still has \(2^{332192807}\) entries. The scalar
does not give a practical prize-size calculation.

## Removing the small Euler factors

Put \(M=332192807,\ Q=2^M,\ D=3Q,\ a=1+2Q,\ Z=2^{28}\),
\(n_i=a+iD,\ x_i=n_i/D\). Use
\[
 B=Z+192,\qquad s=\lceil7B/20\rceil=93952477 .
\]
Call an integer rough if it has no prime factor through B.
The [archived trial mask](proth_cm58wraplogroot.md) stops at Z.
The extra interval has eleven primes, each giving just one
residue \(i=(-2-2^{-M})/3\bmod p\). Checking their positions
against the original wide mask found two previously surviving
labels with divisors in this interval.

| Index i | Verified divisor |
|---:|---:|
| 96,512,516 | 268,435,493 |
| 90,363,888 | 268,435,523 |

These counts use the original mask as the reference. The
[later archive merges](proth_cm58wraplogarchive.md) are separate.

In the formal algebra \([m][n]=[mn]\) write
\[
 A=\sum_{n\ {\rm rough}}[n],\qquad
 A_D=\sum_{n<D,\ n\ {\rm rough}}[n],\qquad
 b(n)=[n]\log A_D.
\]
As in the finite scan, \(\log A_D=\log A-\sum_{j\ge1}T^j/j\)
for \(T=(A-A_D)A^{-1}\). Every nonconstant term of \(A^{-1}\)
has index above B. Consequently below \(DB<D^2\) the only
correction to the logarithm is subtracting one at each rough
integer above D.

For \(0\le i<B\), the \(n_i\) are 2 modulo 3. They cannot be
proper powers since an odd power equal to one modulo Q forces
its base to be one modulo Q, already too large when cubed.
The first candidate has the divisor 97. Hence
\[
 b(n_i)=-c_i,\qquad
 c_i=[\,n_i\text{ is rough and composite}\,].
\]
Every prime in the list is above B. Once the bits \(c_i\)
are read, the primes are exactly the rough positions with bit
zero. A reported prize candidate can be proved independently
by the base-three Proth test.

## The readout and decoding margin

Let \(\iota=\sqrt{-1}\) and take
\[
 Y=-\sum_{i\ge0}\iota^i b(n_i)x_i^{-s}.
\]
For even i use the real part and for odd i use the imaginary
part. Subtract the contributions of the previously recovered
bits on the same channel. Divide by \(x_i^{-s}\) and multiply
by \((-1)^{\lfloor i/2\rfloor}\). The result, up to the tail
and numerical errors, is
\[
 z_i=c_i+\sum_{\substack{j\ge1\\i+2j<B}}
          (-1)^j c_{i+2j}(x_i/x_{i+2j})^s.
\]
For \(i+2j<B\), integrating \(1/x\) from \(x_i\) to
\(x_{i+2j}<B\) bounds the ratio by
\(q^j,\ q=\exp(-2s/B)\le e^{-0.7}\).
If \(c_i=0\) the upper bound is \(q^2/(1-q^2)\). If
\(c_i=1\) the lower bound is \(1-q/(1-q^2)\).
**Test against \(1/3\)**. The two margins exceed 0.00602
and 0.00754 at the target. The same bounds work inductively
after every correct subtraction. The final 192 auxiliary bits
need no decoding.

The absolute norm at two restricted to the target satisfies
\(\sum_i |b(n_i)|x_i^{-2}<8\). To see this, the infinite
logarithm has coefficients at most one. For each \(T^j\)
fix everything except one copy of \(A-A_D\). At most one
integer per interval of length D is eligible and it is above D.
Its scaled norm is bounded by \(\zeta(2)\). Every remaining
such copy has full norm at most \(1/(D-1)\) and the inverse
has norm at most \(\alpha=\pi^2/9\). Sum the geometric series,
including the infinite log's possible index below D.
For the omitted terms \(i\ge B\) the error after multiplying
by \(Z^s\) is therefore at most
\[
 8 B^2 (Z/B)^s < 3.8\cdot10^{-12}.
\]
This scaling covers every division by \(x_i^{-s}\) for \(i<Z\).

## Two independent implementations

**Character method.** On odd units modulo \(4Q\) take
\(\chi(-1)=1,\ \chi(5)=e^{2\pi\iota/Q}\).
Since \(5^{Q/4}=1+3Q\bmod4Q\), by induction starting at
\(Q=8\), one has \(\chi(1+Q)=-\iota\) and
\(\chi(n_i)=-\iota^i\). Thus
\[
 Y=\frac{D^s}{Q}\sum_{\psi\bmod D}\overline{\psi(a)}
      \log\left(\sum_{n<D,\ n\ {\rm rough}}\chi(n)\psi(n)n^{-s}\right).
\]
The nonconstant input norm is below \(\pi^2/9-1<0.1\),
so the principal log agrees with the convergent series. The
replay uses FLINT complex ball transforms on the powers of
five and explicit signs modulo four and three.

**Integer carries.** Represent an odd n by its residue
\(v=n\bmod D\) and the phase
\(\iota^{\lfloor n/D\rfloor v^{-1}\bmod4}\).
On basis elements use
\[
 e_u e_v=\iota^{\lfloor uv/D\rfloor w\bmod4}e_w,\qquad
 w=uv\bmod D .
\]
Expanding the product of two lifted residues verifies the
rule since \(D=0\bmod4\) and an odd residue is its own inverse
modulo four. At \(n_i\) the phase is \(\iota^i\). The initial
table has real weights \(n^{-s}\) only at rough \(n<D\).
Multiplications rotate by quarters of a turn, so all phase
changes use only swaps and sign changes.

Use the [dyadic product](proth_cm58wraplogroot.md) \(F_t\)
over characters modulo \(2^t\) twisted into this input.
Starting at \(F_1=A_D\), split into E and O by the next
residue bit and take \(F_{t+1}=E^2-O^2\), using the carry
rule. The coefficient at a of \(-D^s\log F_M/h\) is Y,
where \(h=Q/2\). The replay instead reads \(-D^s F_M/h\).

Indeed \(\log F_M\) is h times the projection of the input
log onto integers \(1\bmod Q\). The preceding norm argument
with step Q gives \(\|\log F_M\|_2<3/Q\) in the ordinary
absolute Dirichlet norm. Thus the excess of the exponential
over its first two terms has norm below \(6/Q^2\) and starts
at integer indices above \(Q^2\). At the selected coordinate
the constant term is absent. The resulting additional error
in \(Z^sY\) is bounded by
\[
 \frac{(3ZQ)^s}{h}\,\frac6{Q^2}\,(Q^2)^{2-s}
 =12 Q(3Z/Q)^s < 2^{-2000}
\]
at the actual parameters.

## Working precision for direct balanced products

Use \(r=513/512,\ V=2^t,\ h_t=V/2\).
The absolute Dirichlet norm at r of the rough inverse is at most
513 and that of \(A-A_D\) is at most \(512(D-1)^{1-r}\).
For the projection onto \(1\bmod V\), fixing all but one
copy of \(A-A_D\) bounds that copy by
\(512(D-V)^{1-r}/V\) by integral comparison. Summing the
remaining geometric factors, multiplying by \(h_t\), and using
\(D-V\ge2Q\) bounds the effect of the finite input on the
log norm by \(512\cdot513(2Q)^{1-r}<2^{-600000}\).
The infinite rough log has only prime powers and its projected
contribution is at most \(256.5\cdot2^{-t/512}\).

The [balanced summation estimate](proth_cm58wraplogroot.md)
therefore applies with the extra \(2^{-600000}\) in each
log norm. It assumes correctly rounded starting powers, separate
exponents and relative rounding error at most \(2^{-p}\).
Each individual formal term here belongs to exactly one real
or imaginary component. Direct complex multiplication and
balanced sums add at most four more rounding stages to a path.
The same \(2^{30-p}\) path bound holds since \(M+8<2^{29}\).
The log-base-two amplification stays below 274000, giving
normalized norm error below \(2^{275000-p}\) after division by h.

Every contributing error term at a has a rough integer index
at least \(29Q\). Indeed the first nine candidates have the
respective divisors \(97,7,5,13,11,19,47,5,7\). Consequently
the absolute error in \(Z^sY\) is at most
\[
 (29Q)^r(3Z/29)^s\,2^{275000-p}.
\]
Using \(29^r<32,\ 3Z/29<2^{25}\), the choice
\[
 p=M+\lceil M/512\rceil+277000+25s
   =2,681,930,547
\]
puts this below \(2^{-1994}\). For decoding, retain the exact
candidate integers when forming the weights. Correctly rounded
weights and at most Z subtractions cost less than
\(2^{64-p}(3Z/29)^s\) after scaling, by bounding each
nonzero decoded term separately. Factored early positions
can be skipped. This precision estimate concerns direct
balanced products. The character formula has much greater
cancellation.

## Raw sampling at the real Mellin argument

Even supplying the principal character exactly leaves a large
variance. Define \(C_v\) to be the sum of
\(D^s\chi(n)b(n)n^{-s}\) on residue v. Removing the principal
term gives complex variance per scaled uniform nonprincipal draw
\[
 (1-1/Q)\sum_{v\ne a}|C_v-\overline C|^2,
 \qquad \overline C=(Q-1)^{-1}\sum_{v\ne a} C_v.
\]
This follows from character orthogonality after removing the
deterministic target term. The first prime above B is
\(p_0=268435649=B+1\). Its own coefficient contributes magnitude
\((D/p_0)^s>(3/2)^s2^{s(M-28)}\) at \(p_0\bmod D\).
At \(D-1\) the term below D has magnitude at most two.
The absolute tail above D in either class is below eight by
the same projected norm bound. These two classes alone give
variance above \(2^{2s(M-28)-3}=2^{62420668857127163}\).
The exact scalar encoding trades frequency count for precision
and is unsuitable for independent character sampling.

## Reduced checks

The first four cases used both methods and bounded their
difference times \(Z^s\) by 0.001. Every decoded bit agreed
with an independent FLINT primality test. The last positions
in the 32-label case at \(m=9\) and 64-label case at \(m=11\)
were the rough composites \(127\cdot383\) and \(443\cdot883\).
The timing columns give CPU milliseconds for each measurement
after initialization and for all direct primality tests.

| m | Z | B | s | Rough labels | Primes | Character | Carry fold | FLINT |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 16 | 48 | 17 | 5 | 4 | 2.500 | 18.924 | 0.006 |
| 9 | 32 | 64 | 23 | 11 | 9 | 2.728 | 22.532 | 0.005 |
| 11 | 32 | 64 | 23 | 12 | 11 | 12.381 | 362.685 | 0.012 |
| 11 | 64 | 112 | 40 | 20 | 15 | 22.707 | 521.767 | 0.011 |
| 13 | 64 | 112 | 40 | 23 | 16 | 105.367 | — | 0.024 |

Seven synthetic patterns including consecutive and alternating
bits checked another 3,584 decisions with a known tail. The
replay used 1.1148 internal CPU seconds, 1.48 seconds elapsed
and 64,012,288 peak resident bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogmellin.py
~~~
