# One exact coefficient from a run of ternary twos

One coefficient modulo \(3^{62}\) counts the primes in any subset
of the [7,152,386 remaining candidates](grid_proth_rising.md). For up to
three primes it gives their positions too. With that promise a 75-bit
version suffices. The formula is deterministic. It removes the random
multiplier, normalizing factor and collision probability of the
[earlier binomial test](proth_interval_kummer.md).

The actual coefficient at prize size remains unknown. The calculation
below still evaluates one distant modular power per label. **Compressing
the output has yet to reduce the cost of computing it.** [Replay](proth_interval_carry.py)

A [one-digit index](proth_interval_fastcarry.md) reduces the final
arguments to at most 123 trits each. A [related calculation](grid_companion_digit.md)
covers all 33 positions in the grid neighborhood.

## Reading a single label

Use the [interval](proth_binary_interval.md) with \(Y=2^m H\),
\(m=186964201,\ H=L^2,\ A_i=6i+5,\ n_i=1+Y/A_i,\ E=Y/2\).
Write \(n=n_i\). The prime condition is \(3^E=-1\bmod n\).
Fix
\[
 k=\lfloor\log_3Y\rfloor=209590347,\quad d=2^{316},
 \quad r\in\{47,62\},\quad
 \beta_n=\frac{2n-1}{dn}.
\]
The exponent of the series stays fixed. For a positive integer \(e\)
define the coefficient index
\[
 J(e)=3^{e-r+1}-3^{e-k-2r+2}.
\]
Then
\[
 [X^{J(E)}]\, (1+X)^{\beta_n}=
 \binom{\beta_n}{J(E)}\equiv [n\text{ prime}]\pmod{3^r}.
\]
The binomial expansion is over the 3-adic integers. A long block of
twos in the index forces a carry through at least \(r\) digits on
every miss.

## Proof and reduction

More generally let \(B=3^e\), \(S=3^{k+3r-3}\), and \(\ell=e-k-3r+3\).
It suffices that \(n>1\), \(\gcd(3,dn)=\gcd(d,n)=1\) and
\[
 n<3^k,\quad S<dn,\quad 3^\ell>2n-1,\quad B\equiv2n-1\bmod d .
\]
The result under these hypotheses is the indicator of \(B=-1\bmod n\).
At prize size \(Y/3<3^k\), \(n\le1+Y/5\), and
\(50331647\cdot 3^{183}<2^{316}\). The last congruence follows from
\(n=1\bmod d\) and \(2^{314}\mid E\).

Write \([x]_M\) for the least residue. Set
\[
 h=[(1-2n)3^{-\ell}]_{dn},\qquad t=(h+S)/d.
\]
Since \(h\equiv-S\bmod d\), \(t\) is an integer. We have \(0<t<2n\).
Also \(h\ne0\) by reduction modulo \(n\). The low \(\ell\) trits
of \(\beta_n\) represent the integer
\[
 a=\frac{2n-1+3^\ell h}{dn}\in[0,3^\ell).
\]
Therefore the part above them is \(-h/(dn)\equiv-t/n\bmod S\).
In particular \(t=n\) exactly when \(B=-1\bmod n\), since
\(dt\equiv S(B^{-1}+1)\bmod n\).

Remove \(\ell\) zero trits from the bottom of \(J(e)\) to get
\(J_0=(3^{k+r-1}-1)3^{r-1}\). At each removal \(3^r\) divides the
current lower argument. The [factorial cancellation](proth_interval_kummer.md#removing-the-long-factorial-prefix)
\(\binom{3u+b}{3j}=\binom uj\bmod3^r\) for \(0\le b<3\)
and \(3^r\mid3j\) applies at each step. The required precision on the
remaining top is \(r+\lfloor\log_3 J_0\rfloor=k+3r-3\) trits.
Thus the exact small-index formula is
\[
 \binom{\beta_n}{J(e)}\equiv \binom{[-t/n]_S}{J_0}\pmod{3^r}.
\]

* When \(t=n\), the top is \(S-1\), representing \(-1\) to sufficient
  precision. The answer is \((-1)^{J_0}=1\).
* Otherwise put \(Q=3^{k+r-1}\). If the first \(k\) twos of the index,
  starting at trit \(r-1\), all matched, then
  \(-t/n\equiv-z\bmod Q\) for some \(1\le z\le3^{r-1}\).
  But \(0<t<2n\) and \(n<3^k\) imply \(|zn-t|<Q\). This forces
  \(t=zn=n\), a contradiction. A mismatch starts a borrow that
  continues through the remaining twos, including the final \(r-1\).
  Kummer's theorem gives zero modulo \(3^r\). A top smaller than the
  index already gives zero.

The reduced top can still require **209,590,530 trits** for \(r=62\).
Computing \(h\) directly requires the large modular power. Its residue
modulo \(n\) also recovers \(3^{-e}\) by division by \(S\). The
small-index formula alone therefore gives no faster way to obtain it.

## Summing and recovering labels

For the integer weights \(w_i\) in the [decoder](proth_interval_kummer.md#decoding)
and any subset \(I\), the same fixed series gives
\[
 [X^{J(E)}]\sum_{i\in I}w_i(1+X)^{\beta_{n_i}}
   =\sum_{i\in I,\ n_i\text{ prime}}w_i\pmod{3^r}.
\]
Call **decode(value, 1, r)**. The \(r=62\) version has room for the
count in 15 trits and three power sums in 47 trits. For a count above
three, use subset counts to retain a nonempty half until at most three
remain. At \(r=47\), a larger count can alias. Any winning label would
then receive a direct Proth check and independent verification.

## Why an early scan cannot find the final value

Let \(e=2^{314}H u\) with \(u\) a positive integer. All hypotheses
above hold. A composite in this family never reaches minus one at
any exponent. The [signed cycle argument](proth_divisor_signed.md)
works here because \(n=17\bmod24\) and \(n<2^{2m}\). Indeed, if
\(3^e=-1\bmod n\), every prime divisor \(p\) has the same two-part
\(2^j\) in the order of 3, with \(j=1+v_2(e)\). Write \(p=1+2^j b_p\).
Then \((3/p)=(-1)^{b_p}\). The Jacobi symbol \((3/n)=-1\) forces
\(\sum_p v_p(n)b_p\) odd, giving \(v_2(n-1)=j=m\). A prime divisor
and its cofactor would both be 1 modulo \(2^m\), forcing primality.

At a prime the odd part of the order divides \(H\). The **entire**
coefficient stream is thus zero except at
\[
 u\equiv P\bmod 2P,\qquad P=2^{m-315}=2^{186963886}.
\]
There the value is the same unknown weighted total every time.
If any prime exists, the count stream modulo \(3^{15}\) has
\(P-1\) consecutive zeros followed by a nonzero value. Even a
homogeneous linear recurrence fitted just through that first nonzero
value needs order at least \(P\). This restriction concerns sequential
linear prediction of these outputs. Computing the endpoint directly
is a different problem.

## Checks

* Six literal rational products, up to 524,880 factors, agreed with
  the reduced formula and the direct minus-one condition, with success
  and failure at each precision \(r=1,2,3\).
* The viewer's center diagonal and the next segment beyond it supplied
  [small Proth controls](grid_proth_diagonal.md). Within each segment
  and two-adic class \(m\), use \(d=2^m,\ k=19\) and a common exponent
  \(2^{m-1}\operatorname{lcm}(h)\) for the odd multipliers \(h\).
  Every test satisfying the size inequalities agreed with FLINT and
  the individual Proth check. The first segment also agreed with the
  actual prime pixels.

| Precision | Original grid, primes / tested | Extension, primes / tested |
|---:|---:|---:|
| 1 | 558 / 3,636 | 525 / 3,643 |
| 2 | 556 / 3,631 | 525 / 3,643 |
| 3 | 536 / 3,497 | 525 / 3,643 |
| 4 | 100 / 669 | 401 / 2,822 |

* The illustrative 849-bit \(Y=2^{783}\operatorname{lcm}(5,11,\ldots,47)^2\)
  was chosen to have two hits. For all eight labels the 75-bit and
  99-bit reads gave 41165804103842537 and 590684294666254906057061.
  Both recovered indices 0 and 3. Another 264 evaluations checked
  the predicted positions and their neighbors in the same fixed series.
  This tests correctness on known inputs, with no inference about
  the frequency of primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_carry.py
~~~
