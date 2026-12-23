# One bit of the two Proth powers

The low bit of the paired sum passes every prime. It also passed the
composite 161. On a list with an odd number of prime hits, an exact
streaming algorithm supporting arbitrary binary prefixes and a final
exponent offset needs **55,176,031,341,751,645 bits summed across
cuts** at \(m=332192810\). This limits compression in that reusable
algorithm. The particular prize test needs only zero prefix bits and
zero offset. Its one-bit cost remains open.
[Arithmetic replay](grid_return_word.py)

## The paired sum

Use \(d\mid 2^k-1,\ 0<d<2^m,\ n=1+d2^m\equiv17\bmod24\).
For each label write \(r_n(v)=3^v\bmod n\) in \([0,n)\). Put
\[
 F(v)=\bigoplus_n\big((r_n(v)+r_n(2^k v))\bmod 2\big),
 \qquad V=2^{m-1}.
\]
At a prime, 3 is a nonsquare. Euler's criterion gives
\(3^{(2^k-1)V}=-1\bmod n\) since \((2^k-1)/d\) is odd. The two
representatives sum to n, giving bit one. At a composite no prime
factor q can be one modulo \(2^m\). Otherwise \(n/q\) would also be
one modulo \(2^m\), forcing \(n\ge(2^m+1)^2\). Hence no prime
divisor can see \(3^{(2^k-1)V}=-1\), which requires order divisible
by \(2^m\). The full sum is coprime to n, even when its bit is one.

## Exact period and all parity strings

Let P be the lcm of the odd parts of the orders of 3 modulo all the
labels. This is a proof parameter. Each prime label has order with
two-part \(2^m\). Each composite has two-part at most \(2^{m-1}\)
by the divisor argument, since lifting to prime powers multiplies
the order by an odd factor. So \(T=P2^m\) is a period and
\[
 F(v+T/2)=F(v)\mathbin{\mathrm{xor}}(\#\text{prime hits}\bmod2).
\]
The shift fixes the second power for every label and the first power
for each composite. It negates the first power at each prime,
flipping parity because n is odd. At an odd number of hits the least
period therefore has two-part \(2^m\). Any smaller two-part would
make the least period divide \(T/2\).

For any fixed odd \(e_0\), take \(e=e_0+2Pj,\ 0\le j<2^{m-1}\).
With an odd number of hits, the strings
\[
       (F(e),F(2e),\ldots,F(2^{m-2}e))
\]
exhaust every binary string of length \(m-1\) exactly once. Two distinct
indices differing by \(2^a\) times an odd integer give exponents
differing by an odd multiple of \(T/2\) at step \(m-2-a\). Their bits
differ there and agree at every later step.

## One output with a late multiplier

Consider an exact reusable evaluator. Start with exponent 1, read
\(m-1\) bits from left to right with update \(v\gets2v+b\), then allow
any supplied nonnegative offset t and return the single bit \(F(v+t)\).
In a residue implementation this last operation multiplies the two
powers by \(3^t\) and \(3^{2^k t}\) respectively. The evaluator can
use any encoding and unlimited fixed advice. Everything retained from
the prefix must fit its state, with no rereading.

After i bits the exponent is \(2^i+u,\ 0\le u<2^i\). Give the same
all-zero suffix to two prefixes \(u,u'\). If the states coincide,
then for all t,
\[
 F(V+2^{m-1-i}u+t)=F(V+2^{m-1-i}u'+t).
\]
By periodicity \(2^{m-1-i}|u-u'|\) would be a period if the prefixes
differed. It lies strictly between zero and \(2^m\), impossible at
an odd number of hits. The \(2^i\) states require at least i bits of
capacity. Summing these widths gives \(m(m-1)/2\). This counts
capacity across boundaries. It yields the corresponding bit traffic
when a full fixed-width state is passed at every boundary. A machine
retaining state in place can have a different time cost.

## Checks

At \(k=12\) seven batches covered 207,120 exponent positions across
their periods. FLINT primality checks agreed with every full-sum
gcd. Direct orbit enumeration verified the half-period relation
and shortest-period two-part in every batch. For all four batches
with one hit, the replay enumerated every odd starting exponent,
checked the parity-string bijection separately in each class modulo
P, and compared all prefix rows over a half-period of offsets.

| m | Multipliers d | Primes | Least period | \(F(V)\) |
|---:|:---|---:|---:|---:|
| 4 | 1, 7, 13 | 2 | 2,520 | 0 |
| 5 | 5 | 0 | 66 | 1 |
| 6 | 1, 7, 13 | 1 | 1,344 | 1 |
| 7 | 5, 35 | 2 | 2,240 | 0 |
| 7 | 5, 65 | 1 | 24,960 | 1 |
| 8 | 1, 7 | 1 | 103,680 | 0 |
| 10 | 1, 13 | 1 | 66,560 | 1 |

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_return_word.py
~~~
