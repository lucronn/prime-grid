# Moving the same probes by a hidden uniform shift

Take a [trial survivor](proth_cm58support.md) \(n=1+58S^2\),
\(w=58S\bmod n\) and the [degree-sixteen polynomial](proth_cm58octic.md)
\(H\). Put \(D=\prod_{p^e\parallel n,\ e\ \mathrm{odd}}p\).
Choose up to 32 distinct pairs \((a,b)\) with
\(|a|,|b|\le32\), then draw a fresh uniform \(X\bmod n\).
Observe only the Jacobi symbols
\[
                   (H(X+a+bw)/n).
\]
This includes translating the [32 fixed inputs](proth_cm58shift.md)
together. Here the translation is random and hidden. The fixed
experiment used \(X=0\).

Grant the exact list of zero positions **at each prime divisor**
to a comparison process. It keeps those zeros and replaces
every other sign by an independent fair sign. The total
variation distance between the two joint laws of zero lists
and observations is at most
\[
                \min(1,2^{15}D^{-1/8}).
\]
For a squarefree prize input this is below \(2^{-41\,524\,089}\)
since \(D=n>2^{332\,192\,835}\). For \(D\ge2^{1024}\) it is
at most \(2^{-113}\). Any subsequent denoising or scoring has
the same upper bound on its change in event probability. The
zero lists may convey information. The statement concerns the
additional information in the nonzero signs. [Replay](proth_cm58noise.py)

## No nonempty product becomes a square

Every prime \(p\mid n\) exceeds \(2^{24}\). The largest prime
in the discriminant of \(H\) is 8,293. The shifts are distinct
modulo \(p\) because each nonzero difference has positive
norm at most \(59\cdot64^2<p\).

Dilate the variable and all shifts by the same nonzero
\(h\le4096\) so the least absolute residue of \(hw\) is at
most \(p/4097\). Such an \(h\) comes from a shortest circular
gap among the 4,097 multiples from zero to \(4096w\). The
dilated shifts fit in an interval of length at most
\[
                64\cdot4096+64p/4097 < p/16 .
\]
Work in an additive coset of \(\mathbf F_p\) in its algebraic
closure containing a dilated root of \(H\). There are at most
sixteen such roots in the coset, hence a circular gap of
length at least \(p/16\). Cut there. The roots can be lifted
to integer offsets of span at most \(p-p/16\) from a chosen
origin in that coset. Subtracting any of the selected shifts
gives combined span strictly below \(p\). The smallest
resulting offset comes uniquely from the smallest root and
largest shift. This gives a simple root of the product, since
different cosets cannot meet. The argument works for every
nonempty subset of probes.

## Conditional sign distribution

For each nonempty subset \(J\), the multiplicative Weil bound
on the product over \(J\) gives absolute normalized character
sum at most \((16|J|-1)/\sqrt p\le511/\sqrt p\).
Let \(Z_p\) be the set of positions with a zero at \(p\).
Its probability of being nonempty is \(q_p\le512/p\).
When \(Z_p\) is empty, conditioning can change the unnormalized
mean by at most \(q_p\) before dividing by \(1-q_p\).
All nonempty sign correlations on the remaining positions
therefore have a **common** absolute upper bound
\[
 M_p(Z_p)=
 \begin{cases}
 (511/\sqrt p+512/p)/(1-512/p),&Z_p=\varnothing,\\
 1,&Z_p\ne\varnothing .
 \end{cases}
\]
The first case is below one, so the expectation is at most
\(511/\sqrt p+1024/p\le512/\sqrt p\).

Condition on every \(Z_p\). The remaining positions are now
fixed. CRT independence persists because each condition is
local to one prime. Even exponents of a prime contribute a
positive sign at those positions. Thus every nonempty Walsh
coefficient of the conditional distribution is bounded by
\(\prod_{p\mid D}M_p(Z_p)\). Parseval and Cauchy–Schwarz
bound total variation from uniform on \(d\) surviving bits by
\(\sqrt{2^d-1}/2\) times this product. Average using independence
of the sets \(Z_p\) and use \(512\le p^{3/8}\).
This proves the bound, including cases where a zero at one
position changes the set of remaining Walsh coefficients.

One can add the distances over successive queries if each
set is chosen before the new independent hidden translation
and the bound holds at every history. Revealing the translation,
choosing new probes after seeing signs at that same translation,
or reusing translations across candidates with common divisors
would require a separate argument.

## Finite controls

For the six probes \(a=1,2,3,\ b=\pm1\) exhaust the possible
translations modulo each prime, form the joint distribution by
CRT and compute the exact distance. These controls use small
numbers below the prize sieve cutoff. The replay checked short
span after dilation and all 63 nonempty character-sum bounds
at each of the five prime divisors, with direct Jacobi spot checks.

| \(n\) | All factors pass CM | Probability of any zero | Total variation |
|---:|---|---:|---:|
| 59,393 | Yes, prime | 0.00161635 | \(63171/3801152\) |
| 13,063,923,713 | No | 0 | \(16355601/418045558816\) |
| 8,229,953,153 | Yes, composite | 0.00236245 | \(7092617/131679250448\) |

The single-thread nice-19 M4 replay used 0.10345 internal CPU
seconds, 0.39 elapsed and 65,159,168 peak resident bytes.
Development checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58noise.py
~~~
