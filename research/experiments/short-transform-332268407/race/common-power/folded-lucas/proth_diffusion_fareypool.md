# A complete norm test for 67,108,864 new candidates

Take
\[
 u=166\,096\,403,\quad B=2^u,\quad T=2^{26},\quad
 s_t=3073+6t,\quad n_t=1+58(Bs_t)^2,\quad 0\le t<T .
\]
The numbers have **100,000,008 through 100,000,018 digits**.
The exponent \(2u+1=332\,192\,807\) is the same as in the
[earlier linear progression](proth_eta.md). The smallest new
multiplier \(29\cdot3073^2\) exceeds the earlier maximum \(3T-1\).
A short sieve by all primes through \(2^{17}\) proved
**47,491,919 composite**, leaving **19,616,945 unresolved**.
[Pool replay](proth_diffusion_fareypool.py) ·
[Exact interval calculation and cost targets](proth_diffusion_fareyhash.md)

The [positive determinant-58 proof](proth_diffusion_fareywhole.md)
at \(S=Bs_t\) gives two tests on each entire candidate.

* The parity of all positive points \(x^2+58y^2=n_t\) is
  \(\tau(n_t)/2\bmod2\). It can include composite hits.
* The parity of primitive positive points is the primality bit.
  Indeed the number of such points is \(2^{\omega(n_t)-1}\).
  Since \(n_t=2\bmod3\), any prime power \(p^e=n_t\) has odd
  exponent. The odd geometric sum then forces \(2^{2u+1}\mid p-1\).
  But \(29s_t^2\le4\,701\,829\,637\,611\,875\,029<2^{63}\)
  implies \(2^{2u+1}>\sqrt{n_t}\). This rules out \(e>1\).

Here \(n_t\equiv5\bmod12\). Thus a prime must satisfy
\(3^{(n_t-1)/2}\equiv-1\bmod n_t\) by quadratic reciprocity.
This congruence also proves primality by Proth's theorem.
Each prime divisor would have order of three divisible by
\(2^{2u+1}\). Discovery still requires a recorded proof and
independent verification under the [EFF rules](https://www.eff.org/awards/coop/rules).

## One pair of arithmetic progressions per positive form

Write \(S=B s_t\). For each
\[
 g\in\{1,29\},\quad b,c>0,\quad b\ {\rm odd},\quad
 \gcd(b,c)=1,\quad d=g b^2+(58/g)c^2,\quad 29\nmid d,
\]
test
\[
                d<\sqrt{n_t},\qquad g b S\equiv\pm c\bmod d.       \tag{1}
\]
Each factor pair except \((1,n_t)\) occurs exactly once at
its smaller divisor. To count primitive points, keep only
\(\gcd(d,n_t/d)=1\), the unitary divisors. Include the known
pair once for every label in both versions.

To prove (1), note first that \(gb\) and \(c\) are units
modulo \(d\) and \((gb)^2\equiv-58c^2\bmod d\). Either sign
therefore forces \(d\mid n_t\). Conversely take \(1<d\mid n_t\)
and reduce the primitive lattice \(P\equiv S^{-1}R\bmod d\)
as in the [divisor lift](proth_diffusion_fareywhole.md).
It yields \(P^2+58R^2=q d,\ q=1,2\). Here \(P,R\) are both
nonzero. A common odd prime would either divide \(d\) and
contradict the unit property of \(R\) there, or divide \(q\).
For \(q=1\), use \(b=|P|,\ c=|R|\). For \(q=2\), \(P\) is
even and \(R\) odd. Use \(b=|R|,\ c=|P|/2,\ g=29\) and
\(58S^2\equiv-1\bmod d\) to get (1).

For uniqueness, each matching row gives a signed vector
\((P,R)\) in that lattice with \(q=1\) or 2, choosing
\((\pm b,c)\) or \((\pm2c,b)\). The determinant of two such
vectors is a multiple of \(d\). Its absolute value is at most
\(2d/\sqrt{58}<d\). The vectors are collinear. Different types
would require a rational ratio of squared lengths equal to two
with rational square root. Equal types agree up to signs. This
argument also applies to any root of \(1+58S^2\bmod d\), by
choosing a positive representative \(S\) prime to three in that
class. Every \(d\) represented above is coprime to six since
\(-58\) is a nonsquare modulo three.

The two allowed label residues are consequently
\[
 t_\pm=\big(\pm c(gb\,2^u)^{-1}-3073\big)6^{-1}\bmod d .
\]
Start at the first label in each progression with
\(s_t>\lfloor d/\sqrt{58}\rfloor/2^u\). All labels qualify
when \(d\le2^{17}\). Every full period contributes two hits
and vanishes in the raw parity. At a partial period of length
\(r=T\bmod d\), only \([t_+<r]\oplus[t_-<r]\) remains.

## Actual finite calculation

| Quantity | Result |
|---|---:|
| Odd moduli \(1<d\le131\,072\) with roots | 8,383 |
| Opposite root pairs | 10,593 |
| Pairs with odd total across all labels | 2,949 |
| Divisor incidences including composite divisors | 98,856,231 |
| Prime incidences | 81,969,031 |
| Labels with a prime factor through the cutoff | 47,491,919 |
| Remaining labels | 19,616,945 |

At each odd \(d>1\) the predicted root count is zero if
\(29\mid d\) or some prime factor has \((-58/p)=-1\).
Otherwise it is \(2^{\omega(d)}\) by simple lifting and CRT.
The replay verified every root by positive powering and checked
the distinct total at every odd modulus through the cutoff.
A separate prime enumeration using FLINT square roots directly
on the candidate polynomial matched the entire sieve. The
SHA-256 of the \(T\) bytes in label order, one for an unmarked
label and zero for an exclusion, is

~~~text
19c0e5d499f5dd7d483a5a05ce6a322a3b2f9cf7ad0243d24f51b14dfcf3ed01
~~~

The counts in successive eighths are 2,452,777, 2,451,838,
2,451,661, 2,451,707, 2,452,095, 2,451,834, 2,452,172 and
2,452,861. A complete small calculation over 384 labels matched
all 497 additional divisor pairs by factorization. Direct norm
points also matched through \(u=5\) on those controls. One raw
false hit occurred. Ten primes in the range of the Proth check
passed the independent base-three verification.

## Supply model

For the polynomial in \(t\), let \(\chi=(-232/\cdot)\).
At odd \(p\ne29\) there are \(1+\chi(p)\) roots, including
zero roots at three. There are none at two or 29. The
Bateman–Horn constant is
\[
 \mathfrak S=
 2\frac{29}{28}\frac1{L(1,\chi)}
 \prod_{p>2,\ p\ne29}
   \left(1-\frac{\chi(p)}{(p-1)(p-\chi(p))}\right).
\]
This factors each generic Euler term
\(1-\chi(p)/(p-1)\) into \(1-\chi(p)/p\) and an absolutely
convergent correction. The discriminant \(-232\) has the
two reduced classes above and two units. The imaginary
quadratic class number formula gives
\(L(1,\chi)=2\pi/\sqrt{232}\). Truncating the correction at
\(Z=2^{17}\) costs at most \(2/(Z-1)\) in its logarithm,
by comparison with the sum of \(2/(j-1)^2\) for all \(j>Z\).
The replay uses 128-bit ball arithmetic, giving
\(6.13568<\mathfrak S<6.13588\).

Using the extreme logarithms of the candidates gives a model
mean of 1.78824–1.78830 primes over the interval. The exact
sieve survival fraction can replace its local density
\(\prod_{p\le Z}(1-\#\mathrm{roots}/p)=0.29231855\ldots\)
by multiplying this mean by the ratio of observed to expected
survivors. This gives 1.78822–1.78828. These ranges bound
only the stated numerical recipes. The polynomial has an
enormous coefficient relative to the interval. Its finite
prime yield is unknown and the model error could dominate.

At a mean of 1.78825 spread independently and uniformly over
the 19,616,945 survivors, 50% odds would take 7,603,764 direct
tests. Pricing each full proof and one replay at 2,300,000
seconds gives about 554,562 T4-years. The price rounds up
the earlier estimate to allow for somewhat larger multipliers.
Both the density and speed require verification for this family.

## Resources

The final low-priority single-thread M4 replay used 0.2055
internal CPU seconds for small controls, 0.9190 for the
sieve, 0.7130 for independent verification and 0.0129 for
the model. It took 2.35 elapsed seconds and 127,811,584
peak resident bytes. The first run completed the sieve and
stopped during conversion of a ball arithmetic integer for
printing. That run and pilots were additional. GPU and Colab
use was zero. The code regenerates the sieve in memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareypool.py
~~~
