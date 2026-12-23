# Combining Jacobi signs without losing the group to a zero

A single probe across all **67,108,864** quadratic labels returned
12 zero positions and sign \(+1\) on the remaining 67,108,852
positions. The probe was built from known witnesses. All twelve
positions were already excluded. Computing just those positions
by factoring the small norm and sieving was faster.
[Replay](proth_diffusion_fareyboxsign.py)

## Reducing to one progression

Write \(S_i=2^u(s_0+6i)\), \(n_i=1+58S_i^2\), \(u\ge3\).
Fix coprime integers \(a,b\), and put
\(D=b^2+58a^2,\ d=\operatorname{oddpart}(D)\).
Remove 29 from \(d\) if present to get \(m\).
It occurs only if \(29\mid b\), then with exponent one.
Also \(3\nmid D\), since \(-58\) is a nonsquare modulo 3.
As \(\gcd(b,m)=1\), for \(m>1\) set
\[
 t=b2^u\bmod m,\qquad c=(a+t s_0)(6t)^{-1}\bmod m.
\]
The [reciprocity formula](proth_diffusion_fareygenus.md) gives
\[
 \left(\frac{a+bS_i}{n_i}\right)=\gamma
 \left(\frac{c+i}{m}\right),\qquad
 \gamma=(-1)^{[2\mid D][a\bmod8\in\{3,5\}]+
                   [d\equiv3\bmod4][a\equiv3\bmod4]}
 \left(\frac{a}{d/m}\right)\left(\frac{6t}{m}\right).
\]
For \(m=1\) take all symbols modulo one to be \(+1\).
The gcd identity
\[
 \gcd(a+bS_i,n_i)=\gcd(c+i,m)
\]
holds with multiplicities. Indeed \(b^2n_i-D=58(bS_i-a)(a+bS_i)\),
\(b\) is coprime to \(a+bS_i\), and \(n_i\) is coprime to 58.

## Group calculation

Take an even width \(w\) with \(\gcd(w!,m)=1\). Check this by a
blocked interval product. For a block starting at \(k\), use
\[
 \prod_{1\le j<w,\ j\ {\rm odd}}
 \big[(2c+2k+w-1)^2-j^2\big]
 =4^{w/2}\prod_{j=0}^{w-1}(c+k+j).
\]
The left side is one polynomial evaluated at the squared centers
by multipoint evaluation. The extra multiplier is a unit square.
Use a direct interval product on a final short block.

Let \(H\) be the gcd of a block product with \(m\). At each
prime dividing \(H\), exactly one position is zero modulo that
prime. If \(j=-(c+k)\bmod H\) is inside the block, the only
hit is at \(j\), with gcd \(H\). Otherwise split into halves
and recurse with the gcd of the left half product with \(H\)
and its complementary divisor. Prime powers cannot straddle
the two halves. This recovers the positions and ordinary gcds.

## Restoring the product after deleting all zero slots

Let \(E\) be the zero slots inside a block of length \(\ell\)
and \(x=c+k\). For each \(j\in E\) saturate its gcd \(h_j\)
to
\[
 m_j=\gcd(m,h_j^{\operatorname{bitlength}(m)}).
\]
This collects the full prime powers of \(m\) supported at \(j\).
For any \(p\mid m_j\), substitute \(x=-j\bmod p\) in the
derivatives of the full and deleted products. Their ratio gives
\[
 \prod_{k'\notin E}(x+k')\equiv
 \frac{(-1)^j j!(\ell-1-j)!}
      {\prod_{k'\in E,\ k'\ne j}(k'-j)}\pmod p .
\]
The denominator is a unit. Multiplying by it instead of dividing
preserves every Legendre sign and therefore the Jacobi sign modulo
\(m_j\), including when \(m_j\) is nonsquarefree. The remaining
modulus \(m/\prod m_j\) sees only units. There the raw product
times the deleted product gives the desired sign. Finally apply
\(\gamma\) once per retained position. The output gives one
combined sign and the zero list. It discards individual nonzero signs.

## Verification

Across 1,024 reduced cases of 99,890 symbols, literal integer
Jacobi calculations agreed in every case. These included 772
zero positions, 198 groups with more than one, 30 recursive
splits, 530 positive and 494 negative combined signs.
The generator used seed 2026121831.

For \(u=166\,096\,403,\ s_0=3073\), multiply the seven quadratic
integers \(b+a\sqrt{-58}\) specified by the script, including
one repeated term, and divide the content 2. This gives
~~~text
a = 351921610479585082099934905
b = -908311954112708608785687343
m = 8008262161491646172762896691308134949356163192717223099
c = 6485476018903905552224913493784385763979856649206930017
~~~

| Prime | Multiplicity in \(m\) | Zero indices |
|---:|---:|---|
| 16,964,989 | 1 | 5,332 · 16,970,321 · 33,935,310 · 50,900,299 |
| 26,132,819 | 1 | 25,829,808 · 51,962,627 |
| 28,547,251 | 1 | 9,902,735 · 38,449,986 · 66,997,237 |
| 36,899,897 | 2 | 31,699,139 |
| 99,791,389 | 1 | 22,909 |
| 4,656,834,139 | 1 | 6,681,758 |

These primes occur in the [earlier norm rows](proth_diffusion_fareyjumprows.md)
at \(d=67160,68485,68241\) or the
[wider zero sieve](proth_diffusion_fareyboxzeros.md)
at \(Y^3\equiv7709,31\) or \(Y\equiv\pm9\).
Both orientations were covered there. The four quarter signs
were \(+1,-1,+1,-1\). An independent implementation deleted the
zero slots first, evaluating 96 prime-by-run interval products
with [blocked factorials](proth_eta_strassen.py). It reproduced
the twelve slots, counts and all four signs in 0.319311 CPU
seconds, 0.42 elapsed and 32,358,400 peak resident bytes.

## Cost

CPU milliseconds for Python and FLINT. The scalar reference
computes every individual sign. The cached version shares
\(\gamma,c,m\) across the interval.

| Length | Group | Scalar | Cached scalar |
|---:|---:|---:|---:|
| 4,096 | 0.273 | 22.991 | 3.178 |
| 65,536 | 1.145 | 363.324 | 50.373 |

The full group took 68.516 ms at width 16,384. Four quarters
at width 8,192, including direct checks of the factors, took
118.144 ms. Factoring this deliberately smooth norm took
1.176 ms and sieving took 0.024 ms. The group timing is for
one probe. A nonzero group sign supplies no known guarantee
that a prime is present.

The final single-thread low-priority M4 run used 0.720946 internal
CPU seconds, 0.98 elapsed and 55,214,080 peak resident bytes.
Exploratory runs and the independent check were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxsign.py
~~~
