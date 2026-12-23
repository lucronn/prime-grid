# Exact prime positions from two signed divisor sums

Take a prime \(P\ge2^{21}\), a positive even integer \(B\le\sqrt P/4\)
and \(N=1+BP^2\). Let \(\chi\) be completely multiplicative on the
divisors of \(N\), with values in \(\{-1,1\}\) and \(\chi(N)=-1\).
Define
\[
 S_m(N)=\sum_{d\mid N}\chi(d)d^m .
\]
Then
\[
 \boxed{\quad N\text{ prime}\quad\Longleftrightarrow\quad
                  S_1(N)=0\bmod P .\quad}
\]
If \(P=3\bmod4\) the same criterion holds for \(S_2\). At a prime
the valuation is exactly two. At a composite it is zero, including
when there are repeated factors. Both tests work for the known
prime \(P=2^{136279841}-1\) and the two families below.

The replay used one common divisor scan to recover all six prime
positions in a 60-label example. It also decoded three further
60-label lists from counts evaluated with known factors. The direct
scan at the size of the prize would take more than \(2^{166096419}\)
row visits on the linear family. The [interval algorithm](grid_record_skip.md)
skips most of these visits and still needs \(P-1\) rows.
The open step is computing the sums
at those indices without enumerating the possible divisors.

[Replay](grid_record_character.py) · [Wider range for the first power](grid_record_character_range.md) ·
[Two modular forms for the first power](grid_record_eta.md) ·
[Known prime](https://www.mersenne.org/primes/?press=M136279841)

## Excluding zeros at a composite

A nonunit proper divisor congruent to \(\varepsilon=\pm1\bmod P\)
would give \(N=(aP+\varepsilon)(bP+\varepsilon)\) with positive
even \(a,b\). Then \(P\mid a+b\), so
\[
 B=ab+\varepsilon(a+b)/P\ge(1-1/P)(a+b)\ge P-1,
\]
impossible.

Suppose \(q^e\parallel N\) and the corresponding geometric factor
of \(S_m\) vanishes modulo \(P\). Thus
\((\chi(q)q^m)^{e+1}=1\bmod P\). For \(m=1\) this forces
\(q^{e+1}=\pm1\bmod P\). The same holds for \(m=2\) since
minus one is a nonsquare under the extra hypothesis. For odd \(e\),
\(\chi(q)^{e+1}=1\), so \(q^{e+1}=1\bmod P\) in either case.
Now \(q^{(e+1)/2}=\pm1\bmod P\), contradicting the proper divisor
exclusion, since \(N\) is composite.

It remains to rule out even \(e\ge2\). Choose \(X=q\) or \(-q\)
such that \(X^{e+1}=1\bmod P\). Here \(q\) is a proper divisor,
so \(X\ne1\bmod P\). Write
\[
 F_e(X)=1+X+\cdots+X^e=KP,\qquad Y=N/q^e=X+tP .
\]
The second equality follows from \(X^e=q^e\). The integer \(t\)
is even. If \(q\ge P\), size forces \(e=2,\ Y\le B\).
Then \(P\mid Y^2+Y+1\), a strictly positive integer less than \(P\).

Thus \(q<P\). Since \(q\nmid Y\) and \(Y>0\), we have \(t\ge2\)
and \(Y>P\). Consequently \(q^e\le BP\), \(q/P\le P^{-1/4}/2\)
and
\[
 0<K<\frac{3q^e}{2P}\le\frac32 B,\qquad
 Kt<\frac{3N}{2P^2}(1+q/Y)<2B,\qquad t<2B .
\]
Use \(N=X^{e+1}+tPX^e\) and \(X^{e+1}-1=(X-1)KP\).
Subtract one, divide by \(P\), and multiply by \(X\) modulo \(P\).
With \(A=X(X-1)>0\), the result is
\[
                          KA+t=hP,\qquad h\ge1 .                 \tag{1}
\]

* If \(e\ge6\), \(KA+t<2Bq^2+2B\le2B(BP)^{1/3}+2B<P\).
* If \(e=2\), \(A=-(2X+1)\) and \((2X+1)^2=-3\) modulo \(P\).
  Hence \(3K^2+t^2=0\bmod P\), but \(0<3K^2+t^2<11B^2<P\).

For \(e=4\), \(q^2>\sqrt{2P/3}\) and \(q\le P^{3/8}/\sqrt2\).
In particular \(q\ge37\). The identity
\[
 F_4(X)=A(X^2+2X+3)+4X+1
\]
and (1) give \(hF_4=K^2A+Kt\). Thus \(A\) divides
\(h(4X+1)-Kt\). Its absolute value divided by \(q^2\) is bounded by
\[
 11Bq/P+2B/q^2
 \le \frac{11}{4\sqrt2}2^{-21/8}+\sqrt{3/8}
 <0.928<1-1/q.
\]
Here \(hP<2B(q^2+1)\) was used. The remainder vanishes. Positivity
of \(Kt=h(4X+1)\) gives \(X=q\). Writing \(G=q^2+2q+3\), we
now have \(K^2=hG\), so \(G\mid K(4q+1)\). Since
\(16G-(4q+7)(4q+1)=41\), this implies \(K\ge G/41>q^2/41\).
But \(K<1.04q^4/P\) and \(P/q^2\ge2P^{1/4}>76\). This finishes
the exclusion. For prime \(N\), \(S_m=1-N^m\), of valuation two
since \(P\nmid mB\).

The size condition matters. At \(P=43,\ B=328\) one gets
\(606473=7^2\cdot12377\). For the character modulo twelve,
the first-power local sum at seven is \(1-7+49=43\).

## A cubic theta expression

Use \(N=2\bmod3\) and the quadratic character
\(\chi_3(d)=1,-1,0\) for residues \(1,2,0\bmod3\). Write
\[
 H(x)=\sum_{a,b\in\mathbf Z}x^{a^2+ab+b^2}.
\]
Then \(R(N)=[x^N]H(x)^3=-36 S_2(N)\).
Indeed the hexagonal lattice theta series has weight one,
level three and character \(\chi_3\). Its cube has weight three
and the same character. The Eisenstein identity is
\[
 H^3=-9 E_{3,1,\chi_3}+27 E_{3,\chi_3,1},\qquad
 [x^n]E_{3,\alpha,\beta}=\sum_{d\mid n}\alpha(n/d)\beta(d)d^2
 \quad(n>0).
\]
The constant terms of the two series are \(-1/9,0\), using
\(L(-2,\chi_3)/2=-1/9\). The level-three index is four, so
Sturm's bound is one. Both sides start \(1+18x\).
At the selected residue the two positive-index coefficients
are opposites. A direct integer lattice count and convolution
checked all 59,999 positive coefficients through degree 59,999.

For \(N=17\bmod24\), another choice is the
[quaternary theta coefficient](grid_record_eta.md)
\(R(N)=-12 S_1(N)\) with \(\chi=\chi_{12}\). In either case
\(P^2\mid R(N)\) at primes and \(P\nmid R(N)\) at composites.

## Recovering all locations from two residues

Index any list by \(j=0,\ldots,J-1\). Choose \(w\ge1\) with
\(D=P^w>2^J-1\). Work modulo \(T^2\), and form
\[
 A+CT =\prod_{j=0}^{J-1}\big(R(N_j)^w+D(1+2^jT)\big).
\]
If the list contains \(k\) primes, the largest power of \(D\)
dividing \(A\) is \(D^k\). Divide both coefficients by this power.
Each prime factor in the product becomes \(1+2^jT\bmod D\) after
division, and every composite factor is a constant unit modulo \(D\).
It follows that
\[
             (C/D^k)(A/D^k)^{-1}\bmod D
                 =\sum_{j:\ N_j\ \mathrm{prime}}2^j .
\]
This is exact even with many primes. Start at precision \(D\) and
double the precision exponent whenever \(A\) vanishes there.
Precision \(D^{k+1}\) suffices. Replacing each \(R(N_j)\) by its
residue modulo \(P^2\) preserves the conclusion. For both record
lists \(w=1\), so one reduced output fits in a 136,279,841-bit word.
The product consumes the counts as inputs. It saves output space
and prevents parity cancellation, while computing the inputs is
still the dominant expense.

## One sweep without supplied factors

At \(P=2097211\) take every \(B=4\bmod6\) in \(1\le B\le362\).
All sixty numbers satisfy the theorem. Only divisors
\(d\le\sqrt{1+362P^2}\) are needed. With \(d=aP+r,\ 0<r<P\),
compute \(u=r^{-1}\bmod P\) once. Set
\[
 c=(du-1)/P,\qquad z=-cu\bmod P,\qquad v=u+zP .
\]
Here \(dv=1\bmod P^2\), and increasing \(a\) by one adds \(u\)
to \(c\) and subtracts \(u^2\bmod P\) from \(z\).
For the whole list at once, the possible multipliers at this row
are \(B=(dv-1)/P^2\bmod d\). Retain the allowed ones with
\(d^2\le N\). The complementary divisor is \(v\bmod P^2\).
Since \(\chi_3(N)=-1\), add
\(-36\chi_3(d)(d^2-v^2)\) to the corresponding counts modulo
\(P^2\). There are no square labels.

The scan reached \(39,902,160\) and counted 316 divisor pairs.
At \(w=3\) the decoded word was **0x29020000200080**. Independent
FLINT primality checks confirmed exactly positions
**7, 21, 41, 48, 51, 53**. Factorization afterward verified all
sixty residues. With batched inverses the median over five sweeps
was 0.2015 CPU seconds. The [interval version](grid_record_skip.md)
took 0.1989 seconds. Separate FLINT primality checks on the same
sixty numbers took about 0.000021 seconds.

At \(P=2^{61}-1\), the replay also evaluated both sets of counts
from explicit divisors. The two decoded words agreed in each case.

| Multipliers | Labels | Repeated-factor cases | Prime positions |
|---|---:|---:|---|
| \(17a^2-1\), primes \(5\le a\le300\) | 60 | 1 | 17, 20, 57 |
| \(8(3j+2)\) | 60 | 7 | None |
| \(16+24(120000+j)\) | 60 | 4 | 10, 25, 34 |

## Applying the theorem at prize size

The [linear family](grid_record_linear.md) uses
\(B=(3j+2)2^{59633129}\) on \(2^{26}\) labels and has 8,154,009
survivors through 1,048,575. Even without sieving, all labels fit
the prime-position code. A complete sweep of \(d\) up to the
largest square root would exceed \(2^{166096419}\) visits.
The [coordinate count](grid_record_axis.md) evaluates one component
of the quaternary form directly for these labels.

For a new family using every eligible bright pixel, reuse the exact
multiplier \(C=HP^2\) from the [pixel screen](grid_record_pixels.md)
and put
\[
             N_a=1+C(23201a^2-1),\qquad 23169<a\le536838145 .
\]
The added prime 23,201 exceeds the square-root cutoff of the viewer
and is 17 modulo 24. The original screen still holds. Up to 23,169
the candidate reduces to \(23201a^2\), and above that through
41 million it reduces to one. Thus \(a\) is bright exactly when
\(N_a\) passes this screen. For a bright label \(a^2=1\bmod24\)
and \(C\) is odd and one modulo three, so \(N_a=17\bmod24\).
The integer \(H(23201a^2-1)\) is below \(2^{59633173}<\sqrt P/4\).
The candidates have **100,000,005 to 100,000,014 digits**.

Beyond 41 million the square test becomes
\(a^2=(1-C^{-1})/23201\bmod q\). It removed **38,383** bright labels
through 42 million, leaving **28,150,130** candidates. For instance
the label 23,741 gives a multiple of 41,369,591. The SHA-256 of the
removed labels in increasing order as little-endian unsigned 32-bit
integers is **62c8f159ecf367f0149a2a5ecb60829a08580ee623d7560680eb174900d19e0e**.
The full-size counts and the decoded prime word remain unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_character.py
~~~
