# A sparse root test for the word family

The [270,821 screened labels](grid_affine_word_search.md) admit a
shorter Euler test. It saves **24 to 27 binary squarings per label**.
For the first label the leading power in the certificate falls from
332,192,795 to **332,192,770** squarings. This saves less than
0.000009% of that chain. The comparison also needs a digit scan.
All prize-size powers remain unevaluated.

The [offline replay](grid_affine_word_shortcut.py) found 19,484
prime bases B in the screened list. Even the relaxed common exponent
below, which accepts roots of either parity, needs at least
**3,271,003,013,793 bits** to cover those bases together. Requiring
odd powers of the root separates them into 16 incompatible groups.

## A check with at most three comparisons

Use \(t=2^{23},\ m=6t,\ y=B^t,\ n=y^2-y+1\). The order of B modulo
every prime divisor of n is m. Choose h supported on 2 and 3 with
\(B=(u\sqrt d)^h\) for a positive integer u and \(d\in\{1,2,3,6\}\).
There is always \(h=1,\ u=B,\ d=1\). Use the largest such h.

| h | Bases | First B | u | d | First witness a |
|---:|---:|---:|---:|---:|---:|
| 1 | 270,472 | 912,987 | 912,987 | 1 | 7 |
| 2 | 335 | 913,936 | 956 | 1 | 7 |
| 3 | 6 | 970,299 | 99 | 1 | 23 |
| 4 | 7 | 923,521 | 31 | 1 | 7 |
| 6 | 1 | 941,192 | 7 | 2 | 23 |

Represent the square roots by shifts in the word layout,
\[
 s_2=B^{m/8}+B^{-m/8},\qquad
 s_3=B^{m/12}+B^{-m/12},\qquad s_6=s_2s_3,\quad s_1=1.
\]
Squaring these expressions gives \(s_2^2=2,\ s_3^2=3\) from
\(B^{3t}=-1,\ y+y^{-1}=1\bmod n\). Thus \(r=u s_d\) has \(r^h=B\).
Multiplication by r uses at most four shifts and a small multiplier.
If h is odd then \(d=1\). As every prime dividing h also divides m,
the order of r is exactly \(M=mh\) modulo n and every prime divisor.
In particular \(r^{M/2}=B^{3t}=-1\bmod n\) and \(M\mid n-1\).

Take the [first witness](grid_affine_word_search.md#a-shared-power-for-the-certificate)
a with Jacobi symbol \((a/n)=-1\). At a prime n,
\[
                 x=a^{(n-1)/M}\pmod n
\]
must be an odd power of r. Indeed \(x^M=1\) and \(x^{M/2}=-1\).
The M powers of r exhaust all roots of \(X^M-1\) in a prime field.
Conversely an odd power certifies the Euler congruence even for
composite n. Failure of this membership test proves compositeness.

To recognize x, look for \(xr^c=B^j\) with \(0\le c<h\) and
\(hj-c\) odd. The exponent of r is then \(hj-c\bmod M\).
For even h only odd c are needed. The largest cases are three
comparisons for \(h=3,6\). To recognize \(B^j\), write \(j=k+it\)
with \(0\le k<t,\ 0\le i<6\). Its centered value is one of
\[
       \pm B^k,\qquad \pm B^{t+k},\qquad
       \pm(B^{t+k}-B^k).
\]
The three positive forms correspond to \(i=0,1,2\), respectively.
Negating adds three to i. All have magnitude below \(n/2\) for
\(B\ge3,\ t\ge2\). A scan of the magnitude's ordinary base-B digits
can recognize these forms, with a run of t digits equal to \(B-1\)
in the third case. There is no table of 50 million residues.

To retain the Pocklington checks, compute \(v=a^{(n-1)/(MB)}\)
and take \(x=v^B\). This exponent is integral. For primes dividing B
the factor \(B^{t-1}\) already supplies their parts of M. Every
other prime power dividing M divides \(B^t-1\). On a pass check
\(\gcd(v^{MB/p}-1,n)=1\) for the needed primes \(p\mid B\).
These are precisely the previous order checks, with extra small
powers on the passing branch. As before, a product U of certified
prime-power parts of B with \(U^3>B^2\) proves primality. Additional
witnesses can supply missing orders.

| Squarings saved | Direct Euler screen | Leading power for certificate |
|---:|---:|---:|
| 24 | 112,446 | 112,420 |
| 25 | 158,163 | 158,187 |
| 26 | 204 | 208 |
| 27 | 8 | 6 |

These are binary lengths after initialization. The comparisons use
\((n-1)/2\) versus \((n-1)/M\), and \((n-1)/(2B)\) versus
\((n-1)/(MB)\), respectively. The replay bounds the term
\(\log_2(1-B^{-t})\) between \(-2^{-80}\) and zero in interval
arithmetic. The table excludes final powers, conversions, shifts
and proof work. A runtime improvement would need measurement.

## How much farther can an algebraic shift go?

Let \(\zeta\) be a primitive mth root and \(K=\mathbf Q(\zeta)\).
Allow any rational expression in \(\zeta\) with rational coefficients
whose denominator can be inverted on substituting B modulo n. Suppose
the expression R has the exact identity
\[
 R^h=B^w\zeta^j\quad\text{in }K,\qquad
 \gcd(w+j,m)=1,
\]
with h supported on 2 and 3. These hypotheses make its reduction an
order-mh root. They include integer radicals and arbitrary shift
corrections. The table gives the largest h possible in this class.

Indeed if a prime \(p\mid h\) divides w, then \(p\nmid j\), so
\(R^{h/p}/B^{w/p}\) is a pth root of \(\zeta^j\) in K. Its order
contains an extra factor of p in the p-part of m. Together with
\(\zeta\) this would give a primitive mpth root in K, impossible
since \(\varphi(mp)=p\varphi(m)\). Thus \(\gcd(w,h)=1\).
Adjoining the \(mh\)-th roots of unity allows extraction of the
phase, so the positive \(B^{w/h}\) belongs to \(\mathbf Q(\zeta_{mh})\).
Bézout gives the same for \(\beta=B^{1/h}\).

This extension is abelian. Every conjugate of the real number
\(\beta\) is therefore real, since conjugation commutes with all
automorphisms. Each conjugate is \(\pm\beta\), so \(\beta^2\)
is rational and is an algebraic integer. Write it as \(d u^2\)
with d squarefree. The cyclotomic field has seven quadratic
subfields. Indeed its unit group modulo squares has order eight
by CRT on the powers of two and three. The seven square classes
generated by \(-1,2,3\) other than one occur via the fourth, eighth
and twelfth roots. The real choices give \(d=1,2,3,6\), including
the rational case. Conversely the shifts above realize all four.
Finally \(2^h\le B^2\) bounds the enumeration. This argument requires
a characteristic-zero identity. A root only known through a congruence
at one particular label falls outside the bound.

## Trying to use the same power on every label

Consider a positive exponent E chosen to send every possible quadratic
nonresidue in a prime field of the target size into the Mth roots.
The standard universal design condition is
\[
                 (n-1)/M\mid E .
\]
In the prime case a generator of the unit group is a nonresidue,
so the condition is necessary as well as sufficient. To force odd
powers of r the quotient must also be odd. These are design conditions
imposed on each label before its primality is known. A rule exploiting
special facts about just the selected a might avoid them.

For every screened prime base B, \(h=1,\ B\nmid m\) and
\(B^t\mid (n-1)/m\). Thus even after dropping the parity condition,
a common E must contain the product of \(B^t\) over those 19,484
distinct primes. The replay gives
\[
  \left\lfloor\sum_B t\log_2 B\right\rfloor=3{,}271{,}003{,}013{,}792.
\]
With \(x=v^B\) the analogous bound uses \(B^{t-1}\) and gives
3,271,002,623,859 bits. For the odd-root test,
\(v_2((n-1)/m)=v_2(B^2-1)-2\) by factoring \(B^t-1\) into
successive differences of squares. All values 1 through 16 occur,
so no single E meets this parity condition across the list.
These bounds concern identical exponents. Lanes with different
exponent digits can still run in parallel.

## Sharing products among several small witnesses

Here is a separate limit for a multiplicative certificate at a single
label. It allows inversions, free powers of r, and up to \(2^{64}\)
multiplications or divisions by positive integers below \(2^{64}\).
Count a product of two variable registers, including a square, as one
gate. A small scalar attached to that gate counts among the free
updates. Start with witnesses invertible modulo n and the primes
making up the scalars as formal input variables. A composite scalar introduced
on its own costs one free update from one.

Suppose the successful equations have the form
\(\prod_i a_i^{V_{ji}}=r^{e_j}\bmod n\) with integer exponent
rows V of rank \(k\le64\). Assume the exponent vectors of the
witnesses supplying the order conditions lie in the rational row
span of V. This holds for a single target power or for witnessed
registers anchored by mixed power equations. For any nonzero
rank-k minor \(\Delta\), Cramer's rule expresses \(\Delta\) times
each such integer vector as an integer combination of the rows.
Consequently every certified order divides \(M|\Delta|\).
The partial criterion requires \(U^t\mid M|\Delta|\) since each
prime-power part is forced in at least one of those orders.

After g charged gates and q free scalar updates each j-row minor of
all available register vectors has absolute value at most
\[
                2^g \sum_{i=0}^j \binom qi 64^i.
\]
Initial unit vectors have minors of magnitude at most one. A product
or quotient adds or subtracts two rows, doubling the bound at most.
Negation of a row preserves it. A free scalar update adds a vector
of prime multiplicities with absolute sum at most 64, so expansion
in that row adds at most 64 times the previous bound for \(j-1\).
Pascal's identity gives the formula. Copying and retaining registers
is free. Each checked row must be an available register, with the
quotient charged if comparing two unrelated registers.

Thus \(|\Delta|<2^{g+70k+1}\). As \(U^3>B^2\) and \(M\le6m\),
even a successful partial certificate in this model requires
**at least 110,726,428 product gates**. If one and the same matrix
is required to supply the necessary divisibilities for every prime
base, then the common minor must absorb the entire product of
\(B^t\), giving at least **3,271,003,009,312 gates**. This last
assumption concerns a fixed matrix across labels. A failed early
screen, an additive circuit or independent final equations on
different lanes need separate analysis.

## Reduced checks

An independent sieve of the small integer bases counted the same
19,484 prime bases. Factoring each screened B also reproduced each h
in the table. For that check take the gcd of twice the positive
valuations at 2 and 3 and the unmodified positive valuations at
all larger primes. On this list the gcd has no prime factor above 3.

For \(t=8,\ 3\le B\le512\), the replay checked all 31,008 powers
of the constructed roots for their exact index and parity. The
510 first-witness decisions agreed with FLINT. Of 46 primes, 43
satisfied the partial certificate with the first witness, and three
required a further witness. The original Euler power and the new
checkpoint both rejected every composite in this sample. The
reduced controls and full parameter census took about 0.7 CPU
seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_shortcut.py
~~~
