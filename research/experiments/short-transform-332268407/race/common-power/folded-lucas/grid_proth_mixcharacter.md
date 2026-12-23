# A batch primality criterion and a counterexample at 20 depths

One real candidate gives a false positive at **every depth from 3
through 22** in the shortened divisor-sum test. Looking for such
failures identified **103 more composites** on the two progressions.
The exact version passed all 750 eligible small inputs and 252 subset
checks. Its evaluation remains too expensive at prize size.

[103 divisors](grid_proth_mixdepth.csv) · [Verify and restore the lists](grid_proth_mixdepth.py) · [Reduced test](grid_proth_mixcharacter.py)

## A concrete false positive

Put \(M=332192807,\ B=2^M,\ K=2^{30}+1\). The
[previous lists](grid_proth_mix31.md) contain selected positions from
\[
 P_t=(2+3t)B+1,\quad 0\le t<2^{28},\qquad
 R_i=2(K+6i)B-1,\quad 0\le i<2^{27}.
\]
For the Proth position \(t=237455229\) take
\[
 n=712365689 B+1,\qquad q=2877292543=343\cdot2^{23}-1.
\]
Here \(q\) is prime and \(n\bmod q^2=278898712q\). Thus it occurs
exactly once. Also \((3/q)=-1\). The character below maps q to
\(-1\) whenever \(3\le s\le22\). Its local sum \(1-1\) vanishes,
so the test reports a prime even on the singleton containing only n.
On the previous pairwise coprime lists this factor forces the same
zero in **every** batch containing n. A zero in a batch of composites
is a false positive.

## Exact criterion

Fix \(s\ge3,\ M\ge s+1\) and select **pairwise coprime** labels n
from the two classes \(17,7\bmod24\), respectively, with
\(n\equiv\pm1\bmod 2^M\). Require every nontrivial proper divisor
of any label to differ from both \(1\) and \(-1\bmod 2^s\).
The [divisor exclusion](suffix.md) and its
[parameter checks](grid_proth_mixcollision.md) give this condition
at \(s_0=83066151\) and hence at every larger s. The full replay
checks the two starting bitmaps for every possible cube exception.
The [31-bit sieve and the bound on cross-sign sums](grid_proth_mixskip.md)
ensure pairwise coprimality.

Use an odd-characteristic field with a primitive \(2^{s-1}\)-th
root. Map 5 to this root and \(-1\) to 1 to define \(\rho\) on
odd units modulo \(2^{s+1}\). The quotient by signs is cyclic of
order \(2^{s-1}\) with generator 5, since \(v_2(5^{2^j}-1)=j+2\).
Let H be the product of the selected labels. Then
\[
 \psi(d)=(3/d)\rho(d),\qquad A(H)=\sum_{d\mid H}\psi(d),\qquad
 A(H)=0\quad\Longleftrightarrow\quad
 \text{at least one selected label is prime}.
\]

Indeed, factor the divisor sum into geometric sums. Each prime label
occurs once with \(\psi(n)=-1\), giving zero. For a prime power
\(q^e\) exactly dividing a composite label put
\(a=\max(v_2(q-1),v_2(q+1))<s\). Odd powers preserve a. Squaring
first gives valuation \(a+1\) at 1, and each further squaring adds
one. Thus the order of \(\rho(q)\) is \(h=2^{s+1-a}\ge4\).
Multiplication by either sign preserves this order. Vanishing would
require \(h\mid e+1\). Then \(h/2<e\) and
\(q^{h/2}\equiv1\bmod 2^s\), giving a forbidden proper divisor.
Coprimality keeps each exponent e local to one label. This proves
the equivalence even with repeated prime factors.

### An explicit field and the output size

Use the [known Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)
\(\ell=2^{136279841}-1\), taking \(s=136279842\). In
\(\mathbb F_\ell[w]\) with \(w^2=-2\), the
[mixed Lucas seed](grid_proth_mix.md) \(g=(1+w)/(1-w)\) has exact
order \(\ell+1\). Indeed Frobenius interchanges \(1+w\) and \(1-w\),
and \(g=(1+w)^2/3\) gives \(g^{(\ell+1)/2}=(3/\ell)=-1\).
Take \(\rho(5)=g\). Frobenius inverts every character value.
Replacing d by \(H/d\) in the sum gives
\[
 A(H)^\ell=\psi(H)^{-1}A(H)=(-1)^{\#\text{labels}}A(H).
\]
Only the real coordinate can be nonzero for even batch size, and
only the w coordinate for odd size. Taking a trace alone would report
zero for every odd batch.

An initial existence query and at most 25 further half-batch queries
would locate a prime among the 31,103,717 remaining candidates if one
exists. A final ordinary primality proof would still be required.
The direct sum has at least \(2^{31103717}\) terms for that full
product, using just the independent choices of whole labels.
Multiplicativity permits separate evaluation per label, but the
replay needs its divisors. The full-size sum has not been evaluated.

## Real-input checks

For a simple divisor q, a zero follows when \(a>s\) and \((3/q)=-1\),
or \(a=s\) and \((3/q)=1\). In these two cases \(\rho(q)\) is 1
or \(-1\), respectively. Sieve \(q=c2^{18}\pm1\) for
\(2^{31}<q<2^{39}\) by crossing out the unique c class for each
odd prime through the square root of the upper bound. This gives
321,017 primes of sum 87,005,991,810,892,203. Project each onto
the two earlier masks with the archived inverse-power routines.
Each prime hits at most one index per sign because the step is
invertible and each list is shorter than q.

Two runs reproduced all 103 rows. Every index was live before this
step. Direct positive powering modulo \(q^2\) and GMP inverse
powering verified every record. An independent check used trial
division on the small q, radix-65536 arithmetic and Euler's criterion.
Every recorded divisor is distinct and occurs exactly once in its
label. The excluded inputs have 100,000,007 to 100,000,009 digits.

| Family | Before | Removed | Remaining |
|---|---:|---:|---:|
| Proth | 20,581,832 | 53 | 20,581,779 |
| Riesel | 10,521,988 | 50 | 10,521,938 |
| Combined | 31,103,820 | 103 | 31,103,717 |

If the combined list contains a prime, this improves the chance per
uniform draw by \(31103820/31103717=1.0000033115\ldots\).
The [Mersenne timing model](grid_census.md) concerns other candidates.

| Depth s | Proth false zeros proved | Riesel false zeros proved |
|---|---:|---:|
| Each of 3 through 17 | 30 | 22 |
| 18 | 25 | 24 |
| 19 | 16 | 14 |
| 20 | 4 | 6 |
| 21 | 4 | 4 |
| 22 | 3 | 0 |

These are lower bounds on the previous masks from this particular
set of divisors. The data establish no safe threshold at 23.

## Small controls and replay

Over the fields with \(\ell=2^p-1\) use \(s=p+1\). Enumerate
all divisors of each small label, test the guard, then compare the
sum with its local geometric product, FLINT primality and the
individual Proth or Riesel criterion. Each field also used six
coprime labels, one prime and two composites per sign. Direct
Cartesian divisor sums over all 63 nonempty subsets per field
agreed with multiplication and the predicted coordinate. Of the
252 subsets, 192 contained a prime.

| p | M | Guard passed | Outside guard | Primes | Repeated factor |
|---:|---:|---:|---:|---:|---:|
| 5 | 13 | 176 | 16 | 38 | 14 |
| 7 | 13 | 190 | 2 | 38 | 16 |
| 13 | 15 | 192 | 0 | 37 | 17 |
| 17 | 19 | 192 | 0 | 36 | 16 |

At \(s=3,M=5\), 65 passes the divisor guard. Reducing the modulus
from 16 to 8 produces a false zero from 13. At modulus 16 the
three composites 65, 545 and 415 each have nonzero sums. They
share 5, whose combined exponent three makes their product pass.

From this directory run the commands below. Omitting the final
option checks the small CSV alone. Calling
`grid_proth_mixdepth.updated_masks()` returns the verified Riesel
and Proth bitmaps in that order.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixcharacter.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixdepth.py --rebuild
~~~
