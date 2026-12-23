# Can a digit reader extract the weighted circle coefficient?

The weighted theta coefficients admit an exact sparse extraction on
progressions divisible by a fixed prime that is three modulo four.
Every index helped by this shortcut is composite once it exceeds that
prime. For the general coefficient reader, I found a lower bound that
uses the actual weights of the eta product. No arbitrary input weights
are needed.

Write \(P=2^{136279841}-1\) and use the range \(n\le 2^{332192812}\)
just below the [closed strip](grid_parallel_sqjointclosed.md).
Over \(\mathbf F_P\) the matrix separating low and high binary digits
of the coefficient index has rank at least **\(2^{11926624}\)**.
Even after prescribing ten million trailing bits, the bound is
**\(2^{5926624}\)**. It applies to simultaneous extraction of all
coefficients on the indicated interval or progression. It leaves
open a single requested coefficient, a sparse family of prescribed
indices, and nonlinear evaluation.

[Small replay](grid_parallel_sqjointcmread.py) ·
[Earlier bound allowing arbitrary weights](grid_parallel_sqjointsection.md) ·
[Related Hasse-invariant argument](proth_eta_orbit.md)

## Series and indexing

For \(n=17\bmod24\), let
\[
 B(n)=\sum_{\substack{x,y>0,\ x\ {\rm odd},\ y\ {\rm even}\\x^2+y^2=n}}
        \chi_{12}(x)\chi_{-3}(y)y,\qquad a_j=B(17+24j)/4 .
\]
Here \(\chi_{12}\) is \(+1,-1,-1,+1\) on residues \(1,5,7,11\)
respectively, and \(\chi_{-3}\) is \(+1,-1\) on residues \(1,2\).
Each y is a multiple of four. With \(\eta_d=\eta(d\tau)\), the
weighted theta identity is
\[
 f(q)=\sum_{j\ge0}a_j q^{17+24j}
     =\frac{\eta_{24}\eta_{48}^2\eta_{192}^2}{\eta_{96}}.
\]
In particular \(a_0=1,\ a_1=-1\). This is a weight-two cusp form
on \(\Gamma_0(576)\) with trivial character. For the eta quotient
the two sums \(\sum d r_d,\sum (576/d)r_d\) are 408 and 48,
the character product is \(4608^2\), and the cusp orders at the
21 possible denominators range from 2 to 17 by the eta-quotient
criterion. The replay checks all orders exactly.

## What the sparse section saves

Take a prime \(\ell>3,\ \ell=3\bmod4\). If \(\ell\mid n\), it
divides both coordinates of every representation since minus one is
a nonsquare. Therefore
\[
 B(n)=
 \begin{cases}
 0 & \ell^2\nmid n,\\
 \ell\chi_{12}(\ell)\chi_{-3}(\ell)\,B(n/\ell^2)&\ell^2\mid n .
 \end{cases}
\]
This reads an entire residue class from one smaller series plus zeros.
It cannot select a prime within a family with a known primitive
representation, because no such prime divisor can occur there.

It also rules out short homogeneous constant-coefficient recurrences
starting from the initial sample. Take \(\ell\ne P\). At
\(n_i=17\ell^2+24\ell i,\ 0\le i\le\ell\), the sequence has nonzero
endpoints and \(\ell-1\) zero entries in between. A recurrence of order
d predicting each term from its d predecessors restricts to one of
order at most d on every arithmetic progression, by applying
Cayley–Hamilton to the stride power of its companion matrix.
Extending a finite recurrence beyond the cutoff does not affect the
samples used. Hence \(d\ge\ell\) once the cutoff reaches \(41\ell^2\).
The known Mersenne prime \(\ell=2^{82589933}-1\) fits the range above.
[Record prime announcement](https://www.mersenne.org/primes/?press=M82589933)

## A finite split bound for the actual coefficients

The following argument also works for any prime \(P\ge5\) satisfying
the inequalities below. Let \(D,R\) be powers of two, \(R\ge2\).
Prescribe \(0\le s<D\) and form the matrix
\[
               A_{i,j}=a_{s+D(j+Ri)},\quad i\ge0,\quad 0\le j<R .
\]
Keep all rows whose last norm index \(17+24(s+D(R-1+Ri))\) is at
most N. If
\[
      R(R-1)<P-1,\qquad N\ge 1024P^2 D^3 R^5 ,
\]
then **all R columns are independent** modulo P. In particular
writing these entries as sums of \(u(i)v(j)\) requires at least R
terms. Any linear digit reader passing a vector between these two
parts of the index has width at least R at that cut.

For \(D=1\) take \(R=2^{11926624}\).
For \(D=2^{10000000}\) take \(R=2^{5926624}\).
Both choices have
\[
             2\cdot136279841+3\log_2 D+5\log_2 R+10=332192812 .
\]
As an example of the distinction between a progression and a sparse
set, \(n=1+(2^{29816566}Pj)^2\) for \(1\le j\le2^{26}\), \(3\nmid j\),
has \(n=17\bmod24,\ 2^{332192812}<n<P^3\). Its compressed index
\((n-17)/24\) satisfies one fixed residue modulo \(2^{10000000}\).
Thus the second bound applies to a general reader for this congruence
through the cutoff. These particular squares lie beyond that cutoff,
and the rank argument does not require a reader restricted to them
to produce the other coefficients.

### The modular columns

Set \(h=24DR,\ c_j=17+24(s+Dj)\), and let \(f_j\) retain exponents
congruent to \(c_j\bmod h\) in f. This operation averages rational
translates \(\tau\mapsto\tau+b/h\) with root-of-unity weights.
All are holomorphic modular forms of weight two on
\[
                 \Gamma=\Gamma_0(h^2)\cap\Gamma_1(h).
\]
Indeed conjugating an element of this subgroup by the translation
preserves integrality and leaves the bottom-left entry divisible by
576. The index in \(\mathrm{SL}_2(\mathbf Z)\) is
\(2h^2\varphi(h)=2h^3/3=9216D^3R^3\). Use ordinary good reduction
at P, which is prime to h, and extend the coefficient field if needed.

Every \(f_j\) is nonzero modulo P, except that for \(P=11\) the
following construction uses a different prime. The values
\(17\cdot 11^{2a}\) cover all the admissible classes modulo h.
In fact \(121=1\bmod3\) and
\(\nu_2(121^{2^b}-1)=3+b\). The coefficient at that exponent is
\((-11)^a\) by the sparse section above. For \(P=11\) replace 11 by
19, since \(\nu_2(19^2-1)=3\), and the multiplier is again a unit.

### A determinant with separated weights

Use \(\theta=q\,d/dq\). The reduction of \(\theta g\) for modular g
of weight w is modular of weight \(w+P+1\). One verification uses
the Serre derivative \(\theta g-(w/12)E_2g\), multiplied by the
Hasse invariant of weight \(P-1\), and adds \((w/12)E_{P+1}g\).
Their q expansions use \(E_{P-1}=1,\ E_{P+1}=E_2\bmod P\).
Define
\[
 \mathcal D=\det_{0\le i,j<R}\big((\theta-c_j)^i f_j\big)
            =\sum_{t=0}^{T}\mathcal D_t,\qquad T=R(R-1)/2 .
\]
Here t counts the total number of derivatives in a term. The weight
of \(\mathcal D_t\) is \(2R+(P+1)t\).
The component of lowest weight is the Vandermonde determinant on
\(-c_j\) times \(\prod_j f_j\). It is nonzero since
\(c_j-c_l=24D(j-l)\) and \(R<P\). All these weights are distinct
modulo \(P-1\), by \(2T<P-1\).

For clarity, weight separation can be seen on the full-level
\(h^2\) curve over an algebraic closure in characteristic P. Choose
a rational trivializing differential \(\omega\) regular and nonzero
at a simple zero of the Hasse invariant H. Then
\(H/\omega^{P-1}\) is a rational function with a simple zero there.
At the cusp \(H(q)=1\), so \(1/\omega(q)\) has degree \(P-1\)
over the modular function field by Eisenstein at this zero.
A form of weight w is a rational function times \(\omega^w\).
Thus q expansions of distinct weights modulo \(P-1\) are independent
across the weight classes. The simple zero is available already
on the Legendre family. For \(m=(P-1)/2\) the Hasse polynomial
\(\sum_j\binom mj^2\lambda^j\) is nonzero at 0 and 1 and solves
\(\lambda(1-\lambda)y''+(1-2\lambda)y'-y/4=0\) in this field.
A multiple root elsewhere contradicts the lowest order in the
equation since its degree is less than P. Adding full level prime
to P preserves simple zeros on the smooth locus.

### Bounding the first nonzero exponent

Let \(b=(P-1)/2\). For each b-th root of unity \(\xi\), the sum
\(\sum_t \xi^t\mathcal D_t\) remains nonzero by weight separation.
Multiply all b sums. Invariance under permuting the roots means only
terms with total t divisible by b survive. Their weights differ by
multiples of \(P-1\), so multiply each component by a suitable power
of H without changing the q series. The result is a nonzero modular
form of weight
\[
              W=b(2R+(P+1)T)<P^2R^2 .
\]
Sturm's bound gives
\[
      \operatorname{ord}_q\mathcal D
      \le W[\mathrm{SL}_2(\mathbf Z):\Gamma]/12
      <768P^2D^3R^5 .
\]
The first inequality holds because the original determinant occurs
as one factor and all other factors have nonnegative order.

Finally \((\theta-c_j)^i f_j=q^{c_j}\theta^i(q^{-c_j}f_j)\).
The series \(q^{-c_j}f_j\) is exactly column j at successive multiples
of h. A nonzero dependence through all complete rows lets us replace
one determinant column, after the monomial factors are removed, by
that combination and its successive derivatives. Each entry then
vanishes through the last complete row. If the first omitted row
has index l, the determinant after restoring the monomials has
order at least \(lh+\sum_j c_j\ge lh+c_{R-1}>N\), a contradiction.

## Small controls

The replay checked 32,768 coefficients by direct weighted circles
against Euler pentagonal products with a formal-series inverse,
separately modulo 127, 8,191 and \(2^{31}-1\). It verified 16,773
inert progression identities. In 418 reduced split matrices at
widths 2 through 128 and strides 1 through 16 every matrix had
full column rank using just twice as many rows as columns.
These finite samples check the sequence and rank calculation.
The much larger range follows from the modular argument.
A single low-priority thread used about 0.10 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointcmread.py
~~~
