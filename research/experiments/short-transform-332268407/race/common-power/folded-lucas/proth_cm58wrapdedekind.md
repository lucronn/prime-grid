# Short floor sums for the logarithmic GCD window

The ratio \((k2^M+1)/2^M\) has a two-term continued fraction.
That makes individual Euclidean floor sums cheap. Two issues
arise in using them for the [logarithmic diffusion window](proth_cm58wraplogwindow.md).

* An exact rational combination of integer logarithms for either
  single Bernoulli measurement gives a proper factor of every
  composite in the pool. For the finite window, fourteen adjacent
  widths suffice under the factor conditions below.
* A pointwise floor-polynomial replacement using the common
  short slopes needs more than \(2^{166096284}\) inputs, even
  allowing five bits of absolute error per log-GCD value. The
  same size bound holds for an exact formula of this type for
  all translates of the finite window.

The scalar reductions concern explicit logarithmic expressions.
The floor-polynomial bounds concern a uniform function of the
position. A numerical approximation to just the centered
aggregate remains open. [Replay](proth_cm58wrapdedekind.py)

Use a composite [live label](proth_cm58wrapkernel.md)
\(n=1+k2^M,\ M=332192807,\ k=29(3073+6i)^2\).
Here \(2^{28}<k<2^{63}\), every prime factor exceeds
\(Y=948967414\), and the number of prime factors with multiplicity
is below \(2^{24}\). The label is not a proper power. A square is
impossible modulo three, while for \(n=b^j\) with odd \(j>1\)
the geometric sum is odd, forcing \(2^M\mid b-1\) and \(b^j>n\).

## One exact Bernoulli measurement

Consider a reducer that returns its answer as
\(\sum_i c_i\log_2 L_i\) with explicit rational \(c_i\)
and positive integers \(L_i\). Rational log arguments are
equivalent after separating numerators and denominators.
This includes expressions in which Euclidean floor sums or
Dedekind reciprocity supply the rational coefficients.

Divide each argument by \(n\) as long as possible, writing
\(L_i=n^{u_i}v_i\). Test \(\gcd(v_i,n)\). Any nonunit gives
a proper factor. Otherwise the coefficient of \(\log_2 p\)
for every \(p^a\parallel n\) is \(a\sum c_i u_i\).
This follows by clearing denominators and applying unique
factorization, so cancellations between logarithms are allowed.

For either normalized Bernoulli weight in the window calculation,
with \(b=1\) or \(3\), the scalar equals
\[
      \frac{1}{n^b}\sum_{p^a\parallel n}
                        \log_2 p\sum_{j=1}^a p^{bj}.
\]
In the absence of a factor from the arguments we therefore know
the rational number
\[
            T=n^b\sum_i c_i u_i=\frac1a\sum_{j=1}^a p^{bj}
                   \quad\text{for every }p^a\parallel n.
\]
Since \(p>a\), \(\nu_p(T)=b\). The exact integer \(b\)-th
root of \(\gcd(n^b,\operatorname{num}T)\) is the radical of
\(n\). For a nonsquarefree composite it is a proper divisor.
For a squarefree composite the displayed equality would require
two different primes to have identical \(b\)-th powers. Thus
the earlier GCD tests must already have found a factor in
that case.

## Fourteen adjacent finite windows

Write \(2^l\le k<2^{l+18}\) with \(l=28\) or \(46\),
\(L=2^{l-3}\), \(m=L2^M\). Use the unnormalized measurements
\[
     S_h=\sum_j w_{m+h}(j)\log_2\gcd(n,j)
         =\sum_{p^a\parallel n}\log_2 p
                        \sum_{j=1}^a C_{p^j}(m+h),
             \qquad 0\le h\le13 ,
\]
where \(C_q\) sums weights at multiples of \(q\). A normalized
measurement can first be multiplied by its known central weight.
The following extraction works if **some prime occurs once or
some prime divisor exceeds \(2^{106}\)**. This includes all
squarefree inputs.

First test \(\gcd(n,ku-dL)\) for \(1\le d\le8,\ 0\le u\le13d\).
It equals \(\gcd(n,dm+u)\), since \(k\) is a unit and
\(km\equiv-L\bmod n\). The latter argument lies strictly
between zero and \(n\), so every hit is proper. The former
uses an integer of magnitude below \(2^{70}\), allowing
reduction of \(2^M\) by ordinary modular powering.

For \(q=p^j\mid n\), choose \(0<R<q/2\) and \(\sigma=\pm1\)
with \(R\equiv\sigma m\bmod q\). If the first checks gave
no factor, the reflected residue at width \(m+h\) is
\(R+\sigma h\) throughout the interval, and all
\(e_d=\lfloor dR/q\rfloor\) stay constant. Indeed crossing
an integer multiple of \(q\) in any of the intervals
\([dm,dm+13d]\) would have triggered the corresponding GCD.
The case \(d=2\) covers a change of reflection.

Put \(c_d=(-1)^{9-d}\binom{16}{8-d}\) and
\(P(z)=\prod_{u=-6}^{6}(z+u)\).
From the [finite weight formula](proth_cm58wraplogwindow.md),
\[
 13!C_q(m+h)=\sum_{d=1}^8 c_d
  \left[P(d(R+\sigma h))+
            2\sum_{j=1}^{e_d}P(d(R+\sigma h)-jq)\right].
\]
The polynomial \(P\) vanishes at arguments zero through six,
covering the end of the binomial support. Define
\[
 A=\sum_d c_d(2e_d+1)d^{13},\qquad
 B=\sum_d c_d e_d(e_d+1)d^{12}.
\]
The coefficients of \(h^{13},h^{12}\) on the right are
\(\sigma A\) and \(13(AR-Bq)\), respectively. Thus for the
ordinary forward difference \(\Delta\) in \(h\), evaluated at
zero, the linear functional
\[
 \mathcal L=k\Delta^{12}+(L-6k)\Delta^{13}
\]
applied to \(C_q(m+h)\) gives
\[
      Y_q=k(AR-Bq)+L\sigma A
          =q(Au_q-kB),\qquad u_q=(kR+\sigma L)/q.
\]
Here \(0<u_q<k\) and \(\gcd(u_q,k)=1\), since \(k\) is odd
and \(L\) is a power of two.

There are eleven possible tuples \((e_1,\dots,e_8)\),
obtained by cutting \([0,1/2)\) at all fractions with
denominator at most eight. Direct integer additions in the
replay check \(0<|A|<2^{42}\), \(|B|<2^{42}\), and
\(29\nmid A\) except on the first cell, where \(B=0\).
Hence \(Au_q-kB\) is nonzero, using \(29\mid k\), and has
magnitude below \(2^{106}\).

Apply the log-argument stripping procedure to all fourteen
outputs. If it yields no factor, their normalized coefficients
\(T_h=\sum_i c_{h,i}u_{h,i}\) are known, and for each
\(p^a\parallel n\)
\[
               Y=\mathcal L(T_h)=\frac1a\sum_{j=1}^a Y_{p^j}.
\]
This is an integer since the denominator divides every \(a\)
and the exponents have GCD one. Taking a smallest full prime
power shows \(|Y|<2^{106}\sqrt n<n\). A simple prime factor
\(p\) makes \(Y=Y_p\ne0\) a multiple of \(p\). For
\(p>2^{106}\) the first summand has valuation one at \(p\)
and the rest at least two, so \(\nu_p(Y)=1\).
Either hypothesis makes \(\gcd(n,Y)\) proper. The argument
leaves the case where all prime factors are repeated and at most
\(2^{106}\) to the Bernoulli measurement or other methods.

## A floor-polynomial size bound

Use least nonnegative residues. Let the proposed formula for a
function on \(\mathbb Z/n\mathbb Z\) be a polynomial of total
degree at most sixteen in \(x\in[0,n)\) and any number of
\[
     \left\lfloor\frac{a_i x+b_i}{n}\right\rfloor
        \quad\text{or}\quad [a_i x+b_i]_n,
  \qquad a_i=u_i2^M+v_i,\qquad |u_i|,|v_i|\le2^{64}.
\]
Coefficients may be arbitrary reals and offsets arbitrary
integers. This includes products of periodic sawtooth factors.
Count the raw \(x\) as one input along with the other inputs,
for \(r\) in total. Eliminate floors using the associated residue
and the raw linear form.

Take the cyclic difference \(\Delta_k f(x)=f(x+k)-f(x)\).
Each input residue advances by the signed step
\(a_i k\equiv -u_i+kv_i\bmod n\) of magnitude below \(2^{128}\).
The raw input advances by \(k\). Away from wrap positions all
inputs are affine along the progression, so the seventeenth
difference vanishes. Even for a nonunit slope, the visited
residues occupy one class modulo
\(\gcd(a_i,n)\), with that multiplicity. A wrap interval of
length \(|-u_i+kv_i|\) contains exactly its proportional share
because the length is divisible by this GCD. Thus the support
of the seventeenth difference is at most \(17r2^{128}\).

For \(F_n(x)=\log_2\gcd(n,x)\), take a smallest prime divisor
\(p\le\sqrt n\). There are \(n/p\) starting points with
\(p\mid x+8k\). None of the other seventeen arguments is a
multiple of \(p\). Exclude those starting points where some
other prime divides any of the eighteen arguments. CRT and
the union bound remove at most the fraction
\(18\Omega(n)/Y<1/4\). On the remainder
\[
        |\Delta_k^{17} F_n(x)|
             \ge\binom{17}8\log_2 p>5\cdot2^{17}.
\]
Even a uniform absolute error of five in the input function
cannot make this difference zero. Comparing supports gives
\(17r2^{128}>(3/4)\sqrt n\), hence \(r>2^{166096284}\).

### All translates of the weighted sum

The exact same size bound applies to an exact formula for the
whole function \(y\mapsto\sum_j w_m(j)F_n(y+j)\).
For each \(q=p^a\parallel n\) the coefficient of \(\log_2 p\)
in \(F_n\) is the \(q\)-periodic function
\(\sum_{j=1}^a[p^j\mid y]\). Its first Fourier coefficient
modulo \(q\) is nonzero from the singleton grid at \(p^a\).
The window multiplier is nonzero at that frequency because
\(m\) and \(q\) are coprime. Every difference with a step
coprime to \(n\) also has nonzero multiplier there. A product
of such differences therefore leaves some nonzero coefficient
on each period. Rational independence of the prime logarithms
prevents cancellation with other components. A smallest full
prime power \(q\) is at most \(\sqrt n\), so the resulting
support has at least \(n/q\ge\sqrt n\) positions.

For a sum of \(r\) univariate terms
\(P_i([a_i x+b_i]_n)\) of degree at most sixteen with
**arbitrary unit slopes**, apply all the commuting operators
\(\Delta_{a_i^{-1}}^{17}\). On its own term each operator
leaves at most seventeen wrap positions. Each other operator
can enlarge the support by a factor at most eighteen. The
previous Fourier argument, also valid for \(F_n\) directly,
gives \(17r18^{r-1}\ge\sqrt n\), so \(r>39800000\).
These bounds address the stated exact or pointwise representations,
including when their coefficients are expensive to obtain.

## Checks

The replay tested twelve nonvanishing component differences,
nine wrap counts and twelve direct Bernoulli coefficient
valuations on \(425,3713,14849\). For the [eight semiprime
controls](proth_cm58wrapgate.py) at \(M=395\), each of the
sixteen factor grids used the existing alias evaluator at
fourteen adjacent widths. The computed differences matched
the two-coefficient identity and gave the corresponding factor
by GCD on every individual grid. The controls supply the
components to test the identities.

The replay took 0.508 internal CPU seconds, 0.99 seconds elapsed
and 61,521,920 peak resident bytes, with one low-priority thread
and zero GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdedekind.py
~~~
