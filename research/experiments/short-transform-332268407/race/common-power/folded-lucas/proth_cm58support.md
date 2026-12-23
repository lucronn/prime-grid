# Which primes can the shifted Jacobi probes see?

The [32 features](proth_cm58shift.md) exposed **three new
composites** among the [previous 13,886,960 survivors](proth_diffusion_fareyboxzeros.md).
All three exclusions have small prime divisors. The sign
ranking added no verified exclusion. [Rebuild the mask](proth_cm58support.py)

## Complete support of the 32 probes

Put \(w^2=-58,\ U=166\,096\,403,\ S=2^U(3073+6i)\) and
\(n_i=1+58S^2\). Reduction at \(w=58S\) is valid modulo \(n_i\).
Use the [degree-sixteen polynomial](proth_cm58octic.md) \(H\).
For each \(1\le c\le16\) compute \(H(c+w)=A+Bw\). Its
conjugate is \(H(c-w)\). A common divisor with either probe
must divide \(A^2+58B^2\). Conversely, if a prime \(p\mid n_i\)
divides that norm, at least one of these two orientations
vanishes modulo \(p\). This follows by multiplying their values.

Factoring the sixteen norms found 36 distinct split primes,
25 above \(2^{24}\), and the inert primes 3, 5, 11 and 103.
The only other prime in the norms was 2. All split primes
passed the local octic and square-root tests. The replay also
checked \(X^p=X\bmod(p,H)\) at each such prime.
For \(p>2^{24}\), solve the two progressions for \(i\) from
\(w^2=-58\bmod p\) and independently from
\((3073+6i)^2=-1/(29\cdot2^{2U+1})\bmod p\). Only four primes
hit the interval \(0\le i<2^{26}\).

| Prime | Raw hits | Newly excluded index | Vanishing input to \(H\) |
|---:|---:|---:|---|
| 21,028,009 | 7 | — | — |
| 26,522,033 | 6 | 63,446,890 | \(3-w\) |
| 38,469,713 | 4 | 13,514,551 | \(4-w\) |
| 87,663,089 | 1 | 64,922,052 | \(12-w\) |

A second check certified each new divisor by trial division
through its integer square root, evaluated the polynomial from
its two printed coefficients \(A(X),B(X)\) in the octic note,
and checked \(1+928(3073+6i)^2(2^{55\,365\,467})^6\bmod p\).
All three positions had value one in the prior mask. Clearing
just these positions independently gave the same result.

There are **53,221,907 verified composites and 13,886,957
unresolved labels**. SHA-256 of the \(2^{26}\)-byte mask, one
for unresolved and zero for excluded, in increasing index order

~~~text
6f8ac17cfd496ad6ce35be44905d01639ca146c5d9e81cb2f199fc658f99b9f7
~~~

At independent equal rates with total mean 1.78825, the
50% projection falls by two tests to 5,382,751. With one
repeat at 2,300,000 T4 seconds per proof and 1,000 seconds
setup this is 392,577.68 T4-years. These are model projections.
The measured CPU work is additional.

## A support restriction for arbitrary integral shifts

Allow **any** \(a,b\in\mathbf Z\). For \(H(a+bw)=A+Bw\)
the Jacobi symbol is that of \(A+58BS\) modulo \(n_i\).
If the expression is identically zero, return zero. Otherwise,
by the [reciprocity reduction](proth_diffusion_fareygenus.md)
the sign and zero bit are determined by the dyadic data and
the values of \(S\) at odd primes dividing
\[
             (58B)^2+58A^2=58(A^2+58B^2).
\]
Indeed the square of the content divides this integer and
the primitive norm is the quotient by that square. The dyadic
corrections are fixed since \(8\mid S\), and \(n_i=1\bmod29\).

At **any split prime** \(p\ne 2,29\) of this support, reduce
\(w\) at the two roots of \(-58\). The product of the values
of \(H\) vanishes, so one is a root evaluation giving zero.
Thus \(p=x^2+3712y^2\) by the local criterion. At an inert
prime the norm can vanish only if both coordinates vanish
modulo that prime, so the content term can still use its data.
An inert prime never divides \(n_i\).

This explains a difficulty with these observations. The desired
test rejects a label if any of its prime factors **fails** the
form. The split primes supporting the reciprocal evaluations
all **pass** it. This holds for adaptive choices of the shifts
as a statement about the additional local data used by each
evaluation.

## Projecting that restriction under a model

Use the [shared random units](proth_diffusion_fareybudget.md)
on the current pool. Give each unexamined split prime
\(2^{24}<p\le Y=2^{166\,096\,435}\) an independent uniform
unit replacing \(2^U\bmod p\), shared across labels. Previously
checked data are fixed. Hold inert data and primes beyond this
range fixed or independent of these units. Interpret each
query by its reciprocal formula. The winning event requires
avoiding all strikes and passing an independent coin chosen to
give prior \(v=1.78825/13\,886\,957\) per label, feasible by the
[previous survival bound](proth_diffusion_fareybridge.md).
The target labels are deterministic, so this is a comparison
experiment.

Give the selector all the units at supported split primes for
free. Conditional on this information, each label is either
excluded or has posterior at most
\[
       v\prod_{p\ \mathrm{revealed}}\frac{p-1}{p-3}.
\]
Only two of the \(p-1\) units at each prime could have excluded
it. The remaining primes and acceptance coins are independent
of the revealed values. A union bound on the at most twelve
labels along the all-failure path gives the table. Terminal
tests return a success bit. The selector can adapt queries using
revealed data, earlier answers and independent randomness.

For all integral shifts together, use all permitted primes in
range. By the [CM prime sum](proth_cm58depth.md),
\(\sum 2/(p-1)<0.996339\). For \(t=2/(p-1)\),
\(-\log(1-t)-t\le t^2\) in this range. The total remainder
is at most \(4/(2^{24}-1)\). Thus the log gain is below 0.99634.
Including the earlier twelve signs adds at most the corresponding
product over their six norms' odd prime parts.

| Data granted | Upper marginal gain | Twelve-try upper probability |
|---|---:|---:|
| Primes behind all 32 fixed signs | 1.000000259× | 0.000154527% |
| Primes behind every integral shift | 2.708350× | 0.000418512% |
| All integral shifts and the twelve earlier signs | 2.708350× | 0.000418512% |

The first row even includes the already checked primes above
\(2^{24}\). The bounds require the stated model of available
information. They give no unconditional restriction on an
algorithm using other arithmetic of the actual inputs. In
particular exhaustive evaluation on the actual ring would
decide root existence.

## Accounting

The low-priority one-thread M4 run used 6.3228 CPU seconds
to rebuild the previous mask and 0.2011 for the extension
and estimates. It took 6.90 elapsed seconds and 227,016,704
peak resident bytes. A replay including the independent witness
and byte-by-byte mask checks used 6.3632 and 0.2375 CPU seconds,
7.18 elapsed and 351,240,192 peak resident bytes. Development
checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58support.py
~~~
