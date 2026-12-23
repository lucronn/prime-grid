# Removing square contributions from the first locator read

The original \(X_{63965}\) has **1,690 unresolved terms** after 13
new zero certificates. Of these, 1,532 passed the deeper ordinary
sieve and 158 contain a known square.

A replacement series cancels all the square contributions to that read
with 23 fixed substitutions, leaving 1,532 terms. A larger finite
version works for the whole decoder. A universal version makes every
input to the decoder an exact prime bit. Computing the new remote
coefficients remains open. [Replay](grid_read_square.py) ·
[Original locator](grid_run_locator.md)

## Zero certificates for the original read

Write \(m=332192807,\ B=2^m,\ n_t=1+B(3t+2),\
0\le t<2^{26}\). The [small-prime parity sieve](proth_eta.md)
left 6,389,977 positions. Among them 5,827,164 have no factor
through \(2^{28}\). The remaining 562,813 have a nontrivial square
as their complete small-prime part.

The archived extensions above \(2^{28}\) screened ordinary trial
survivors. Reuse the [existing wide kernel](proth_eta_band34.cpp)
with the 562,813 square positions enabled. It visited 39,769,185
primes between \(2^{28}\) and \(2^{30}\) and gave **39,043 witnesses
on 37,694 distinct positions**. For every pair \((t,q)\), direct
modular powering verified \(q\parallel n_t\). Odd parity would require
\(n_t/q\) square. This is impossible at \(q\ne17\bmod24\) as
\(n_t=17\bmod24\). In the other cases the replay checks a nonsquare
residue of \(qn_t\) at a prime through 313.

The first locator row contains 21,313 terms. After the earlier parity
sieve there were 1,848 ordinary and 171 square positions. The existing
28- to 34-bit records remove 316 of the ordinary terms. The new
certificates remove these 13 square terms.

| Label \(t\) | \(p\) with \(p^2\mid n_t\) | \(q\) with \(q\parallel n_t\) |
|---:|---:|---:|
| 41,065 | 17 | 314,978,233 |
| 9,452 | 5 | 326,134,519 |
| 50,751 | 7 | 398,196,047 |
| 8,227 | 5 | 398,374,937 |
| 4,740 | 7 | 406,852,709 |
| 49,527 | 5 | 458,745,541 |
| 28,327 | 5 | 549,149,917 |
| 14,077 | 5 | 640,069,897 |
| 1,653 | 7 | 698,598,269 |
| 25,369 | 7 | 728,788,169 |
| 23,002 | 5 | 733,701,077 |
| 63,393 | 7 | 737,770,771 |
| 28,452 | 5 | 1,043,437,723 |

## Applying the same decoder to a different series

Over \(\mathbf F_2\), use \(W=\sum_{a>0,\ 3\nmid a}q^{a^2}\),
\(v(W(q))=q,\ G(w)=w/v(w)\) and \(P=W^{17}(1+W^3)\).
Take any set \(D\) of squarefree positive integers prime to six
containing 1. Define
\[
 P_D(q)=\sum_{d\in D}P(q^{d^2}),\qquad
 G_D(w)=G(w)\frac{P_D(v(w))}{w^{17}(1+w^3)} .
\]
Every \(P_D\) starts at degree 17 and is supported on \(17\bmod24\).
By substitution in the [locator identity](grid_run_locator.md),
with \(R(q^3)=W(q)/q\) and \(k=3j+2\),
\[
 [w^{Bk-16}]G_D=\sum_{t=0}^j
 [q^{n_t}]P_D(q)\,[z^{j-t}]R(z)^{-k}.
\]
Indeed the ratio defining \(G_D\) replaces \(P\) by \(P_D\) under
\(w=W(q)\), since \(qW'(q)/W(q)=1+W^3\).
Thus every response table and every query index applies to \(G_D\).
This changes the returned bits. The canceled terms in the original
read may still be nonzero.

## A finite filter on the actual interval

The 23 extra values of \(d\) for the first row are

~~~text
5 7 11 13 17 19 23 29 31 35 41 43 53 55 61 65 67 83 89 95 139 751 1049
~~~

For every selected \(d\) with \(d^2\mid n_t\) we checked that
\(b(n_t/d^2)=b(n_t)\), where \(b(n)=\tau(n)/2\bmod2\) on
\(17\bmod24\). To see the check, if all primes of \(d\) have even
valuation then stripping their squares changes only odd factors of
\(\tau(n_t)\). If \(p\mid d\) has odd valuation it is at least three.
For either parity to be one, \(n_t/p\) must be a square. This forces
\(p=17\bmod24\). For such \(p\) enumerate the single progression
\[
       t=(-2^{-m}-2)/3\bmod p^3
\]
using modular inverses, and check a nonsquare residue of \(pn_t\).
All 14,727 possible cases for the short list and all 14,821 for
the large list had witnesses through 83.

It follows that the new input at each \(t\) is
\(b(n_t)\sum_{d\in D}[d^2\mid n_t]\) modulo two. Every ordinary
survivor retains its previous input. The 23 additions cancel the
inputs of **532,585 of 562,813** square positions, including all 171
in the first row, before using any new 30-bit witnesses.

To choose the substitutions, form the squarefree product \(r_t\) of
the primes \(5\le p\le217733\) with \(p^2\mid n_t\), again with one
progression per prime. All 562,813 square positions have \(r_t>1\).
Process the distinct products in increasing order starting at \(D=\{1\}\).
Include a product \(r\) exactly when the current number of members of
\(D\) dividing \(r\) is odd. The new member toggles the desired count
and leaves every earlier count fixed. For any resulting \(d\),
\(d\mid r_t\) is equivalent to \(d^2\mid n_t\).

| Target square positions | Distinct products | Extra substitutions | Largest \(d\) |
|---|---:|---:|---:|
| First row | 25 | 23 | 1,049 |
| All rows | 1,328 | 1,294 | 500,305 |

For the second line the selected substitutions involve 564 primes.
With this list all 562,813 nuisance inputs are zero. A position with
only larger squared factors can still give an extra hit.

## Exact prime inputs at every label

Allow \(D\) to contain all squarefree integers prime to six, a locally
finite sum. For \(n=17\bmod24\) every \(n/d^2\) is still in that class.
Lift the coefficients to integers before dividing by two. Then
\[
 [q^n]P_D(q)=\frac12\sum_{d^2\mid n}\mu(d)\tau(n/d^2)
      =2^{\omega(n)-1}\pmod2 .
\]
The sign of each odd Möbius weight is immaterial since the individual
divisor counts are even. Each prime power contributes a factor of two
to the sum by subtracting the count two exponents earlier.
Thus the remaining ones are prime powers. If \(n_t=p^e\) then \(e\)
is odd since \(n_t=2\bmod3\). The quotient \((p^e-1)/(p-1)\) is odd,
so \(B\mid p-1\). An exponent at least three gives \(p^e>B^3\),
whereas \(n_t<B^2\). Only actual primes remain.

On the scaled grids the replay formed \(P_D(v(w))\) by direct
composition and separately computed the triangular transform from
FLINT prime inputs. All 148 reads agreed. Relative to \(G\), the
answers changed at 39 of 96 positions for \(m=5\), 12 of 40 for
\(m=7\), and 2 of 12 for \(m=9\).

Run the default checks for the scaled tests, 13 first-row certificates
and short-list valuation checks. The full replay also rebuilds the
parity mask, both substitution lists and the divisor sweep.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_square.py --full
~~~
