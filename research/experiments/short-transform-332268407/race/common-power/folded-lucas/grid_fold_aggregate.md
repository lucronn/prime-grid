# Two possible low words before the last shared fold

On the last square of the [shared fold](grid_layers_fold.md), a hit
requires one of at most two precomputed low words. A miss can skip
the high half of the square, the high part of the first product, the
second product and the decoding folds. At 64 retained bits the largest
layer needs the low 332,193,084 bits of the square and 145,228,821 bits
of the product. This is a terminal shortcut. It still needs the
penultimate state. [Arithmetic replay](grid_fold_aggregate.py)

## Exact quotient at a hit

Put \(A=6j+5,\ H=L^2,\ d=166096448,\ D=d+2t,\ B=2^D\),
\(g=186964201-d=20867753,\ C=2^gH,\ Y_t=BC,\ n=1+Y_t/A\).
We have \(A\mid C,\ 3A<B,\ 3A^2Y_t<B^2\).
The incoming signed state \(y\) has \(|y|<Y_t\) and represents
\((B/A)^2 3^{Y_t/4}\) modulo \(n\). Use Euclidean remainders on this
last update, including when the first fold gives a negative value.
For \(z=y^2\), compute
\[
 f=A\lfloor z/B\rfloor-C[z]_B,\qquad
 x=A\lfloor f/B\rfloor-C[f]_B .
\]
Both folds multiply by \(A/B\) modulo \(n\). Thus the exact terminal
condition is \(n\mid\Delta=A^2x+B^2\), by the Proth equivalence.

Since \(-Y_t<f<AY_t^2/B\), the second quotient is at least \(-C\).
Consequently
\[
 -4Y_t/3<-Y_t-(A-1)C\le x<A^2Y_t^2/B^2<Y_t/3 .
\]
Moreover \(A\mid x\). At a hit, \(q=\Delta/n\) must satisfy
\[
 q=B^2 n^{-1}\bmod A^3,\qquad
 \frac{B^2}n-\frac43 A^3<q<\frac{B^2}n+\frac13 A^3 .
\]
The inverse exists since \(n=1\bmod A\). The interval has length
less than \(2A^3\), so it contains at most two such integers.

To avoid a large division for the center, keep just the leading 160
bits of \(C\), zeroing lower bits to form \(\widehat C\). Use
\(T=\lfloor AB/\widehat C\rfloor\). Indeed,
\(0<AB/C-B^2/n<A^2/C^2\), while \(AB/C<2^{143}\) and the
relative truncation error is below \(2^{-159}\). Hence
\(|T-B^2/n|<1\). Even the enlarged integer interval
\([T-\lfloor4A^3/3\rfloor-1,T+\lfloor A^3/3\rfloor+1]\) has
length below \(2A^3\) since \(A\ge5\).

## Projection before the second product

For \(1\le b\le g\), both \(B^2\) and \(C\) vanish modulo \(2^b\)
and \(n=1\bmod2^b\). It suffices to compare the candidate words with
\[
 [\Delta]_{2^b}=
 \left[A^3\left\lfloor
 \frac{A\lfloor z/B\rfloor-2^g H[z]_B}{B}
 \right\rfloor\right]_{2^b}.
\]
For this comparison reduce \(z\) modulo \(2^{2D+b}\) and
\(H[z]_B\) modulo \(2^{D+b-g}\). The omitted multiples shift the
inner quotient by multiples of \(2^b\), including for negative inputs.
On a word match compute the exact \(\Delta\) and compare against the
at most two products \(qn\). Any resulting candidate still receives
the independent Proth check.

The Python control masks products after multiplication to verify the
precision requirement. A low-product implementation would be needed
to realize a timing gain. The same truncation does not determine the
input of the next nonlinear square.

## Coverage of the projection

There is a distribution-free count over possible input states. Fix
a label and allow every unit residue \(y\bmod n\), with any admissible
lift. The fraction that can pass the \(b=g\) gate is below
\(2^{-7580033}\). This counts a full residue space. It supplies no
probability for the specific base-three trajectory.

In fact \(x/A\) lies in an interval of length below \(2n\). Each
allowed word fixes this integer modulo \(2^g\) since \(A\) is odd.
At most \(2(2n/2^g+1)<6n/2^g\) integers remain. Each fixes the square
of a unit modulo \(n\) and hence has at most \(2^{\omega(n)}\)
preimages by the odd prime-power root count and CRT. All prime
divisors exceed \(N=50331647\) and \(n<2^{332192904}\), so
\(\omega(n)\le13287716<N/2\) and
\(\varphi(n)\ge n(1-\omega(n)/N)>n/2\). Dividing proves the bound.

The replay covered 448 scaled labels across all 32 layers. Each used
three lifts of the actual penultimate state and 48 additional seeded
inputs. The 10 primes gave 30 successful states in the 22,848 controls.
The 8-bit filter admitted 184 states. At 16, 32 and 64 bits it admitted
exactly the 30 successes. Every projected word agreed with the full
Euclidean folds, and every trajectory decision agreed with FLINT
and direct Proth tests.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_fold_aggregate.py
~~~
