# One fixed form for the full two-square parity

The [52-bit calculation](proth_eta.md) has an alternative with a
single product of sparse series. It combines **all** valuations of
the even coordinate. Let
\[
 E_d=\prod_{j\ge1}(1-q^{dj}),\qquad
 F=E_6^3/E_1,\qquad G=E_1 E_{12}^3.
\]
Write a subscript on \(F,G\) for a coefficient, taken as zero at
a negative or nonintegral index. In characteristic two,
\[
 \boxed{ F_k=G_{5k+2}+G_{(k-7)/5}. }
\]
The second term matters on 683 of the first 10,000 inputs. It costs
nothing on trial survivors since they have no factor 5.
One integer coefficient of \(G\) also recovers a prime's two-square
representation. [Replay](proth_eta_rotation.py)

## Rotation and the correction for multiples

Put \(n=24k+17\). For every prime \(\ell=5\bmod24\), define
\(C(N)\) as the number of representations
\(N=X^2+36b^2\) with \(X,b>0\) odd, taken as zero at nonintegers.
Then the **integer count** of positive representations
\(n=A^2+y^2\) with \(A\) odd and \(y\) even is
\[
 C(\ell n)+C(n/\ell).                                               \tag{1}
\]

Write \(\ell=c^2+e^2\) with \(c\) odd and \(e\) even, using the
two-square theorem. Then \(e=2\bmod4\), and \(3\nmid ce\).
For each original pair \(4\mid y\) and \(3\nmid Ay\).
Multiply \(A+iy\) by \(c+ie\) or \(c-ie\), choosing the unique
sign making \(cy\pm eA\) divisible by 3. The new imaginary part
is 2 modulo 4, so taking absolute coordinates gives \((X,6b)\)
with \(b\) odd.

Conversely \(X+6bi\) is divisible in the Gaussian integers by at
least one of \(c\pm ie\), as its norm is divisible by \(\ell\).
Division gives an odd real coordinate and an even imaginary
coordinate. Neither is zero since \(n\) is nonsquare. Signs give
a unique positive pair for each choice of divisor. The two divisors
give distinct positive pairs when both divide, since the quotients
with one coordinate sign changed could coincide only if the
numerator is real or purely imaginary, and the quotients themselves
cannot be equal up to overall sign. Both divide precisely when
\(\ell\mid X\) and \(\ell\mid b\). These extra pairs are counted
by \(C(n/\ell)\), proving (1).

For \(N=13\bmod24\), \(X\) must be prime to 3. Choose its sign to
write \(X=\pm(1-6j)\), and put \(b=2i+1\). Then
\[
 (N-37)/24=j(3j-1)/2+6i(i+1).
\]
Euler's pentagonal identity and Jacobi's identity give exactly
\(G_{(N-37)/24}\) modulo 2. Over the integers, the same coefficient
sums \((-1)^{j+i}(2i+1)\). At a prime \(n\) the original count is
one, so the absolute value of the coefficient at \((\ell n-37)/24\)
is \(b\). Compute \(X=\sqrt{\ell n-36b^2}\) and divide by the
unique admissible Gaussian divisor. Substituting \(\ell=5\)
in (1) gives the boxed identity.

## Why combining rotations still leaves a long sum

Consider any XOR of at most \(2^{83048180}\) distinct pairs
\((\ell,t)\), where \(\ell=5\bmod24\) is prime with
\(\ell<2^{m/2}\) and \(n_t=1+2^m(2+3t)\) is in the prize batch,
\(m=332192807\). Use (1) for each pair. If the list is nonempty,
the resulting linear functional on **arbitrary coefficients in
place of \(E_1\)** still has more than \(2^{166096400}\) nonzero
weights. This includes the choice of a different rotation for each
label in a nonzero combination of window rows.

Each primary index \(J=(\ell n_t-37)/24\) is distinct. Equality of
two gives \(\ell=\ell'\bmod 2^m\), hence equality of both primes
and both labels. Coincidence with a correction would require
\(\ell\ell'=1\bmod2^m\), impossible in the size range. Choose the
largest primary \(J\), which exceeds \(2^{m-2}\). Its row reads
positions \(J-6i(i+1)\ge0\) for \(i\ge0\), at least \(\sqrt J/3\)
positions at this size.

For any other nonnegative index \(K\ne J\), an intersection requires
\(6\mid J-K\) and
\[
 |i-j|(i+j+1)=|J-K|/6.
\]
The first factor determines both indices because the sign is known.
There are at most \(\tau(|J-K|/6)\) intersections. Every correction
is smaller than its own primary, so the argument of \(\tau\) is at
most \(J\). The elementary bound \(\tau(d)\le 2^{12}d^{1/4}\)
follows by multiplying \(e+1\le p^{e/4}\) for primes \(p\ge16\)
and \(e+1\le4\cdot2^{e/4}\) for the six smaller primes. The last
inequality follows by checking \(0\le e\le6\) and then taking ratios.
All other rows can remove at most
\(2^{83048180+13}J^{1/4}\le\sqrt J/16\) positions. More than
\(\sqrt J/4>2^{166096400}\) survive.

This excludes listing the remaining weights after linear cancellation.
The real input is the sparse pentagonal series. Computing its
intersection with the triangular positions implicitly is still open.

## Checks

The replay multiplied the Euler products and compared 10,000
coefficients against divisor counts. It separately verified the
integer counts in (1) at 512 inputs for each of seven primes from
5 through 197.
The sparse product gave the same three 52-bit windows as the
[direct circle calculation](proth_eta_sparse.py). It recovered
the original coordinates at all five prime hits. The extra hit at
label 433 in the second example is the same composite as before.
The checks took about 0.33 CPU seconds on a low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_eta_rotation.py
~~~
