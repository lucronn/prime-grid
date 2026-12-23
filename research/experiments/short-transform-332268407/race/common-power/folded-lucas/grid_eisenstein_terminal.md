# Jumping to the first quotient at both base-five endpoints

The [checkpoint replay](grid_eisenstein_window.md) used three quotient
windows near the start. The first window can be computed directly at
both actual endpoint exponents. This used **0.11 CPU seconds** for the
two full-size projections. They describe division by \(3^P\). The
primality test requires information modulo \(1+4^j3^p\).

[Single-thread replay](grid_eisenstein_terminal.py) · [Endpoint proof](grid_eisenstein_slice.md)

## A common suffix

Put \(P=209590369,\ Q=209667649,\ J=16384,\ L=Q-P,\ K=2^{64}\),
\(H=K^2 4^J3^L\). For the unreduced integer after k cubings write
\[
 T_k=5^{4^J3^k},\qquad c_k=4^J3^{k+1},\qquad V_k=(T_k-1)/c_k.
\]
Lifting the exponent gives \(v_2(V_k)=2\) and \(v_3(V_k)=0\).
Cubing gives an exact recurrence
\[
 V_{k+1}-V_k=c_k V_k^2(1+c_kV_k/3).
\]
For \(k\ge1\) the last factor is a unit at 2 and 3. Hence for every
\(k\ge P-1\), V has a constant residue even modulo
\(2^{2J+4}3^P\), a 332,225,648-bit modulus.

To get the first window the smaller residue
\(\mu=V_k\bmod K3^L\) suffices. Indeed
\[
 \lfloor KT_k/3^P\rfloor\bmod H
 =K4^J3^{k+1-P}\mu\bmod H,\qquad k\ge P-1.
\]
The scaled additive constant \(K/3^P\) lies between zero and one.
This equation handles X at \(k=P-1\), Y at \(k=Q\), and every
intermediate row. The right side varies because of the explicit
power of three.

For the binary part first compute
\((5^{2^{64}}-1)/2^{64}\bmod K\) using a power modulo \(K^2\).
Increasing the number of squarings beyond 64 or multiplying the
exponent by an odd integer preserves the normalized value modulo K
by the binomial theorem. The extra divisor 3 in V calls for multiplying
by \(3^{-1}\bmod K\).

For the ternary part the convergent 3-adic logarithm gives
\[
 V_k=\log(-5)/3\bmod 3^L.
\]
Indeed \(\log T_k/c_k=\log(-5)/3\). Every term beyond the first in
\(\log(1+c_kV_k)/c_k\) has valuation at least \(k+1\) for \(k\ge1\).
The replay checks two series by exact rational binary splitting,
\[
 -\frac13\sum_{i\ge1}\frac{6^i}{i}
 =-\frac16\sum_{i\ge1}\frac{(-24)^i}{i}.
\]
They follow from \((-5)^2=25\). The tail starting at \(i=L+33\)
vanishes because \(i-1-\log_3 i\ge L\) there and increases.
After removing powers of three from the denominator the remaining
unit is invertible. The two series agreed at all 77,280 ternary digits.

## Where the information disappears

On 126 small labels, direct modular powers independently verified the
normalized projections immediately before and after cubing. Eight
labels were prime. For each of those eight, \(T_{p-1}\ne1\bmod N\)
and \(T_p=1\bmod N\), with identical normalized suffixes at the two
steps. On a prime of the full grid the same change is forced by cubic
reciprocity, while the common suffix above is fixed. Thus a change in
this suffix cannot signal the transition. Computing the missing
contribution from the actual candidate modulus remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_terminal.py
~~~
