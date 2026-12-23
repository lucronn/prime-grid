# Two negative-twist fields for every signed quartic

The common order \(27\cdot2^{20}\) supplies two distinct 64-bit
primes per signed row for both the 96-unit primary and the 108-unit
deterministic replay. Every root takes the negative twist. The
[original panel](prime_norm_window_wheel_quarticrecheck.md) keeps all
159 multipliers, 109,970,845 raw positions and 15,993,105 TF17
survivors. Choosing the fields by the sign of the cubic term is
essential.

## Exact field test

Let \(F_v(Z)=Z^4+Z^3+vZ^2+1\). For \(p\equiv-1\bmod 3\cdot2^{20}\)
the quadratic character satisfies \(\chi(2)=1,\ \chi(-1)=-1\).
If \(r\) is a root of \(F_v\), then \(x=tr\) is a root for cubic
coefficient \(t=\pm1\). The required twist has
\(\chi(x2^{-a})=t\chi(r)=-1\) for every \(a\) of this sign. Test

\[
  Z^{(p-1)/2}\equiv -t\pmod {F_v(Z)}.
\]

This is necessary by interpolation at four distinct roots. It is
sufficient because \(F_v\) then divides \(Z^{p-1}-1\), which splits
with simple roots in the prime field. A single field can serve only
one sign of a given multiplier. The search keeps the two largest
passing primes for each sign. They maximize the available product
on their progression.

For each order \(D\) below, descend from
\(p=D\lfloor 2^{64}/D\rfloor-1\) in steps of \(D\), stopping on
coverage or after 40,000 positions. Use FLINT's proven-prime test.
For every selected prime also verify the strong probable-prime tests
at the first 12 prime bases, deterministic below \(2^{64}\). Each
test reduces to one odd power since \(p\equiv3\bmod4\).
Recover four distinct roots and check each polynomial and character
directly. Generate an element of exact order \(D\) in the norm-one
group and check the [existing twist](prime_norm_window_wheel_quarticprice.md)
on the first and last exponent of each sign.
[Sorenson and Webster, Strong pseudoprimes to twelve prime bases](https://arxiv.org/abs/1509.00864)

## Coverage

The [replay](prime_norm_window_wheel_quarticnegfields.py) rebuilds
the original native widths and applies the rational six-bit
Bernstein inequalities to the last exponent of each parity. The
height is increasing, so a passing endpoint covers every earlier
exponent of that parity. A failed endpoint triggers bisection in
steps of two and direct trial division through \(2^{17}\) on the
lost positions. The product column gives a lower bound relative
to \(2^{128}\).

| Order | Positions scanned | Primes tested for splits | Distinct primes used | Minimum product ratio | Raw losses | TF17 losses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(3\cdot2^{33}\) | 21,193 | 1,453 | 387 | .999951232806 | 348 | 50 |
| \(3\cdot2^{20}\) | 20,097 | 1,308 | 403 | .999999994001 | 0 | 0 |
| \(27\cdot2^{20}\) | 26,356 | 1,818 | 405 | .999999925654 | 0 | 0 |

The first order loses capacity on 67 of 318 signed rows, up to
14 positions per signed row. The second order is exactly twice
the primary length. The third is the least common multiple of
twice the two lengths. Every pair passed the deterministic wide
coefficient bound. All 5,088 endpoint twists per order passed at
the primary length, plus 5,088 at the wide length for the joint
order.

## Consequence for packing

For even \(n\), let \(\eta\) have order \(2n\), \(\zeta=\eta^2\)
and \(h=u\eta\) with \(u\in\mathbb F_p\), \(h^n=x2^{-a}\).
The scalar \(u\) exists because \(-x2^{-a}\) is a square and
\(\gcd(n,(p-1)/2)=1\). The norm-one identity
\(\overline h\,\zeta=h\) sends spectral index \(j\) to
\(-1-j\bmod n\) under conjugation. Exactly one member of each pair
is even. Writing \(m=n/2\), the even bins are the length-\(m\)
transform at root \(\zeta^2\) of

\[
 h^i (d_i + h^m d_{i+m}),\qquad 0\le i<m ,
\]

where \(d_i\) includes the real weight before the twist.
Since \(\eta^m=\pm\sqrt{-1}\), the two real coefficients separate
after untwisting. This verifies the field prerequisite for the packed
transform. Its cost requires a matched implementation and timing.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticnegfields.py
~~~

The three-order replay on one M4 thread took 4.67 CPU and 4.91
wall seconds with peak RSS 36,241,408 bytes. The preliminary
two-order run used 2.55 CPU seconds and the polynomial timing
probe used .21 CPU seconds. GPU and cloud usage were zero.

## Positive twists for the three-field square

The [deterministic three-field layout](prime_norm_window_wheel_quartictriple.md)
at \(n=2^{20}\) also admits **three all-positive fields per signed
row**. Use \(p=2^{64}-1-k2^{32}\) in increasing order of
\(2\le k<65,536\), changing the polynomial test to
\(Z^{(p-1)/2}=t\bmod F_v\). The limiting row \((v,t)=(31,-1)\)
received its third field at **\(k=41,336\)**. The search visited
41,335 offsets, 1,853 primes and 116,793 polynomial tests.
All 318 triples use 580 distinct primes. The smallest product
exceeds \(.99997605704984\cdot2^{192}\). Every native coefficient
bound at the full rectangular endpoint fits the centered final
Garner digit with the required \(p_0p_1\) reserve. All 7,632
endpoint twists were real at the two ends of the exponent range.

Every selected prime also has a norm-one element with
\(2^{31}\)-st power \(-1\). Modulo any prime divisor \(r\) this
forces order \(2^{32}\) in a group of size \(r-1\) or \(r+1\).
Hence \(r\ge2^{32}-1\), and \((2^{32}-1)^2>p\) for \(k\ge2\)
proves primality. For a negative twist use the positive triple
of \((v,-t)\) and negate its signed roots. The same coverage and
product bound follow because \(\chi(-1)=-1\). The replay directly
checks positive twists only.

### Unsigned digit correction

For \(d=2^{64}u+l\) with unsigned low word \(l\), let
\(g=2^{64}-p=1+k2^{32}\). At \(|u|=2^{16}\) the largest
adjustment magnitude \(M=g|u|\) is
11,635,049,637,311,741,952. This exceeds signed 64-bit range.
Compute \(M\) unsigned. It satisfies \(M<p\) and
\(2^{64}-1+M<2p\). For \(u<0\) subtract \(M\) from \(l\),
subtracting \(g\) from the wrapped result on borrow. Otherwise
add \(M\) and add \(g\) on carry. Subtract \(p\) if the result
is at least \(p\). The carry branch gives \(l+M-p\), and the
borrow branch gives \(l-M+p\). Both lie in \([0,p)\).
The [replay](prime_norm_window_wheel_quarticnegfields.py)
checked 27,840 unsigned limb probes against exact remainders at
all selected moduli, including both sides of the correction
thresholds.

The original three-field conversion uses offsets in units of
\(2^{33}\). For this progression substitute shifts 32 and 96
for 33 and 97 and use \(k_0k_1B\) in place of
\(4\kappa_0\kappa_1B\) in the \(2^{64}\) term. This follows
by expanding \(p_0p_1\). The triple replay checks the margin
and input conversion. Its timings measure field preparation
and arithmetic checks on one M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticnegfields.py --triple
~~~

The initial search and replay with digit probes used a combined
3.06 CPU and 3.32 wall seconds, peak RSS 42,532,864 bytes.
GPU and cloud usage were zero.
