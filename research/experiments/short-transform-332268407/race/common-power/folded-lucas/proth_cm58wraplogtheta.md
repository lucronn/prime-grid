# Testing a binary recurrence for the theta and heat coefficients

The raw [eta calculation](proth_eta.md) and each of the
[seven exact fractional divisor powers](proth_cm58wraplogheat.md)
have large binary section rank on an intermediate progression.
After 50,000,000 of the repeated base-four sections in the eta
calculation, a uniform linear digit reader for the remaining
coefficient table needs width at least
\(5^{6000000}>2^{13931568}\).
The same bound holds for the exact rational value before rounding
the seven-reading interpolation. [Replay](proth_cm58wraplogtheta.py)

This tests an attempt to batch the calculation by keeping a
fixed-size vector at each radix step. The witnesses are unsieved
composites and depend on square factors. The argument leaves open
a reader specialized to the final short list, primitive square
corrections, and real approximations to the heat measurements.

## The intermediate table

For odd \(r\ge3\) and \(i\ge0\), write
\(n_r(i)=1+(2+3i)2^r\). The residue is 17 modulo 24.
The number of divisors equal to 1 modulo 6 is \(\tau(n_r(i))/2\)
because complementary divisors have opposite residues. Its parity
is the raw bit of the [theta series](proth_eta.md) at this input.
In detail put \(E_j=\prod_{a\ge1}(1-q^{ja})\). Then
\[
 f_r(i)=[q^{(n_r(i)-17)/24}]E_6^3/E_1
       =\tau(n_r(i))/2\bmod2.
\]
The coefficient index is \(2^{r-3}i+(2^{r-2}-2)/3\), so starting
at \(r=3\) one obtains the next odd r by selecting indices 2
modulo 4. To expand a finite table directly modulo two, use
Jacobi's triangular series for \(E_6^3\) and
\(1/E_1=\prod_{a\ge0}E_{2^a}\) by Frobenius.

At a binary cut j put low bits u on rows and high bits v on
columns, so \(i=u+2^jv\). Width w means an initial vector, one
linear transition per digit and a final linear functional, with
transition matrices allowed to depend on the digit position.
The table factors through the w coordinates at the cut, including
when read from the high end. Hence every submatrix has rank at
most w. This argument also applies to a homogeneous linear
recurrence on consecutive coefficients by splitting a matrix
power at the same cut.

## A large identity submatrix

Take \(r=100000003,\ j=29000000,\ a=6000000,\ d=15000000\).
Put
\[
 W=17\prod_{7\le p\le2^{19},\ p\ {\rm prime}}p .
\]
The replay counts 43,390 primes through \(2^{19}\), so
\(W<2^{830000}\). In particular \(17^2\mid W\). Choose the
\(5^a\) low parts
\[
 u=W\sum_{b=0}^{a-1}z_b5^{2b+1},\qquad 0\le z_b<5 .
\]
Each is below \(W5^{2a}<2^j\) by \(5^3<2^7\). Two different
low parts have a difference with 5-adic valuation equal to
\(2b+1\) at the first differing digit b.

For each u choose a positive integer \(c_u<51W2^{r+j}\) with
\[
 c_u=1\bmod51W,\qquad
 17\cdot 5^{2d}c_u^2=n_r(u)\bmod2^{r+j}.
\]
The required unit square is 1 modulo 8. A root lifts one bit at a
time by adding \(2^{b-1}\) when correcting bit \(b\ge3\).
The remaining congruence follows by CRT. Both sides of the
second equality agree modulo three. The integer
\(N_u=17\cdot5^{2d}c_u^2\) therefore has form
\(n_r(u+2^jv_u)\) with \(v_u\ge0\). For a different low part x,
the corresponding entry in this column uses
\[
 N_{xu}=N_u+3\cdot2^r(x-u).
\]
The same notation gives \(N_{uu}=N_u\). All entries are below
\(2^{329660022}\), since the exponent bound is
\(2d\cdot7/3+2(r+j+830000)+16\) and \(17\cdot51^2+3<2^{16}\).
They fit within the initial series length needed for the prize
exponent \(332192807\).

Every entry contains 17 to exact exponent one because
\(17^2\mid W\) and \(c_u=1\bmod17\). On the diagonal all
remaining exponents are even. Off the diagonal the exponent of
5 is odd and at most \(2a-1\). Thus \(\tau/2\) is odd exactly
on the diagonal. This gives the identity matrix over
\(\mathbf F_2\). It also certifies that the columns are distinct.

## The same submatrix for fractional powers

Write
\[
 B_t(n)=\frac1t\prod_{p^e\parallel n}\binom{t+e-1}{e},
 \qquad \Omega(n)=\sum_{p^e\parallel n} e .
\]
For \(t=2^{-k},\ k\ge1\), every numerator factor \(t+b\)
with b a nonnegative integer has valuation \(-k\) at two. Thus
\[
 v_2(B_t(n))=-k(\Omega(n)-1)-\sum_{p^e\parallel n}v_2(e!).
\]
A diagonal value has valuation at most
\(-k(2d)-2d+10\), since \(v_2((2d)!)=2d-10\) by the
binary digit sum and the factor 17 adds one to \(\Omega\).

The spacing forces every entry to avoid all primes through
\(2^{19}\) except 5 and 17. Indeed each other prime in W divides
the row difference and misses \(N_u\), and all entries are
coprime to six. Off the diagonal this gives
\[
 \Omega(N_{xu})\le 2a+\lfloor332192807/19\rfloor
                 =29,483,831=:A .
\]
The off-diagonal valuation is at least \(-k(A-1)-A\).
Every column has a strictly smaller valuation on its diagonal.
In the determinant the identity permutation therefore gives
the unique term of minimum valuation. This proves full rational
rank for each of the seven tables.

The interpolation weights at zero for \(t_k=2^{-k}\),
\(1\le k\le7\), are \(w_k=\prod_{i\ne k}t_i/(t_i-t_k)\).
Their valuations are \(k(k-1)/2\). For the sum
\(\sum_k w_k B_{t_k}\), consecutive term valuations differ by
\(k-(\Omega-1)\). At a diagonal entry these are strictly negative,
so the last term sets the valuation, adding 21 to its previous
bound. Every off-diagonal value still has valuation at least
\(-7(A-1)-A\), strictly larger. The determinant argument
applies again. This is an exact arithmetic statement. Rounding
the interpolant changes the tables.

## Reduced measurements

The replay expanded the first 65,536 binary eta coefficients by
shifted pentagonal polynomials. They all agreed with a direct
Lambert-series count of divisors 1 modulo 6. It then computed
the binary ranks of square tables \(0\le u,v<2^j\).

| r | Cut j | Dimension | Rank |
|---:|---:|---:|---:|
| 3 | 8 | 256 | 255 |
| 5 | 7 | 128 | 127 |
| 7 | 6 | 64 | 63 |
| 9 | 5 | 32 | 32 |
| 11 | 4 | 16 | 16 |

Independently it built two small congruence submatrices by root
lifting and checked every integer by FLINT factorization. The
raw bit gave the identity in dimensions 25 and 5. The 5-by-5
case used \(r=3,j=15,d=4,a=1,W=7\cdot11\cdot13\).
Exact rational determinants were nonzero on all seven heat
tables and their interpolant. The minimum off-diagonal valuation
gaps by column were 16, 23, 30, 37, 44, 51 and 58. All
off-diagonals vanished in the interpolated small example.
The replay used 0.11715 internal CPU seconds, 0.46 seconds
elapsed and 67,534,848 peak resident bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogtheta.py
~~~
