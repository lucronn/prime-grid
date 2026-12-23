# One positive definite form for the aligned rows

For every survivor of the [revised grid](grid_radial_theta.md) put
\(b=W/a,\ m=bn\). The coefficient of **one four-square series
modulo 32** at m recovers the [two-square parity](grid_radial_theta_batch.md)
at n. The series uses two fixed linear congruences. The ordinary
four-square series works as well if 41 bits are available.

The 9,975,704 surviving addresses occupy 62 aligned rows. The row
spans have 111,230,271 through 111,230,276 bits, compared
with the [original spacing](grid_radial_theta.md) of at least
\(2^{332192771}\) in n. Adjacent aligned positions in one row still
differ by more than \(2^{111230235}\). Fast sparse coefficient
extraction remains open. [Replay](grid_radial_theta_norm.py)

## Aligning the large terms

Write \(W=\operatorname{lcm}(1,\ldots,70)\), \(W_o=W/64\),
and let P be the product of odd primes through 262,144.
With the [stored parameters](grid_radial_theta.draw), let k and z
be the two row values used in
\[
 n=1+2q(ak+Pt_a/r_a+4a^2Pz),\qquad
 r_a=\gcd(a,P),\quad 0\le t_a<4a.
\]
The corrected n is 5 modulo 8, and every survivor is coprime to W.
The ordinary sum of two squares at \(m=(W/a)n\) can lose a prime
signal when a prime equal to 3 modulo 4 divides b to odd exponent.

The common term and displacement at the new index are
\[
 m_a=2qWk+\Gamma\left(az+\frac{t_a}{4ar_a}\right)+W/a,
 \qquad \Gamma=8qWP .
\]
For two scales differing by \(h>0\) in a row, the difference in
increasing order is strictly between
\(\Gamma(hz-2)\) and \(\Gamma(hz+1)\), since \(\Gamma>W\).
The minimum saved z is 975,208,839,330,361,517. Bounding q and P
between their 192-bit prefixes and the next prefixes gives a
111,230,177-bit \(\Gamma\). At the two extreme surviving scales in
each row the lower and upper bounds yield the same bit length.
The code uses only the saved screen and z for this comparison.

## Extracting the bit

Let \(R_4(m)\) count ordered signed integer four-tuples of norm m.
Jacobi's four-square theorem gives
\[
 R_4(m)=8\sum_{d\mid m,\ 4\nmid d}d
       =8\,\epsilon(b)\,\sigma_1(b_o)\,\sigma_1(n),
\]
where \(b_o\) is the odd part of b, \(\epsilon(b)=1\) for odd b
and 3 for even b. We used \(\gcd(n,b)=1\).
Since \(n=1\bmod4\), its complementary divisors are congruent
modulo four. As n is a nonsquare, each pair contributes two
modulo four. Consequently
\[
 \sigma_1(n)/2=\tau(n)/2=[z^n]\Delta(z)^5\pmod2 .
\]
For the last equality, the divisor count is two modulo four exactly
when one prime occurs to exponent 1 modulo 4 and all other exponents
are even. That prime is 5 modulo 8 and the two-square test has the
same rule.

With the low bit numbered zero, read bit
\(4+v_2(\sigma_1(b_o))\) of \(R_4(m)\). Among the saved survivors
every bit from 14 through 40 occurs. There are 132 positions at
bit 14 and 51 at bit 40. The replay checks the congruences against
each odd prime of W for every survivor. At primes of a it verifies
the row seed's unit condition. At the other primes it uses the
original row residues.

## One fixed mask reduces the precision

Choose the following constants.
\[
 \begin{aligned}
 W_o&=1237685644295142061300956675,\\
 u&=270496323330512906841221800,\\
 v&=392082706120302867942655232 .
 \end{aligned}
\]
For each prime power exactly dividing \(W_o\), take the
lexicographically first pair of nonnegative residues with
\(u^2+v^2=-1\) in that modulus. Recombine the two coordinates
separately by the Chinese remainder theorem. The largest local
modulus is 67.

For any integer vector \((x,y,s,t)\) write
\(M=x^2+y^2+s^2+t^2,\ d=\gcd(M,W_o)\). Sum \(Z^M\) over the
vectors satisfying
\[
 x=us+vt\bmod d,\qquad y=-vs+ut\bmod d .
\]
This mask depends only on the vector modulo \(W_o\). In particular
its two linear forms are shared across rows and scales.

For a fixed coefficient M the value of d is fixed. The allowed
vectors then lie in an index-\(d^2\) lattice. In coordinates
\(x=dA+us+vt,\ y=dB-vs+ut\) the norm divided by d is
\[
 d(A^2+B^2)+2A(us+vt)+2B(-vs+ut)
       +\frac{1+u^2+v^2}{d}(s^2+t^2).
\]
This is an integral positive definite form with integral Gram
matrix and determinant \(d^4/d^4=1\). Every such lattice of rank
at most four has an orthonormal integral basis. Indeed, in rank
\(j=1,2,3,4\) the radius-\(\sqrt2\) ball has volume strictly
above \(2^j\). Minkowski's theorem, applied with slightly smaller
radius, gives a nonzero vector of squared length less than two.
Its norm must be one. Subtracting integral multiples of that unit
vector splits off an orthogonal summand, leaving determinant one
in rank \(j-1\). Induct to obtain the basis.

Thus at every positive M the coefficient of this masked series is
exactly \(R_4(M/d)\). At \(M=m=bn\) we have \(d=b_o\), so the
answer is \(8\epsilon(b)\sigma_1(n)\). Its **bit 4** is the desired
parity, even with odd powers of inert primes in b. A parity hit
can include a prime times a square and still requires the
[primality proof](grid_radial_order_tree.md).

## Checks and limits

* At 46 divisors including \(W_o\), every exact prime power and its
  complement, lattice reduction found a basis. The replay checks
  the unimodular changes and the exact Gram matrices \(dI_4\).
* At 38 small indices direct enumeration checked 896,704 ordered
  signed vectors, of which 95,408 survived the mask. Both coefficient
  readings agreed with the divisor-count bit. These checks used the
  full constants u and v above.
* Only the masks, bit positions and index spacing were computed on
  the full grid. Direct evaluation of the four-square coefficients
  would still require large-index arithmetic. Grouping the powers
  of two into the known factor \(\epsilon(b)\) controls precision,
  while the displacement bounds concern the sizes of the intervals.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta_norm.py
~~~
