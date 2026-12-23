# Can a known Mersenne prime seed a larger prime through point counts?

For the [GIMPS prime](https://www.mersenne.org/primes/?press=M136279841)
\(P=2^p-1,\ p=136279841\), the extension-field factors that impose an
order \(m\ge3\) skip the whole **100 to 150 million digit interval**.
This holds even for products and quotients with enormous cancellation.
An elliptic curve defined over the cubic field itself does give a
123,072,960-digit family with a rigorous Lucas certificate. Uniform
selection on its screened labels has prime probability below
**0.0001641%**, by a finite count. [Replay](grid_record_reseed.py)

## The missing sizes

Let \(A\) be an abelian variety of dimension \(g\) over
\(\mathbf F_{P^b}\), with \(2g\) Frobenius roots \(\pi_i\). Define
\[
 R_m(A)=\left|\prod_i\Phi_m(\pi_i)\right|,\qquad
 \#A(\mathbf F_{P^{bn}})=\prod_{m\mid n}R_m(A).
\]
These factors are attractive because if \(R_m\) is prime and exceeds
\(m\), it must be \(1\bmod m\). Indeed it is the absolute resultant
of the Frobenius polynomial and \(\Phi_m\). At this prime the Sylvester
matrix has nullity exactly one by Smith normal form. The polynomials
have a linear gcd and their common root has order \(m\).

Take any products and quotients \(V=\prod R_{m_j}(A_j)^{e_j}\), with
\(e_j\) arbitrary signed integers and \(W=\sum_j |e_j|g_j\le2^{68139910}\).
The indices and extension degrees are unrestricted. By the Weil bounds
\(|\pi_i|=P^{b/2}\), and Möbius inversion gives
\[
 \left|\log|\Phi_m(\pi_i)|-\varphi(m)\log|\pi_i|\right|
 \le\sum_{d\ge1}\frac{|\pi_i|^{-d}}{1-|\pi_i|^{-d}}
 \le\frac{P^{-1/2}}{(1-P^{-1/2})^2}\le\frac4{\sqrt P}.
\]
Consequently \(P^K/2<V<2P^K\) with
\(K=\sum e_j b_jg_j\varphi(m_j)\), since \(8W/\sqrt P<1/128\).

* For \(m_j\ge3\), \(K\) is even. Even multiplying by \(a/c\)
  with \(1\le a,c\le2^{46830000}\), \(K\le2\) gives fewer than
  100 million digits and \(K\ge4\) gives more than 150 million.
* Allowing **all** indices including 1 and 2 still skips 100,000,000
  through 100,001,000 digits for \(1\le a,c\le2^{59630000}\).
  Compare \(K\le2\) with \(K\ge3\).
* For a single unadjusted elliptic point count the only possible field
  degree in the broader interval is three. A curve descended from
  \(\mathbf F_P\) gives a composite count, since both \(R_1\) and
  \(R_3\) exceed one.

The bounds use one seed prime. Mixing unrelated field characteristics
or extracting an unrestricted large divisor is outside these estimates.

## A degree-three family with a proof

Use ordinary elliptic traces over \(\mathbf F_{P^3}\). By the
Deuring–Waterhouse classification, every integer \(|t|<2P^{3/2}\)
prime to \(P\) occurs, and ordinariness requires \(P\nmid t\).
The counts \(N=P^3+1-t\) therefore cover the Hasse interval except
the class \(1\bmod P\). For the opposite sign set
\[
 t=2+Pu,\qquad u\text{ odd},\quad |u|\le2\lfloor\sqrt P\rfloor-1,
 \qquad N=P^3-1-Pu.
\]
Here \(P\mid N+1\). Both the Hasse bound and \(P\nmid t\) hold.
The interval lies within relative error \(2^{-100}\) of \(2^{3p}\).

For every odd prime \(P\ge31\) in this construction, no proper divisor
of \(N\) above one can be \(\pm1\bmod P\). Otherwise write
\(N=(aP-1)(cP+1)\) with \(a,c\) positive even. Then
\(P^2-u=acP+a-c\), so \(ac\le(P^2+2\sqrt P)/(P-1)<P+2\).
Thus \(|a-c+u|<(P+2)/2+2\sqrt P<P\). This odd integer would have
to be divisible by \(P\), a contradiction.

The [Lucas proof](grid_record_minus.md#an-independent-certificate)
now applies directly. Require \(\gcd(T-2,N)=1\) and \(V_P(T)=2\bmod N\),
where \(V_0=2,V_1=T,V_{i+1}=TV_i-V_{i-1}\). At every prime divisor,
a root of \(Z^2-TZ+1\) then has order \(P\), forcing that divisor
to be \(\pm1\bmod P\). Conversely a prime \(N\) has such a root
in the cyclic norm-one group of size \(N+1\). Try
\(T=V_{P^2-u}(s)\) with \(s^2-4\) a quadratic nonresidue. An unsuitable
seed can require another trial. The generating index still has about
\(2p\) bits and the verifying index has \(p\) bits.

## Finite bound after screening

Take any arithmetic progression of \(M\ge2^{60000000}\) consecutive
terms of stride \(d>0\) in the cubic Hasse interval. Retain ordinary
traces and require \(N\) free of prime factors through the viewer limit
\(Z=536838145\). Choose uniformly among the survivors of that progression.
A progression with all traces divisible by \(P\) gives no ordinary
labels. A common factor of \(d\) and \(N\) precludes primes, since
\(d\le2^{204419764}<N\).

Otherwise ordinary status excludes at most \(M/P+1\) terms. Write
\(B_d=\prod_{\ell\le Z,\ \ell\nmid d}\ell/(\ell-1)\) over primes.
By inclusion-exclusion there are at least
\(M/B_d-2^{\pi(Z)}-M/P-1\) survivors. Brun–Titchmarsh bounds the
number of primes in this progression by \(2Md/(\varphi(d)\log M)\).

For \(Y=2^{20}\), the replay computes the product \(B_1(Y)\) directly.
With \(c=1.25506\), the Rosser–Schoenfeld bound
\(\pi(x)\le cx/\log x\) gives \(\pi(Z)<34000000\), and
\[
 \log\frac{B_1}{B_1(Y)}
 \le\frac c{\log Z}-\frac{\pi(Y)}Y+
 c\log\frac{\log Z}{\log Y}+\frac1Y.
\]
This follows by partial summation of \(1/\ell\) and bounding the
remaining terms by \(1/(\ell(\ell-1))\). Thus \(B_1<38.747\).
The reciprocal correction for the three subtractions in the survivor
bound is below \(1+2^{-80}\). In the ratio \(B_d\,d/\varphi(d)\),
the primes dividing \(d\) through \(Z\) restore exactly the omitted
factors of \(B_1\). The remaining primes contribute a multiplier below
\(\exp(204419764/(28(Z-1)))<1.014\).

| Uniform population after screening | Step | Upper bound on prime probability |
|---|---:|---:|
| Whole ordinary interval | 1 | \(5.47\cdot10^{-7}\) |
| Above family of \(2\lfloor\sqrt P\rfloor\) labels | \(2P\) | \(1.641\cdot10^{-6}\) |
| Any qualifying long progression | \(d\) | \(1.89\cdot10^{-6}\) |

The first two use respectively \(M\ge2^{204419760},2^{68139920}\).
The estimates concern uniform **traces**. Sampling curves by coefficients
weights the traces differently. Very short slices and further arithmetic
signals could have different rates.

## Small checks

The replay evaluated 816 cyclotomic resultants from direct counts on
curves over fields of 7 and 31 elements. All matched the extension
recurrence. All 157 prime values above their index were one modulo it.
In 2,384 scaled labels across five Mersenne primes, Lucas witnesses
recovered exactly the 147 FLINT primes. The visualizer's progression
sieve agreed on 32 of these labels, including six prime pixels.

For \(P=127,\ u=-13\), search **2,050,033** in the
[viewer](<../../../../../../Explore Prime Grid.html>).
The upper pixel is \((30672,16320)\). Seed 3 gives \(T=1205204\).
The next label along the progression subtracts 254. The full-size
calculations use bounds on sizes and probabilities only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_reseed.py
~~~
