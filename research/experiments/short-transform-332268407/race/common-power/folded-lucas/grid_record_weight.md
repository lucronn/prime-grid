# Changing the power in the signed divisor test

Let \(P=2^p-1\) be a known Mersenne prime, \(p\ge5\), and
\(N=1+BP^2\), \(0<B<P/16\) even. Write
\[
                   S_m(N;\chi)=\sum_{d\mid N}\chi(d)d^m.
\]
At the record \(p=136279841\), a single composite can pass trial
division through \(2^{20}\) **and** give the same zero as a prime
for every power whose image size has odd part at most 2,347 under
both grid signs. A second construction works through 41 million for
odd parts through 191. There are exact tests with larger images and a
weight-one formulation. Efficient evaluation at prize size remains
open. [Base criterion](grid_record_character.md) ·
[Independent replay](grid_record_weight.py)

## Sharing a factor with \(P-1\)

Take an even \(m>0\) such that \(\gcd(m,P-1)\mid2p\), in particular
\(m=2p\). Let \(\lambda(d)=(-1)^{\Omega(d)}\), counting prime factors
with multiplicity. Then
\[
        N\text{ prime}\quad\Longleftrightarrow\quad
                        S_m(N;\lambda)=0\bmod P.
\]
At a prime the sum is \(1-N^m\). At a composite, suppose a local
geometric factor at \(q^e\parallel N\) vanishes. Its base
\(-q^m\) is a nonsquare modulo \(P\) since \(P=3\bmod4\).
Consequently its order is even and divides \(e+1\), making \(e\)
odd. Thus \(q^{m(e+1)}=1\bmod P\).

As \(P-1\) has only one factor of two,
\(\gcd(2m,P-1)=\gcd(m,P-1)\). It follows that
\(q^{(e+1)/2}\) has order dividing \(2p\). The \(2p\) distinct
residues \(\pm2^i\), \(0\le i<p\), exhaust this subgroup. The
[signed divisor exclusion](grid_record_divisors.md) forbids every
one of them for the proper divisor \(q^{(e+1)/2}\).

For squarefree \(N\) the same proof works with either original
sign \(\chi_3\) or \(\chi_{12}\) when \(\chi(N)=-1\), since then
all \(e=1\). More generally, for these signs a composite false
zero needs an even \(e\ge2\). The order of the class of \(q\) in
\(\mathbf F_P^\times/\{\pm2^i\}\) then divides \(e+1\), and no
positive power up to \(e\) can be in the subgroup by the same
exclusion. Here \(q^e=N\) is impossible because \(\chi(N)=-1\).
Thus \(e+1\) must divide \((P-1)/(2p)\).

## Two weight-one versions on the linear grid

Take \(N=17\bmod24\) as on the [linear grid](grid_record_linear.md).
For an odd primitive Dirichlet character \(\psi\), the positive
coefficient at \(n\) of the weight-one Eisenstein series
\(E_{1,\psi}\) is \(\sum_{d\mid n}\psi(d)\).

* Let \(\omega\) be the Teichmüller character modulo \(P\) with
  reduction \(a\mapsto a\bmod P\) at the chosen prime above \(P\).
  The odd characters \(\chi_{12}\omega\) and \(\chi_3\omega^2\)
  give the exact \(S_1\) and \(S_2\) tests on reduction. The
  levels are \(12P\) and \(3P\). The reduced coefficients use
  only the original small sign and a first or second power.
* Take a character of full order \(P-1\) modulo \(P\). It is odd.
  At any prime above two its reduction has kernel \(\{1,-1\}\)
  because the odd-order roots of unity remain distinct on reduction.
  Its values lie in \(\mathbf F_{2^{p-1}}\), since
  \((P-1)/2=2^{p-1}-1\). The coefficient at a prime \(N\) is zero
  in this field. A composite zero would give
  \(q^{e+1}=\pm1\bmod P\) for some \(q^e\parallel N\). The
  [local argument](grid_record_character.md#excluding-zeros-at-a-composite)
  already excludes this. Indeed odd \(e\) gives \(q^{e+1}=1\)
  because minus one is a nonsquare, and even \(e\) allows changing
  the sign of \(q\) before applying the argument.

The weight drop comes with a conductor containing \(P\). The
[weight-two form](grid_record_eta.md) uses level 12.

## A simultaneous obstruction for small images

Now fix the record prime. Write \(d\) for the odd part of
\((P-1)/\gcd(m,P-1)\), the size of the power map's image after
removing its possible factor of two. For any prime \(q=5\bmod12\)
which is a square modulo \(P\), both grid signs at \(q\) equal
\(-1\), and \(q^m\) has order dividing \(d\). Thus
\[
                    \sum_{i=0}^{2d-1}(-q^m)^i=0\bmod P.
\]
Indeed \((-q^m)^{2d}=1\) and \(-q^m\ne1\). Forcing
\(q^{2d-1}\parallel N\) makes both signed sums zero. This also
applies to the Liouville sign at these same small images.

In the original progression \(B=(3j+2)2^{59633129}\), the labels
\(j=5,150,1809525\) respectively have exact valuations \(1,5,9\)
at five. These are examples for \(d=1,3,5\), removed by the
original trial screen.

For screened examples allow \(B\) to vary over the entire interval
\([2^s,2^{s+1})\), \(s=59633129\). In particular \(B<P^{0.44}\),
and the size lower bound for \(N\) exceeds 100 million digits.
For a given screen limit \(Z\), impose \(B=4\bmod6\) and
\(B=0\bmod \ell\) for all primes \(5\le\ell\le Z\). This fixes
one residue modulo \(Z\#\). It gives \(N=17\bmod24\) and makes
\(N\) coprime to every prime through \(Z\).

For every odd \(d\le D\) choose a distinct suitable prime
\(q_d>Z\) and impose
\[
         1+BP^2=q_d^{2d-1}\bmod q_d^{2d}.
\]
The replay chooses primes in increasing order, using
\((q_d/P)=(P/q_d)\) since \(q_d=1\bmod4\).
The combined modulus has bit length bounded by
\[
               \operatorname{bits}(Z\#)+2b((D+1)/2)^2
\]
when all \(q_d<2^b\). The Chinese remainder theorem places a
solution in the stated interval whenever this bound is below \(s\).

| \(Z\) | \(D\) | Chosen primes | First | Last | \(b\) | Bit bound |
|---:|---:|---:|---:|---:|---:|---:|
| 1,048,576 | 2,347 | 1,174 | 1,048,589 | 1,178,273 | 21 | 59,398,520 |
| 41,000,000 | 191 | 96 | 41,000,021 | 41,015,717 | 26 | 59,622,550 |

As the image size divides \(P-1=2\bmod4\), this simultaneously
covers all image sizes through \(D\) and all even sizes through \(2D\).

For a single specified \(d\), one auxiliary prime suffices. The
same bounds handle \(d\le1380000\) and \(d\le9400\) for the two
screens, respectively. No decision based only on the vector of
these simultaneous residues can separate this composite from a
prime giving the same vector. The construction uses a wider interval
of multipliers than the fixed linear grid.

## Checks

The replay compared direct signed divisor sums at \(m=2p\) against
FLINT on 2,058 scaled labels, including 117 primes. It also compared
226 squarefree sign tests. For each screen it verified every
auxiliary prime and the combined bit bound, then constructed an
actual full-size multiplier for \(d=1,3,5\) and checked all three
forced valuations by a separate expansion of \(P^2\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_weight.py
~~~
