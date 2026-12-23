# How many prefixes can a real and congruence test discard?

## Protocol · 2026-12-19

At the [affine lift](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
put \(m=2^l\) and keep a target \(x=1\bmod4,\ y\)
even, with both coordinates fixed through \(m^2\).
Test **every** valid low tuple, including those unrelated
to a final hit. Predict that for each fixed target
nearly every prefix survives below \(l=K/3\).
Use the actual four-coordinate norm forms. Seek an
explicit duality between the homogeneous lattice and
its Euclidean dual to bound the covering radius. Count
all short directions for a fixed target including
imprimitive ones. Require a simultaneous statement over
all affine extensions, odd restrictions and real
subregions allowed by the resulting error.

At \(l=K/3-128\), test real windows of relative radius
\(2^{-96}\) and every available odd class through 65,536.
Also try imposing an entire small-prime sieve at once
at a lower precision. Compare with the \(10^{15}\)
operations/second annual upper. Require a quantitative
count on the full positive annulus including the condition
at three. Analyze which extra bits can be imposed without
changing the homogeneous lattice. Make no inference about
a full-address parity formula from a bound on literal
branch visits.

Compare the linear lift and the exact integer shell
at every address in two disjoint miniature ranges.
Check the dual equality, a covering witness, the
primitive incidences and the difference between
relaxed and terminal hits. Test every admissible
target at small powers of two and larger deterministic
cases. Reject any identity on a single mismatch.
Use only bounded integer or rational checks on one
low-priority core.

## Outcome

For **each** fixed admissible target, more than
\(1-2^{-116}\) of its low tuples pass the following
tests simultaneously at \(l=K/3-128\).

* Both norm coordinates agree through the low \(2l\)
  bits. All higher extensions to this precision from
  the same first \(l\) bits are allowed.
* The top 64-bit cells of **both** real coordinates
  agree, or one can impose a tolerance of \(2^{-96}T\)
  about each requested value instead. The signed target
  has \(T/4\le y<T,\ x^2<2y^2\).
* One can specify any four residues modulo any odd
  integer through 65,536. With \(l=K/3-131072\), choose
  one residue vector modulo the **whole** odd primorial
  through 65,536 instead.

For each of those choices the assertion is that some
point exists. Different choices can use different points.
The same good-prefix set works for all of them.
This is much stronger than typical collisions among
prefixes which already contain an exact hit. Even
an empty terminal query can have this many live prefixes.

## Euclidean dual and covering

Use \(F=\mathbb Q(\sqrt2)\), \(m=2^l\) and the
[relative norm lift](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
Take any \(x=1\bmod4\) and even \(y\). Their relative
norm target has \(3m^2/2\) low solutions \(r\bmod m\).
For each such \(r\), lifting through \(m^2\) specifies
a coset of \(m\Lambda_r\) in the original coordinates.
Here \(\Lambda_r\) has index \(m^2\), and modulo \(m\)
is generated over \(\mathcal O_F/m\) by
\(v=r\sqrt{-3}\). Put
\[
              J(a,b,c,f)=(-b,a,-f,c).
\]
In the basis \(1,\omega,\epsilon,\epsilon\omega\)
multiplication by \(\epsilon\) is symmetric with
block matrix \(\left(\begin{smallmatrix}0&I\\I&2I\end{smallmatrix}\right)\).
It commutes with \(J\). Therefore \(v,\epsilon v\)
are mutually orthogonal for the alternating pairing
\(\langle Ju,w\rangle\), so that
\[
             \Lambda_r^*=(J/m)\Lambda_r .                   \tag{1}
\]
Inclusion follows from the pairing, equality from the
two covolumes. This uses the ordinary Euclidean dot
product in the stated integral basis.

Let \(\lambda\) be the shortest nonzero Euclidean
length in \(\Lambda_r\). For a reduced basis with
successive orthogonal lengths \(s_{i+1}^2\ge s_i^2/2\),
the vector in the last orthogonal direction of length
\(1/s_4\) pairing to one with the last basis vector
lies in the dual. Thus \(s_4\le m/\lambda\) by (1).
Rounding along the four orthogonal directions gives
covering radius at most
\[
        \tfrac12\sqrt{\textstyle\sum_i s_i^2}
                 \le(\sqrt{15}/2)m/\lambda<2m/\lambda .
\]
By CRT, imposing a given residue vector modulo odd
\(a\) leaves a translate of \(am\Lambda_r\), since
the original index is a power of two. The height norm
\(\sqrt{y(\gamma)}\) is at most \(\sqrt{3/2}\) times
the Euclidean norm. Every point of real four-space is
therefore within height-norm distance
\[
                 \Delta\sqrt T,\quad
                 \Delta=3a m^2/(\lambda\sqrt T)              \tag{2}
\]
of a permitted point. This works for every coset.

## Short directions on one fixed target

A vector \(u\ne0\) with coordinates bounded by \(B\)
has some minimum ordinary two-adic valuation \(j\).
Set \(t=l-j-1\) and require \(t\ge3\).
Remove the factors of \(\sqrt2\) from \(u\) to get
the unit \(u'\) as in the [trace argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
If \(u\in\Lambda_r\), necessarily
\(r=u'\sqrt{-3}z\bmod2^t,\ z\in\mathcal O_F/2^t\).
The **relative** norm target now fixes \(z^2\).
There are at most eight roots, since the ratio of
two roots is a real square root of one. Each class
lifts through \(m\) in \(4^{l-t}\) ways at the fixed
target by the two independent gradients. Of the
\(3m^2/2\) tuples the fraction is at most
\((64/3)2^{2j}/m^2\). There are at most
\(81B^4\,2^{-4j}\) vectors for this \(j\).
Summing the geometric series,
\[
       \Pr_r(\lambda\le B)<2^{12}B^4/m^2.                  \tag{3}
\]
Choose \(B=2^{l/2-32}\) at the two even precisions.
The right side is \(2^{-116}\). This is a finite
fraction of the fixed fiber. It uses neither a
distribution on the terminal hits nor a hypothesis
on primes.

For \(K=166490646,\ T=2^K\) the first choice gives
\(l=55496754,\ \Delta<2^{-142}\) for \(a<2^{16}\).
For the second \(l=55365810\), use \(a<2^{131072}\)
and get \(\Delta<2^{-65502}\). To bound the product
of primes through \(2^{16}\), multiply the central
binomial bounds for each dyadic interval
\((2^{j-1},2^j]\). At odd primes above three a unit
target always has a local relative norm solution by
the finite-field norm or the split product. At three
the residue norm is a square in \(\mathbb F_9\) and
the specified \(\epsilon(x+y\sqrt2)\) is such a square
when both \(x,y\) are units modulo three, since its
norm down to \(\mathbb F_3\) is one. The odd primorial
claim thus applies to conventional surviving slots.

## Real restrictions and counts

The map from real four-space onto the positive cone
\(y>0,\ |x|<\sqrt2 y\) is onto by taking positive
square roots at the two real embeddings of
\(\epsilon(x+y\sqrt2)\). The norm of the symmetric
form \(x\) in the \(y\)-metric is at most \(\sqrt2\),
since \(|x|\le\sqrt2 y\) everywhere. A displacement in
(2) from a point of height at most \(T\) changes either
coordinate by less than \(5\Delta T\).
For the two tolerances move the target center into the
annulus by a margin \(2^{-100}T\) if needed, rescaling
\(x\) proportionally. Then apply (2).

For exact leading cells of length \(d_0=2^{-64}T\),
let \(Y\) be the top of the requested \(y\)-cell and
\(X_0\) the minimum absolute value on the closed
\(x\)-cell. Since \(Y,X_0\) are multiples of \(d_0\)
and the cell meets the open cone,
\[
     \sqrt2 Y-X_0\ge d_0^2/(2\sqrt2 T)>2^{-130}T .
\]
Move inward by \(2^{-134}T\) on each axis at this
corner, preserving the sign of the cell. The resulting
point is still in the cone and (2) keeps its nearest
lift inside both cells. The same argument works for
signed cells adjacent to zero.

On the full annulus, each coset for a single odd
residue has covolume \(a^4m^6\). Tile by nearest-point
cells in the height metric and expand the two radii
by (2) in either direction. The fourth-power volume
comparison gives relative error at most \(32\Delta\)
here. At three take all 72 allowable residue vectors.
Thus at the first precision the relaxed tuple count
per good prefix, before canceling orientations, is
\[
     \frac{5\pi^2 T^2}{9m^6}(1+\rho)
          =\frac{5\pi^2}{9}2^{768}(1+\rho),\qquad
                    |\rho|<2^{-151}.
\]
This statement concerns the integer count, without
control of its parity.

An extension of \(b\le l\) more bits in **both**
norm coordinates can be imposed by taking a low
tuple at \(l+b\) extending \(r\) and solving through
\(2l+b\) bits. The homogeneous condition on its higher
coefficients is still \(\Lambda_r\bmod m\), because
the gradients only use \(r\bmod m\). The coset scale
in (2) grows by \(2^b\). All \(4^b\) compatible
descendants have this property. The extra bits can
also be unequal by completing the shorter target
arbitrarily. A different way to handle the joint
carry is the [square chart](quadratic_line_radius_strip_singular_grid_cmspinoddeissquareblock.md).

## Work comparison

At the first precision, even giving away the 48-fold
[orbit reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
leaves over \(2^{110993502}\) live groups. At the
second there are over \(2^{110731614}\). Literal
enumeration exceeds \(2^{75}\) visits, the annual
allowance even at \(10^{15}\) visits per second.

There is a large gap even to a deterministic **upper**
on exact terminal hits. For one selected \(N<2T^2\),
the [ideal formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
bounds the number of tuples by six times the number
of ideal divisors. For each prime ideal of norm
\(P\ge2^{20}\) and exponent \(e\), use
\(e+1\le P^{e/20}\). Below this pay an extra factor
at most 16, since \((e+1)2^{-e/20}<16\).
At \(P\ge2^{12}\) an extra factor two suffices by
the ratio of consecutive terms from \(e=1\) onwards.
There are at most two ideals over each odd prime.
Even counting all odd integers below \(2^{20}\)
and paying the small-prime premium again below
\(2^{12}\), the total across fewer than \(4q\) slots
is below
\[
                2^{(2K+1)/20+2(4\cdot2^{12}+2^{19})+30}
                      <2^{18000000}.
\]
The actual mean is much smaller. Only a method that
relies on separate visits to the surviving groups is
priced by this comparison.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscover.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiscover.py)
computed all 12, 48 and 192 different kernels across
2, 8 and 32 targets at moduli 4, 8 and 16. Their squared
shortest lengths ranged from two up to 3, 8 and 19.
They checked all alternating pairings, dual length
bounds, actual nearest witnesses and 48 more arbitrary
extensions with odd classes at 8, 16, 24 and 64 bits
(seed 32017). The timing wrapper preserves CPU and RSS.

| \(K,d,l\), all \(s=2\) | Starts | All prefixes | Relaxed | Exact occupied | Exact tuples | Odd roots |
|---|---:|---:|---:|---:|---:|---:|
| 6,4,2 | 16 | 384 | 360 | 336 | 1,008 | 4 |
| 7,4,2 | 64 | 1,536 | 1,536 | 1,416 | 4,068 | 35 |
| 8,6,2 | 64 | 1,536 | 1,536 | 1,392 | 4,056 | 36 |
| 8,6,3 | 64 | 6,144 | 4,248 | 2,928 | 4,056 | 36 |
| 9,6,2 | 256 | 6,144 | 6,144 | 5,328 | 16,968 | 126 |
| 9,6,3 | 256 | 24,576 | 24,384 | 11,736 | 16,968 | 126 |

The exact tuple counts matched twelve times the
independent shifted product on every start. Eight
starts at width nine had no terminal hits. The
relaxed column uses just the annulus, selector at
three and agreement modulo \(m^2\). Timed **.53 M4 CPU
seconds**, .55 wall, peak RSS 42,041,344 bytes. No
production powers, accelerator or cloud.
