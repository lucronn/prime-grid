# A uniform joint sieve for five or seven cube vertices

## Result for the integer-shift law

Use the [dyadic progression and interval](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
before replacing the shifts by the rounded sampler. The anchor
\(a\) is uniform on the integers in \([0,K)\). Independently the
24 shifts \(\Delta_j\) are uniform on the integers in \([0,Y)\).
Here
\[
 2^{166096852}\le Y\le K=2^{166096853},\quad X=2^{332192808},
 \qquad N_e=A_0+m(a+e\cdot\Delta),\qquad
 p=\frac{m}{\varphi(m)\log X}>2^{-25}.
\]
The prime divisors of \(m\) are exactly the primes through 1129.
All physical labels exceed \(3X/4\). Natural logarithms are used.
For any fixed set of **distinct binary tags**, the following
bounds hold unconditionally, including affinely dependent sets.

| Number of tags | Probability all their labels are prime below |
| ---: | ---: |
| 5 | \(12500\,p^5\) |
| 7 | \(4000000\,p^7\) |

Distinct tags can give equal integers on the uniform draw. These
cases are included. The estimates apply inside the [cube
moment calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md).
Transfer the final event to the rounded grid separately.

## One interval and its complete error count

Set \(Z=2^{83047000}\) and consider forms
\(A_0+m(v+b_i)\), \(1\le i\le k\le5\), on an arbitrary interval
of \(L\ge Y\) consecutive integers \(v\). Say a value survives if
none of the forms is divisible by a prime \(\ell\le Z\) outside
the wheel. For the moment the integer offsets \(b_i\) are distinct.
Put
\[
 C=\frac{m}{\varphi(m)},\quad
 R(D)=\prod_{\substack{\ell\mid |D|\\\ell>1129\ {\rm prime}}}
           (1-1/\ell)^{-1}\quad(D\ne0).
\]
The proportion surviving is at most
\[
 k!\left(\frac{C}{\log Z}\right)^k
       \prod_{i<j}R(b_i-b_j)+\varepsilon,\qquad
 \varepsilon=Z^2(1+\log Z)^8/Y<2^{-2600}.                    \tag{1}
\]
This estimate is uniform in both endpoints.

For each prime \(\ell>1129\) let \(\nu_\ell\) be the number of
distinct residues of the \(b_i\) modulo \(\ell\). There are
exactly \(\nu_\ell\) forbidden classes of \(v\), since \(m\) is a
unit there. Use squarefree indices prime to \(m\) and extend
\[
  \nu(\ell)=\nu_\ell,\qquad g(\ell)=\nu_\ell/\ell,\qquad
  h(\ell)=g(\ell)/(1-g(\ell))
\]
multiplicatively. Put \(G=\sum_{d\le Z}h(d)\) on these indices.
For each \(v\) square the sum of \(\lambda_d\) over \(d\le Z\)
dividing the product of all the forms, with \(\lambda_1=1\).
This is one on every survivor and nonnegative elsewhere.
CRT gives exactly \(\nu([d,e])\) classes for a term indexed by
\((d,e)\), where brackets denote the lcm. Each class has count
within one of \(L/[d,e]\).

The main quadratic form diagonalizes as
\[
 \sum_{d,e\le Z}\lambda_d\lambda_e g([d,e])
 =\sum_{r\le Z}\frac1{h(r)}
        \left(\sum_{\substack{d\le Z\\r\mid d}}\lambda_d g(d)\right)^2,
\]
by \(1/g(u)=\sum_{r\mid u}1/h(r)\). Prescribe the inner sum as
\(\mu(r)h(r)/G\). Inversion gives
\[
 \lambda_d=\frac{\mu(d)}G
          \prod_{\ell\mid d}(1+h(\ell))
             \sum_{\substack{w\le Z/d\\(w,d)=1}}h(w).
\]
Then \(\lambda_1=1\), the main term is \(1/G\), and
\(|\lambda_d|\le1\), since every product of such a \(w\) with a
divisor of \(d\) occurs in \(G\).

There are at most \(Z^2\) ordered terms. More precisely, a squarefree
lcm \(u\) has one term for each ordered factorization
\(u=\alpha\beta\gamma\) with \(\alpha\gamma,\beta\gamma\le Z\),
where \(\gamma=(d,e)\). Including all residue classes, the error is
at most
\[
 \frac1L\sum_{d,e\le Z}\nu([d,e])
 \le\frac1L\left(\sum_{d\le Z} k^{\omega(d)}\right)^2
 \le\frac{Z^2}{L}(1+\log Z)^{2k-2}.
\]
For the last step, allocate prime powers among \(k\) factors
and bound the count of ordered \(k\)-tuples of product at most
\(Z\) by summing the final factor trivially and the other \(k-1\)
harmonically. Here \(1+\log Z<2^{26}\) and
\(2\log_2 Z+8\cdot26-166096852=-2644\).

## Lower bound for the sieve denominator

The sum of \(1/(n_1\cdots n_k)\) over positive integer tuples
with \(n_1\cdots n_k\le Z\) is at least \((\log Z)^k/k!\).
Integrate \(dx_1\cdots dx_k/(x_1\cdots x_k)\) over \(x_i\ge1\),
\(\prod x_i\le Z\), and take integer parts. Each unit box costs
at most the corresponding tuple weight. Group the tuples by
the radical outside the wheel. Dropping the higher-power cutoffs
and allowing all powers of wheel primes gives
\[
   \frac{(\log Z)^k}{k!}
   \le C^k\sum_{d\le Z}\prod_{\ell\mid d} w_\ell,\qquad
                 w_\ell=(1-1/\ell)^{-k}-1 .
\]
When \(\nu_\ell=k\), Bernoulli's inequality gives
\(w_\ell\le h(\ell)\). In general replacing \(w_\ell\) by
\(h(\ell)\) costs at most the larger of one and
\[
 \frac{1+w_\ell}{1+h(\ell)}
     =(1-\nu_\ell/\ell)(1-1/\ell)^{-k}
     \le(1-1/\ell)^{-(k-\nu_\ell)}.
\]
This comparison holds **inside the truncation**. For each fixed
product of the other primes, including \(\ell\) is either allowed,
giving the displayed ratio, or forbidden, giving ratio one.
Each residue class of size \(r\) among the forms contributes
\(r-1\le\binom r2\) to \(k-\nu_\ell\). Hence the total loss is
at most \(\prod_{i<j}R(b_i-b_j)\). This proves (1).

## Split on a coordinate

Let \(r=5\) or 7 be the number of tags. First suppose some
coordinate splits them into groups of sizes \(u,v\ge2\),
\(u+v=r\). Freeze all shifts except this coordinate, called \(x\).
Within each group write the remaining offsets as \(b_i\). The two
sets of arguments are \(a+b_i\) and \(a+x+b_i\) respectively.
At each fixed anchor, (1) bounds survival in the second group on
the interval \([a,a+Y)\). This bound is independent of the anchor.
Apply (1) to the first group over \([0,K)\). This gives the product
of the two bounds without enlarging either interval. Capping the
two proportions at one before multiplication costs at most
\(2\varepsilon\) beyond the product of the main terms.

There are \(h=\binom u2+\binom v2\le11\) within-group differences
\(D\). Each involves a remaining independent shift with coefficient
\(1\) or \(-1\), since the two tags differ outside the split
coordinate. Thus \(\Pr(D=0)\le1/Y\) and
\(\Pr(d\mid D)\le1/d+1/Y\) for every positive \(d\).
Charge any exact coincidence by \(h/Y\) and define \(R(0)=0\)
for averaging the main terms on the remaining draws.

For any such difference, on squarefree indices outside the wheel
use multiplicative weights
\[
       f(\ell)=(1-1/\ell)^{-h}-1\le h/(\ell-h)\le12/\ell.
\]
Expand \(R(D)^h\) over divisors when \(D\ne0\). Since
\(|D|<24Y\),
\[
 \begin{aligned}
 \mathbb E R(D)^h
  &\le\sum_{d\le24Y} f(d)(1/d+1/Y)\\
  &\le\prod_{\ell>1129}(1+12/\ell^2)
     +\sqrt{24/Y}\prod_{\ell>1129}(1+12/\ell^{3/2})\\
  &\le\exp(12/1129)+\sqrt{24/Y}\exp(24/\sqrt{1129})
     <1.012 .
 \end{aligned}
\]
The products run over primes. The last bounds follow by summing
over all integers above 1129 and comparing with integrals.
Hölder bounds the mean of the product of the \(h\) factors by
the same 1.012, even if several differences coincide identically.

Consequently the joint probability is at most
\[
   1.012\,u!v!\left(\frac{\log X}{\log Z}\right)^r p^r
                              +2\varepsilon+11/Y .             \tag{2}
\]
Here \(u!v!\le12\) for five tags and \(\le240\) for seven.
The ratio \(\log X/\log Z<4.0001\). The main coefficients
in (2) are below 12,450 and 3,981,000, respectively. The
remaining error is less than \(p^7\).

## When every nonconstant coordinate isolates one tag

Take the majority bit in each coordinate. At most one tag can
equal that entire majority word. Choose \(r-1\) different tags
each differing from it somewhere, and for each choose one such
coordinate. These coordinates are distinct, since each has a
single minority tag. Freeze all other shifts. For the chosen
shifts \(x_j\) with majority bits \(c_j\), change the anchor to
\[
                        z=a+\sum_j c_j x_j .
\]
This integer change is injective with the \(x_j\) retained.
The unchosen tag has argument \(z+b_0\). Each chosen tag has
argument \(z+b_j+(1-2c_j)x_j\). Enlarge the transformed domain
to the box \(0\le z<K+(r-1)Y,\ 0\le x_j<Y\), costing a volume
factor at most \(r\). Count survivors on this enlarged box. Every
original prime label is above \(Z\), so a successful original
point is included regardless of the label sizes at added points.
At each fixed \(z\), the \(r-1\) shifted arguments vary on
independent consecutive intervals of length \(Y\), in either
orientation. Apply (1) with \(k=1\) to each and to the unchosen
tag over the enlarged anchor interval. The joint probability
is at most \(r(4.0001p+\varepsilon)^r\), below both stated bounds
at their respective sizes.

The calculation is a finite upper bound. It requires no prime
labels, search run or assumption about the distribution of the
rounded shifts after transfer.
