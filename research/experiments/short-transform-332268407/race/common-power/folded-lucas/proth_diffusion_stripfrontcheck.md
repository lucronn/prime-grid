# Direct checks of six upper-weight cuts

For the [upper-weight formula](proth_diffusion_stripfront.md), direct
digit sums matched the shifted arithmetic labels in all **144**
comparisons for the [twelve raw rows](proth_diffusion_strips.md)
and all **48** for the four-row mask. The tests cover
\(M=512,1024\) and the six cutoffs \(x\ge M/B\) for
\(B=1,2,4,8,16,32\). Two rows occur in both masks, giving 168
distinct row, scale and cutoff combinations. The replay computes
the original weighted series for each row before taking any mask
XOR. [Independent replay](proth_diffusion_stripfrontcheck.py)

The twelve rows use \(a=1,7,9,15\) at \(h=29,21\) and
\(a=3,5,11,13\) at \(h=13\). The four rows use \(a=1,15\) at
\(h=28,29\). All computations of series and parities below are
over the binary field.

## Literal evaluation of the upper tail

Write \(M=2^{m-4}\), \(R=M/B\), \(v=q^4\) and
\[
 \Delta(v)=\sum_{j>0\ {\rm odd}}v^{j^2},\qquad
 \Theta(Q,z)=\sum_{k\in\mathbb Z}Q^{k^2}z^k,\qquad
 X_a(v)=\sum_{k\in\mathbb Z}
    \frac{v^{|32k+a|}}{1+v^{2|32k+a|}}.
\]
Use \(G_a(q)=\Theta(q^4,q^a)\sum_{j>0}q^{j^2}\).
The [full digit transfer](proth_eta_split.md) gives
\[
 \sum_{x\ge0}D_x(\Delta(v^{16}))X_a(v)^{-x}
     =\Theta(v^{16},v^a).
\]
After the [first two digits](proth_diffusion_highdigits.md), the
answer for \(x\ge R\) is the coefficient of \(q^{hM}\) in
\[
 G_a(q)\left(
  1+\frac{1}{\Theta(v^{16},v^a)}
           \sum_{0\le x<R}D_x(\Delta(v^{16}))X_a(v)^{-x}
        \right).                                                  \tag{1}
\]
This permits a literal calculation of each prefix up to \(M\)
and its subtraction from the complete row at all six cutoffs.

The replay builds \(P_x(u)=u^{-x}D_x(\Delta(u))\) from \(P_0=1\).
Appending the lowest digit \(d=x-2z\) gives
\[
 P_x(u)=
 \sum_{\substack{0\le2z\le x\\d=x-2z,\ d\subseteq 2x+1}}
       u^{2z}\big(\Delta(u)/u\big)^d P_z(u^4).
\]
Here \(\subseteq\) means inclusion of set bits. This recurrence
enumerates all legal next weights. Its triangular dependence on
\(z<x\) permits building rows in increasing order.

Only the fourth section
\(E_a(v)=\sum_i [q^{4i}]G_a(q)\,v^{i+4}\) is needed.
The four-place shift clears all poles since \(G_a\) has order at
least \(-13\). The term for weight \(x\) in that shifted section is
\[
 v^{(16-a)x}P_x(v^{16})\,
 \frac{E_a(v)}{\Theta(v^{16},v^a)}\big(v^{-a}X_a(v)\big)^{-x}.
\]
Multiplication by the inverse unit advances the last factor one
weight at a time. The largest requested degree is \(29M/4+4\).
Thus degrees through \(29M/64\) in \(P_x\) suffice at both test
scales. No shifted arithmetic labels enter this calculation.

## From the bounded prefix to a signed height

The [finite-prefix identity](proth_diffusion_sumhigh.md) gives
the prefix part of the multiplier of \(G_a\) in (1) as
\[
 C_a(v)=\big(v^{-a}X_a(v)\big)^{-R}
     \sum_{\substack{n>0\\n\equiv R\bmod 2R}}
     \ \sum_{-n<j\le n}v^{16(n^2-j^2)+a(j-R)} .
\]
Use \(j=n-k\) on the nonnegative part of the inner interval
and \(j=-n-k\) on the negative part. For \(b=|32k+a|\) the
exponent becomes
\[
                 nb-aR-16k^2-ak.
\]
For \(|k|\ge R\) it is at least \(16R^2-aR\) because \(n\ge |k|\).
At the smallest scaled radius \(R=16\), even
\(4(16R^2-15R)-13=15411>29\cdot512\). At \(M=1024\) the
smallest radius is 32 and the same inequality holds. This covers
every scaled comparison and the target for these six choices of B.

For \(|k|<R\), every positive odd multiple of \(R\) occurs.
Since \(R\) is a power of two, the remaining unit also simplifies.
Put
\[
 H_a(t)=\sum_{\substack{b>0\\b\equiv\pm a\bmod32}}
                  \frac{t^{(b-a)/2}}{1+t^b}.
\]
Then \(v^{-a}X_a(v)=H_a(v^2)\). Summing the geometric series and
putting \(t=v^{2R}\) gives, through the requested precision,
\[
 C_a(v)=\sum_{|k|<R}
        \frac{v^{R(b-a)-16k^2-ak}}{(1+t^b)H_a(t)}.
\]
A term at \(t^\ell\) asks for the coefficient of \(G_a(q)\) at
\[
 hM-4R(b-a)-8R\ell+64k^2+4ak
  = R H+\frac{b^2-a^2}{16},
 \qquad H=hB-4(b-a)-8\ell .
\]
Therefore its arithmetic argument is exactly
\[
                   b^2+16RH=b^2+2^{m-\log_2 B}H.                \tag{2}
\]
The coefficient counts positive odd/even two-square representations
modulo two. Indeed the equation in \(G_a\) has coordinates
\(8j+a,4n\) with \(j\in\mathbb Z,\ n>0\). In any representation
of (2) with first coordinate odd, the second is a multiple of
four by reduction modulo eight. The odd coordinate has exactly
one sign congruent to \(a\bmod8\) by reduction modulo sixteen.

The replay inverts \(H_a(t)\) by binary long division, keeps the
odd coefficients of its product with \(1/(1+t^b)\), and XORs the
resulting pairs \((b,H)\) with the original pair \((a,hB)\)
from the leading one in (1).

## The finite boundary and zero heights

At the scaled radii, a negative \(H\) can still give a positive
argument in (2). The largest possible \(\ell\) at a given b is
\[
 \left\lfloor
   \frac{b^2+16R(hB-4(b-a))-1}{128R}
 \right\rfloor .
\]
Its numerator decreases for \(b<32R\), so the first negative
bound ends the scan. The condition \(|k|<R\) ends it at
\(b=32R-a\) if reached earlier. For example, at \(M=512,\ B=32\)
the row \((11,13)\) includes the shifted pair \((53,-8)\).
It contributes one since \(53^2-16\cdot16\cdot8=761=19^2+20^2\).

For the target, \(16R>248^2\). At \(b\le248\) every negative height
gives a negative argument. At \(b=248\) even
\(hB-4(b-a)<0\) for these masks, and the same monotonicity rules
out every larger b. Thus the target needs exactly the cutoff
\(\ell\le\lfloor(hB-4(b-a))/8\rfloor\) before parity filtering.

At **zero height**, the arithmetic argument is \(b^2\) at every
scale. Count positive second coordinates only. For example,
the row \((3,13)\) at \(B=8\) has the term \((29,0)\), which
contributes one by \(29^2=21^2+20^2\). In the twelve-row XOR
at this cutoff the surviving square arguments have
\(b=3,9,23,29\). Their combined parity is one.

## Counts and controls

The target counts below are after XOR of identical shifted pairs
and before any normalization by common squares. Each triple is
the total number of labels, the number with height zero and the
parity of the zero-height terms.

| B | Twelve rows | Four rows |
|---:|---:|---:|
| 1 | 2, 0, 0 | 12, 0, 0 |
| 2 | 8, 0, 0 | 28, 2, 0 |
| 4 | 24, 0, 0 | 56, 2, 0 |
| 8 | 120, 4, 1 | 14, 0, 0 |
| 16 | 404, 12, 0 | 118, 0, 0 |
| 32 | 1,698, 34, 1 | 700, 22, 0 |

The scaled XORs matched direct evaluation at all six cuts.
The last two columns total the individual row answers that
would change on discarding negative or zero heights, respectively.
The replay also prints the count of negative-height labels
before combining different rows.

| M | Rows | XORs in increasing B | Changed without negatives | Changed without zeros |
|---:|---:|:---|---:|---:|
| 512 | 12 | 1, 1, 1, 0, 0, 1 | 9 | 8 |
| 1,024 | 12 | 1, 0, 1, 0, 1, 0 | 7 | 8 |
| 512 | 4 | 0, 0, 1, 1, 0, 0 | 3 | 2 |
| 1,024 | 4 | 0, 1, 1, 0, 0, 0 | 5 | 2 |

The low-priority single-thread replay used 0.392 internal CPU
seconds, 0.51 elapsed seconds and 32,047,104 bytes peak resident
size. It calculates the target label sets and evaluates the
arithmetic arguments at the two scaled sizes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_stripfrontcheck.py
~~~
