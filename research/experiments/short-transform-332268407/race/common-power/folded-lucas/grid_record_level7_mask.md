# Combining odd levels on the two level-seven rows

Even with **all but the last requested binary digit** of the trace,
no XOR of pointwise filters at auxiliary odd levels through **4,096**
isolates either initial group. This holds for both large degrees in
the [exact-order calculation](grid_record_level7_order.md). The
filters can use arbitrary extension powers and the precise ideal
order. The second family also gets its large odd modulus for free.

The result concerns building a selector from residue data and
combining the resulting parities. It leaves open identities specific
to the actual divisor-pair weights. [Replay](grid_record_level7_mask.py)

## The selectors and the available probes

Write \(q=2^D\). Fix one of \(z=\pm(q+1)\bmod7\) and one nonzero
residue of \(z\bmod3\). Use the signed Hasse interval
\(|z|<2\sqrt q\), with \(z=1\bmod4\). Each initial selector
with \(c=1,3\) is the single class
\[
 z=1+2^r(cB-C)\pmod{2^{r+2} B}.
\]

| Family | \(D\) | \(r\) | Free odd base \(B\) | \(C\) |
|---|---:|---:|---:|---:|
| [Translated](grid_translate_family.md) | 332192839 | 166096393 | 1 | 0 |
| [Mixed](grid_record_mixed.md) | 332192849 | 124572292 | \(2^{41524106}+1\) | \(2^{27}\) |

At precision \(s\), allow every binary-valued function of
\(z\bmod 21B\,2^s m\) at every odd auxiliary level \(m\le2^K\).
Allow any XOR of these functions. One function may use many
operations at its modulus, including rational transformations with
invertible denominators, and arbitrary extension traces computed by
\[
 V_0=2,\quad V_1=z,\quad V_{k+1}=zV_k-qV_{k-1}.
\]
These operations depend only on the input residue, regardless of
extension degree. A joint test involving several moduli fits when
their least common multiple fits the allowed modulus.

The following values of \(K\) are **insufficient**, with exact
order available. The last column is a second bound for recovering
individual candidate bits in an arbitrary binary-weight model.

| Family | \(s\) | \(K\), initial selector | \(K\), individual sites |
|---|---:|---:|---:|
| Translated | 15099676 | 75498371 | 75498360 |
| Mixed | 29446 | 62271435 | 62271424 |
| Translated | 166096394 | 12 | |
| Mixed | 124572293 | 12 | |

These bounds apply also to smaller input precisions. For the
[original rows](grid_record_level7.md) at precision five, using
only residue filters gives \(K=83048206\) and \(62286156\)
respectively.

## A progression on which the exact order is constant

Fix the target's residue modulo \(2^s B\). Its dyadic part is
\(1\bmod2^s\) for \(s\le r\) and \(1+2^r\bmod 2^{r+1}\)
for \(s=r+1\). With the fixed residues modulo three and seven this gives
one progression \(z=a+21B\,2^s t\). Both choices of \(B\) are
coprime to 21. Take \(s<r+2\), so the target on this progression
is one residue modulo \(L=2^\ell,\ \ell=r+2-s\), in the variable \(t\).

The largest proper divisors \(d_*\) of the two degrees are
30199349 and 58889. For \(s\ge(d_*+3)/2\), every trace in the
progression has order exactly \(D\). To prove this, write
\(4q-z^2=f^2 n\) with \(n\) squarefree. We have \(n=7\bmod24\),
even when \(n\) is composite. In \(\mathbb Q(\sqrt{-n})\) the
element \((z+f\sqrt{-n})/2\) generates the \(D\)-th power of a
prime over two. Its odd trace excludes divisibility by both primes,
and the only units are the two signs.

If the ideal class had smaller order \(d\mid D\), the trace would
be \(V_{D/d}(x,2^d)\) for an odd integer \(|x|<2\sqrt{2^d}\)
by the [descent argument](grid_sphere_order.md). The sign is
absorbed into \(x\) since \(D/d\) is odd. Modulo seven the eigenvalues
belong to \(\mathbb F_{49}^\times\), where powering by \(D/d\)
is a permutation. Therefore \(x=\pm(2^d+1)\bmod7\), excluding
\(x=\pm1\). This already handles \(d=1\). For \(d\ge3\),
\[
 1\equiv x^{D/d}\pmod{2^{\min(s,r,d)}} .
\]
Odd powering is invertible, and \(2^{\min(s,r,d)}>2\sqrt{2^d}+1\),
forcing \(x=1\), a contradiction. This is why eliminating every
lower order cannot separate any two positions in the progression.

## A finite parity witness

Put \(U=0\) in the translated case and \(U=41524106\) in the mixed
case. The progression contains at least \(2^H\) consecutive indices,
where
\[
 H=(D-1)/2-s-2-U=\ell+22.
\]
Indeed the width in index units is
\(2^H(\sqrt{512}/21)(2^U/B)>2^H\).
Each allowed function now has period dividing \(m\) in \(t\).
With \(M=2^K\), form the binary polynomial
\[
 P(X)=(1+X)\prod_{\substack{3\le m<M\\m\ {\rm odd}}}
          (1+X+\cdots+X^{m-1}).
\]
It is divisible by \(1+X^m\) for every allowed \(m\), including
one. Thus for any allowed filter \(g\) and any window start \(a_0\),
\(\sum_j [X^j]P\,g(a_0+j)=0\bmod2\).
Its degree is \(1+(M/2)(M/2-1)<2^{2K-2}\) for \(K\ge2\).
The root at one is simple, since each geometric sum has odd length.

In particular \(P\) remains nonzero modulo
\(1+X^L=(1+X)^L\). Some residue modulo \(L\) carries an odd sum
of coefficients. Align it with the target residue by shifting
the window start through at most \(L\) choices. For
\(K=\lfloor(H+1)/2\rfloor\) the interval has room since
\(\deg P+L\le2^H\). This window gives one on the target and zero
for every allowed filter. At \(s=r+1\), \(H=23\) and \(K=12\).

For \(K=\lfloor(\ell+1)/2\rfloor\) in the individual-site rows,
\(\deg P<L/2\). Sites from either initial group together are spaced
by \(L/2\). Place a window starting or ending at any given site,
whichever fits the interval. Both endpoint coefficients are one,
so this changes just that site's bit among all candidate sites.
XORs of the windows can therefore change the candidate bits arbitrarily
while preserving every allowed parity query, including adaptively
chosen ones. This is a statement about unknown binary weights on
the progression. Each target site's companion changes fall outside
both initial groups. The construction gives no reason those changes
would preserve the arithmetic divisor-pair law.

## Checks

The replay constructs the polynomial explicitly at four smaller
settings with degrees 35, 49, 49 and 65 and free odd bases 1, 1, 65
and 257. It also runs the last-bit case at degrees 49 and 65.
It checks every odd period up to each cutoff, the nonzero
fold at the target, and a witness window for each choice of row,
residue modulo three and initial group. It checks lower traces
directly. The saved mask confirms that all eight combinations are
populated in the translated case, covering 5,230,653 survivors.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_level7_mask.py
~~~
