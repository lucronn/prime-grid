# All four heights from differences of squares

Let \(h=83\,048\,201,\ N=2^h\), with \(N\) local to this note.
Use positive integers throughout. Write \(\chi(x)\) for the
indicator of \(x>0,\ x\equiv\pm1\bmod32\). Define
\[
 \begin{split}
 \mathcal P&=\{(1,1),(1,3),(1,5),(1,7),(3,1),(5,1),(7,1)\},\\
 M&=\bigoplus_{\substack{i^2+mv=N^2\\v\ {\rm odd}}}
             \ \bigoplus_{(u,w)\in\mathcal P}\chi(uv-4wm),\\
 J&=\bigoplus_{\substack{j^2+Av=16N^2\\j,A,v\ {\rm odd}}}
                [v>5A,\ v-5A\equiv\pm2\bmod64].
 \end{split}
\]
The [unshifted coordinate below \(28N\) in the original notation](proth_diffusion_borrowtheta.md)
is exactly \(\boxed{M\oplus J}\). This allows all four heights
to share one set of roots of unity per odd denominator. Both
remaining products are differences of squares. A direct shared
scan was slower than the earlier indexed calculation in all
three timing tests. [Proof checks and benchmark](proth_diffusion_fareywedges.py)

## Extending the square row sum to signed coordinates

Use the [four positive trees](proth_diffusion_fareyforest.md)
at \(L=h+2\) and any of the permitted cuts \(\ell\). For
\(x\) odd, \(y,z\) even, allow negative coordinates provided
\(E=y+z>0\) and \(Q=xy+xz+yz>0\). Then \(x+y,x+z>0\)
by \((x+y)E=Q+y^2\) and its swap. Write \(K=2^k\).
In the square-discriminant sum \(H_k\) use
\[
      AC'=s^2-K^2,\quad B=A+C'+2s,\quad
      AE\rho=(Ay+sE)^2+A^2Q-K^2 E^2.                           \tag{1}
\]
Include all \(B,C'\) allowed by (1). The right side bounds
\(A>0\) and \(s\) whenever \(\rho<0\), so the sum remains finite.
For positive coordinates the original definition is recovered.

The [row lift](proth_diffusion_fareyforest.md) through
\[
    t_1=(x-y,2y,2y+4z),\qquad t_2=(y-x,2x,2x+4z)
\]
has positive even sum in both cases and multiplies \(Q\) by four.
For the half of parent rows with \(4\mid C'\), the two choices
of orientation are distinguished by the signs of \(A,B\). Hence
\[
            H_k(t_1)+H_k(t_2)=R_{k+1}(x,y,z)\pmod2.
\]
The finite table for \(R_4\) vanishes on all 4,096 choices
of odd \(x\) and even \(y,z\) modulo 32. Its recurrence preserves
this zero. Therefore either substitution gives the same parity
when \(k\ge3\). This extends the transfer to the first few levels
where \(Q\) can be nonzero modulo 32. There is also an exact
count identity under
\[
                    (x,y,z)\mapsto(x+2y,-y,z+2y).
\]
Indeed \(x+y,E\) are preserved and \(s\mapsto-s\) works in (1).

## Starting at the first child of each tie

At a cut \(\ell\), each distinct node originates either at
the level-one seed \((1,2,6)\) for \(p=5\) or as a descendant
of the single child of a root at \(2\le r\le\ell-1\).
Later ties have already been accounted for in the
[four-tree identity](proth_diffusion_fareyforest.md).
The lift for distinct nodes sums all their descendants.
The seed thus carries \(H_{L-2}=H_h\) and each first child
carries \(H_{L-r-2}\), with index at least three.

For \(d\mid p\) use the nominal root
\[
             ((p/d)4^{r-1}-d,\ 2d,\ 2d).
\]
When the first entry is positive use \(t_1\), even if the actual
child uses \(t_2\), by the parity identity just proved. At \(r=2\),
\(p=d=5,7\), this nominal root is \((4-p,2p,2p)\). Its \(t_2\)
is \((3p-4,8-2p,8+6p)\). Reflecting the even coordinate as above
gives \((12-p,2p-8,2p+24)\), exactly \(t_2\) of the actual
root \((p-4,8,8)\). Thus the same \(t_1\) formula works for
every \(r,p,d\).

At \(t_1\) equation (1) simplifies to
\[
 A\rho=d(A+4s)^2+(p/d)4^{r-1}A^2-d4^{L-r}.
\]
Set \(t=r-2,\ b=|A+4s|,\ i=2^t b,\ m=4^t A\), and
\(v=(4^{h-t}-b^2)/A\). Divisibility by odd \(A\) is equivalent
to \(A\mid s^2-K^2\), since \(4^{h-t}=16K^2\). This gives
\(i^2+mv=N^2\) and
\[
                    -\rho=dv-4(p/d)m .
\]
Conversely a marked solution has \(i<N,\ t=\nu_2(i)\)
and \(m=4^t A\) with \(A\) odd since \(v\) is odd.
Exactly one sign of \(b=i/2^t\) is \(A\bmod4\), giving \(s\).
The strict inequality forces \(4^{2t+1}<7\cdot4^h\), hence
\(t\le\lfloor h/2\rfloor\). Even the smallest permitted cut
\(\ell=\lfloor h/2\rfloor+3\) includes \(r=t+2\le\ell-1\).
As \(p,d\) range over the seven possibilities this proves \(M\).

Finally the seed gives
\[
                 2A\rho=(A+4s)^2+5A^2-16N^2.
\]
Again the unique sign of \(j=|A+4s|\) determines \(s\).
With \(v=(16N^2-j^2)/A\) one gets \(-2\rho=v-5A\),
which is precisely \(J\). A first trial keeping only \(M\)
gave conflicting answers on small instances. Adding the seed
restored agreement with the independent strict count at all
ten tested sizes \(4\le h\le13\).

## Sharing the modular roots

At odd \(A\), compute all \(r^2=1\bmod A\) once. For the seven
tests take \(X=2^{h-t}\), \(q=16\), and write
\(b\equiv Xr+A\lambda\bmod qA\). Since \(16\mid X\) in
the tested range \(h\ge9\), the required absolute odd class
\(\lambda\) satisfies
\[
          A(u\lambda^2+4^{t+1}w)\equiv\pm1\bmod32 .
\]
There is at most one allowed class up to sign modulo 16, by
the four distinct odd squares up to sign and their common
residue modulo eight. Take the representative \(1,3,5,7\)
when it exists. With this choice allow signed \(b\) and all
roots \(r\). Each positive solution is counted once, since
changing sign negates both the class and the root. Count the
progression in the exact interval
\[
       |b|\le\left\lfloor
        \sqrt{X^2-\lfloor 4^{t+1}wA^2/u\rfloor-1}\right\rfloor.
\]
Skip nonpositive radicands. For \(J\) use the same root set with
\(X=4N,\ q=32,\ A(\lambda^2+5)\equiv\pm2\bmod64\)
and bound \(\lfloor\sqrt{16N^2-5A^2-1}\rfloor\).
There is a unique allowed absolute class here, checked for
every odd \(A\bmod32\). The largest possible \(A\) across the
eight tests is \(\lfloor\sqrt{(16N^2-1)/5}\rfloor\).
A scan of these denominators is exponential in \(h\).

## Evidence and decision

An independent enumeration checked the zero reversal table.
Direct signed row counts checked 63 first-child cases.
Factoring each difference separately matched all 40 exact counts
for \(9\le h\le13\). The four tree subtotals also agreed in
parity at each size. At \(h=13\) the seven counts in the displayed
order were 9,981, 8,854, 8,382, 8,078, 11,211, 11,773 and 12,140,
with 31,443 in the eighth. Their total parity was zero.

Each row below uses one run per implementation on the same
low-priority M4 thread. Times are internal CPU seconds including
index setup. The indexed comparison uses the earlier
[single tree with four row discriminants](proth_diffusion_fareywall.md).

| \(h\) | Roots | Bit | Shared | Strict divisors | Earlier indexed |
|---:|---:|---:|---:|---:|---:|
| 13 | 35,071 | 0 | 0.05252 | 0.02753 | 0.01910 |
| 14 | 74,251 | 1 | 0.10826 | 0.05715 | 0.02278 |
| 15 | 156,775 | 1 | 0.21159 | 0.10861 | 0.03404 |

The shared scan took 6.22 times as long as the indexed comparison
at the largest measured size, rounded. Retire enumeration by
individual denominator. The remaining opportunity is to aggregate
the eight interval parities across whole families of denominators.

The final replay used 2.1275 internal CPU seconds, 3.52 seconds
elapsed and 45,268,992 peak resident bytes. An earlier replay
used 10.2546 CPU seconds with more direct quadratic seed checks.
The final script limits that particular control to \(h=9,10\).
Development and further independent tests were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywedges.py
~~~
