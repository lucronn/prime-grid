# Rounding all ten lines together

Suppose a selector knows one exact endpoint on each of the ten
[prefix lines](grid_order_new_theta36_axisprefix.md), a screen through
262,144 and both ends of every numerical label. It can also observe
rounded arithmetic mixing all the lines and search horizontal, vertical
or diagonal strips of the positive norm grid. At **110 million bits per
end**, the chance of finding a prime with 731 nominations is below
**5.851%** on a fresh draw in the model below.

| Bits per end E | Minimum log₂ length kept | Upper probability with 731 | Choices needed for 50% |
|---:|---:|---:|---:|
| 64 | 220,801,086 | 0.021307% | 1,721,614 |
| 80,000,000 | 60,801,214 | 0.077174% | 474,075 |
| 100,000,000 | 20,801,214 | 0.225430% | 162,190 |
| 110,000,000 | 801,214 | 5.850721% | 6,248 |

The choice counts are necessary conditions. With nominations alone,
even a chance of 50% with 731 requires at least **110,353,731 bits per
end** at equal widths. On each row the probability of locating any
nonanchor norm representation with up to \(2^{500000}\) selected
strips is below \(2^{-4050}\). This concerns selecting small parts of
the grid using rounded inputs. Algorithms using the full stride or
aggregating the whole grid may access more information.

[Interval arithmetic and two-line check](grid_order_new_theta36_axisends.py) ·
[One exact anchor and folded stride](grid_order_new_theta36_axisbridge.md) ·
[Earlier cyclic coordinate bounds](grid_circle_precision.md)

## Observations and choices

Use \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+S/2\)
with the [certified product](grid_radial_seed.md) q of 216,697 distinct
512-bit primes, aborting on duplicates. Write \(K=\lceil X/S\rceil>
2^L,\ L=221243920\). Choose independent integer starts \(A_i\) uniformly
in \([K,2K)\), and a common independent B uniformly in \([2K,3K)\).
The ten lines have \(1\le w_i\le19350000\) and labels
\[
  n_{i,j}=r+S(A_i+jB),\qquad 0\le j<w_i.
\]
Condition on q, any independent training data and all coins. For each
line preselect an index \(v_i\), such as its last slot. Reveal

* every anchor \(C_i=A_i+v_iB\) exactly,
* B modulo \(R=2^E P,\ P=\prod_{19<p\le2^{18}}p\), over primes p.

These fix the low E bits of every start, label, stride and coefficient
address, and all first strikes through \(2^{18}\). The remaining
high-bit observations can come from up to 256 adaptive batches. In
one batch choose h and up to \(2^{128}\) scalar functions of the
inputs before reading any answer in the batch. Grant each function a
quantization by up to \(2^{h+44}\) ordered thresholds. Allow ties and
poles their own outputs. Require the sum of h over batches on each
path to be at most E. A single batch can give the top E bits of every
label, including all crossings of powers of two.

After fixing the anchors the functions may be rational in B with
numerator and denominator degrees up to \(2^{64}\). This permits
joint expressions across all ten lines. The same proof applies when
each threshold and undefined-value test is determined by the sign
of a polynomial of degree at most \(2^{64}\), including comparisons
of square roots of nonnegative labels. Between observations allow
unrestricted computations on the disclosed data.

A nomination returns a primality bit. A strip query can examine every
nonanchor slot across all lines for positive solutions
\(n_{i,j}=x^2+12y^2\) at one specified value \(s=ux+vy\). Allow the
x axis \((u,v)=(1,0)\), and any odd v with
\(|u|,|v|\le 2^{40}\), including y and both diagonals. Charge a band
of distinct integer values by their count. Count even a composite
representation as success on a strip query. This gives an upper
bound for any use of such a representation in choosing a prime.

## Counting possible strides

Run the algorithm with every nomination failing and every searched
strip empty. Its first success on a real draw must be on this path.
The set of compatible B for a fixed anchor tuple is an interval
intersected with a residue class. As B increases by one, the possible
anchor vectors move by the vector of the \(v_i\). Each new translated
box adds at most
\[
 K^{10}-\prod_i(K-v_i)\le K^9\sum_i v_i
\]
vectors by comparison with the preceding box. Thus there are fewer
than \(2^{29}K^{10}\) vectors in total. A separate count per line
would lose the common-stride constraint.

On each current progression, the threshold equations and poles of one
batch have at most
\(2^{128} (2^{h+44}+1)2^{64}\) real roots after omitting identically
zero polynomials. Between roots the responses are constant, with
singletons allowed at roots. Refining into consecutive runs creates
at most \(2^{h+240}\) children. Induction on remaining batches and
precision gives at most \(2^{E+256\cdot240}\) leaves per initial
progression, even for adaptive batches and interleaved failed probes.

The bit length of P is 377,170. With
\[
            m=L-2E-377170-65536
\]
the total probability of runs shorter than \(2^m\) is at most
\[
 \frac{2^{29}K^{10}R\,2^{E+256\cdot240}\,2^m}{K^{11}}
 <2^{-4066}.
\]
On each retained run, B is uniform on at least \(2^m\) consecutive
terms of the progression. The full failed path is fixed.

## Selecting a candidate address

A nonanchor label in the run varies with step
\(D=S R|j-v_i|<X\), reversing the progression if needed. Nonreduced
classes contain no primes. By the [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
each choice otherwise has conditional prime probability at most
\[
  \frac{2V}{m\log 2},\qquad
  V=(1+2^{-492})(1+2^{-18})\prod_{p\le 2^{18}}\frac p{p-1}
  <22.224415 .
\]
Indeed \(q/\varphi(q)<1+2^{-492}\), and the gap below \(2^{25}\)
can have at most one prime factor above \(2^{18}\). Charge all ten
anchors unconditionally by fixing the original B and using the same
bound over each independent start with step S. Their union costs
\[
 U=\frac{20(1+2^{-492})W}{\varphi(W)L\log2}<7.626\cdot10^{-7}.
\]
The table uses \(U+2^{-4000}+2gV/(m\log2)\) for g nominations,
including the strip cost below. Inverting the expression with
\(g=731\) and zero strip probes gives the precision condition.

## Selecting a small part of the norm grid

For odd v the complementary coordinate \(z=vx-12uy\) satisfies
\[
       z^2=(12u^2+v^2)n_{i,j}-12s^2 .
\]
It is odd, since x is odd. For an x strip take \(z=y\), also odd
by the [norm identity](grid_order_new_theta36_line.md#which-coefficient-to-read).
Use \(12z^2=n_{i,j}-s^2\) in this case. The known tail and anchor
determine n modulo \(S2^E\), divisible by \(12q2^E\).
Consequently \(z^2\) is fixed modulo \(q2^E\) in both cases.
There are at most two residues for z at each prime dividing q and
at most four odd square roots modulo \(2^E\). This gives at most
\(2^{216699}\) residues by the Chinese remainder theorem.

Since \(n_{i,j}<2^{N+27}\), both x and y are below \(2^{166096419}\).
The signed z range has length below \(2^{166096464}\). Using
\(q\ge2^{110732167}\), the number of possible z values per strip
and slot is at most
\[
         2^{b},\qquad b=216700+\max(0,55364297-E).
\]
Each pair \((s,z)\) determines n and hence at most one B for that
nonanchor slot. Over all slots and all charged strips, the chance
of any hit in a retained run is at most
\(2^{500000+29+b-m}\), at most \(2^{-84485}\) on the four rows.
This counts all integral matches before parity cancellation.

## Reduced check

For \(q=257,\ S=24q,\ K=53\) the replay exhausted all 148,877
two-start draws at widths four and three, anchors one and two. It
observed stride parity, the labels shifted right by 21 bits and an
adaptive threshold on \((A_1-A_2)^2/(B-K)\). The 10,973 anchor
vectors gave 30,522 consecutive runs, with 144,289 draws in runs of
size above one. Selecting the best single slot separately in each
run covered 97,901 draws. The best single nonanchor x, y or diagonal
strip found a representation on 52,598 draws. These are separate
in-sample optima. The small search uses higher prime densities and
much shorter runs than the full-scale bounds.

Direct positive coordinate enumeration checked every norm and the
projection identities. FLINT checked primality against the base-two
order test with its witness condition. Separately, all odd residues
modulo \(5\cdot7\cdot11\cdot256\) produced 2,304 distinct squares.
The peak multiplicity was 32, attaining the residue bound above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisends.py
~~~
