# Counting a rectangle of dyadic norm rows

## Protocol · December 20, 2026

For the [interval sweep](prime_norm_window_wheel_cantorpilot.md)
try a parity shortcut on the actual dyadic part of the stride.
Write \(N=17+72f,\ x=3z,\ y=2+72s\). For \(k\ge9\) count
the positive odd \(z<2^{k-3}\) with
\(x^2+2y^2\equiv N\bmod 2^k\). Predict that the XOR of the
row bits for \(2^{k-7}\) consecutive \(s\) starting at \(s_0\)
equals \(c+s_0\bmod2\), where \(0\le u<8\) solves
\(u+2u^2=f\bmod8\) and \(c=(f-u-2u^2)/8\). Test unequal
odd increments of \(s\) and characterize the dependence on
the increment. Try shifts of the \(z\) window by full periods.

Check direct positive counts against an independently lifted
root for all \(f\bmod 2^{k-3}\) at \(9\le k\le12\) by tabulating
the labels of each solution. Reserve \(k=13,14,15,16\) for a
second check on fixed synthetic labels. Check every cyclic
half-window and measure the exact binary linear complexity
of the row sequence. Reject on any discrepancy. Force errors
by truncating the input to three bits, dropping the starting
row or applying an odd-modulus condition with no adjustment.
Determine what survives when all rows belong to a single
odd progression. Price the implied widths, including the
physical \(2^{110730966}\) component and the remaining odd
wheel and slope. No training, ranking or physical draws.
Use one low-priority local thread and less than one CPU second.

For odd increments \(b\) the prediction adds \((b-1)/2\).
For an odd cofactor \(d\), also test \(J=9\cdot2^k d\),
\(a=1+4u+32j,\ z=a+32d w,\ s=s_0+d t\) with
\(0\le w,t<2^{k-7}\). Predict zero when the odd condition
fails and \(c+s_0+j\bmod2\) otherwise. Test direct rectangles
at \(k=9,10,11\) for \(d=1,3,5,9,15,35\), including repeated
odd factors. Try a shorter progression that freezes the odd
side. Reject any such uniform rectangle shortcut at physical
scale if even its smallest possible coordinate width exceeds
the available interval.

## Exact half-period parity

The row aggregate takes only **four bits of \(f\)**, the
starting parity and the odd step modulo four. It works for
the dyadic component of every row of this shape. It also
extends to the entire congruence on a rectangle of two
arithmetic progressions. For the proposed large stride
that rectangle exceeds the physical coordinate ranges.

Let \(M=2^{k-6}=2H\), \(H=2^{k-7}\), \(P_2=32M=2^{k-1}\).
Write the positive odd coordinate as \(x=3z\). The two
orientations of an odd \(z\) are \(z=\pm(1+4v)\bmod P_2\).
For \(y=2+72s\),
\[
 \frac{x^2+2y^2-17}{72}
 =\frac{z^2-1}{8}+8s+144s^2 .
\]
Taking either orientation gives the modulo-\(2^{k-3}\)
condition
\[
 v+2v^2+8s+144s^2=f .
\]
The map \(v\mapsto v+2v^2\) permutes the residues at every
dyadic precision because a difference factors as the input
difference times an odd number. Hence \(v=u+8w\) for the
unique \(u\in[0,8)\) from the protocol. Dividing by eight gives
\[
 A(w)=(1+4u)w+16w^2
       \equiv B(s)=c-s-18s^2\pmod M .
\]
Again both maps are permutations preserving the exact
2-adic valuation of differences up to the modulus. Choose
the unique representative \(0\le w<M\). Of the two possible
residues \(\pm(1+4u+32w)\bmod P_2\), a positive one falls
below \(P_2/4\) precisely when
\[
                 w<M/4\quad\text{or}\quad w\ge3M/4 .
\]
The row bit is one plus the two highest bits of \(w\) over
\(\mathbb F_2\). The statement also holds after translating
the \(z\) interval by any multiple of \(P_2\).

For any such permutation \(F\) define
\[
 \epsilon(F)=\sum_{0\le i<H}1_{\{F(i)\bmod M\ \ge H\}}\bmod2 .
\]
Since \(F(i+H)\equiv F(i)+H\) and \(F\) permutes the low
residues modulo \(H\), this bit adds under composition.
It equals the parity of the permutation of all \(M\)
residues. Permuting the \(H\) pairs of lifts has even sign,
and each exchanged pair contributes one. The lower of the
two highest bits sums to \(H/2\), even for \(k\ge9\).
Thus the row XOR for \(s=s_0+b i\), \(0\le i<H\), odd
\(b\), equals \(\epsilon(A)+\epsilon(B(s_0+b\,\cdot))\).

For \(F(i)=e+r i+q i^2\) with odd \(r\) and even \(q\),
sum the unreduced outputs. The low residues cancel against
the input sum and each high bit adds \(H\) modulo \(2H\).
Consequently
\[
 \epsilon(F)=\frac1H\sum_{i=0}^{H-1}(F(i)-i)
   \equiv e+\frac{r-1}{2}+\frac q2\pmod2.
\]
Indeed the two factors multiplying \((r-1)/2\) and \(q/2\)
in the exact quotient are \(H-1\) and
\((H-1)(2H-1)/3\), both odd integers. Substitution gives
\(\epsilon(A)=0\) and the promised XOR
\[
                \boxed{c+s_0+(b-1)/2\bmod2}.
\]
Only the low nibble of \(f\) enters this expression. It
requires neither generating the \(H\) rows nor solving for
an individual full-width root.

### Obstruction to an ordinary linear recurrence

In an ordering by any odd step, shifting the input by \(H\)
adds \(H\) to \(w\) modulo \(M\). The row bit \(R_i\)
therefore satisfies \(R_{i+H}=R_i+1\) in \(\mathbb F_2\).
With \(E\) the forward shift,
\((1+E)^H R=1\) and \((1+E)^{H+1}R=0\). The minimal
annihilator divides \((1+E)^{H+1}\) but cannot divide
\((1+E)^H\), proving exact binary linear complexity \(H+1\).
For the physical dyadic exponent this is \(2^{110730959}+1\).
The half-period sum above bypasses that particular cost.

## Restoring the odd factor

Use \(J=9\cdot2^k d\) with odd \(d\). Let \(j,s_0\ge0\),
\(a=1+4u+32j\). On the Cartesian product
\[
 z=a+32d w,\quad s=s_0+d t,\qquad 0\le w,t<H
\]
the odd gate is constant. It passes precisely when
\[
        f\equiv(a^2-1)/8+8s_0+144s_0^2\pmod d .
\]
Otherwise the answer is zero. When it passes, the dyadic
equation becomes \(A(j+d w)=B(s_0+d t)\bmod M\).
For every \(t\) there is one \(w\bmod M\). Counting its
membership in the lower half gives the sign bit again
because \(H\) is even. The two sign bits are
\(j+(d-1)/2\) and \(c+s_0+(d-1)/2\). The parity for
the **full congruence** on this rectangle is therefore
\[
                         \boxed{c+s_0+j\bmod2}.
\]
Here the full odd gate still requires reduction modulo \(d\).
The constant-time low-bit formula alone does not test it.

### Physical width

For the [wheel](prime_norm_window_wheel_buchstab.md) with
\(D=2^{110730965}\), \(P>2^{48402916}\), and proposed odd
slope \(w_{\rm line}\ge2^{173058901}\), the stride is
\(18DPw_{\rm line}\). Thus \(k=110730966\) and
\(d=Pw_{\rm line}>2^{221461817}\). Even changing to a shorter
progression \(s=s_0+h t\) while keeping the odd gate constant
and passing on the Cartesian product requires
\[
                     d\mid288h^2.
\]
This follows by taking the second difference of \(8s+144s^2\)
along any three consecutive rows with \(z\) held fixed.
Thus \(h>\smash{2^{110730904}}\). The physical \(y\)-span
of \(H\) such rows exceeds \(2^{221461868}\), whereas
\(x^2+2y^2\) in the proposed range below \(4X\),
\(X=2^{332192808}\), requires \(y<2^{166096405}\).
The obstruction applies to the rectangular sign shortcut
with a frozen odd contribution. A rule allowing the odd
predicate to vary jointly with the dyadic permutation would
need a different argument. No search or proof cost decreases
follow from this restricted sum.

## Finite checks

The [replay](prime_norm_window_wheel_rowreader.py) tabulates
the positive \(x\)'s against raw square residues and checks
every row against an independent contraction for \(v\).
The two ranges gave 43,520 and 15,360 matching rows and
174,080 and 61,440 matching half-windows. All 992 periods
had the predicted complexity by polynomial division.
Dropping the start or step correction changed 117,760
windows each. Keeping only three bits of \(f\) changed 496
of 992 canonical half-windows. Adding a factor of three
to the modulus without adjusting the formula changed 478.

The full odd extension matched direct counts for 3,888
rectangles representing 435,456 coordinate pairs. There
were 1,512 odd answers and 1,080 failed odd gates.
These are deterministic arithmetic checks. The second
range used \(f=2^{k+2}+149i\) for \(0\le i<8\).
One Apple M4 run took .18 CPU and .20 wall seconds, peak
RSS 16,449,536 bytes. No GPU, cloud, production draw or fit.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_rowreader.py
~~~
