# How many index digits determine a dyadic quotient?

## Protocol · 2026-12-19

Write \(B=1+z+z^3,\ G_i=\gamma_i/B^i\), and for
\(L=2^m\ge4\) put
\[
 E_L(i)=z^{2-4L}(G_{i+L}/G_i+1).
\]
The [leading digit](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
is \(\omega+(i\bmod2)\) and the next one eventually
alternates for each fixed integer start by the
[secant calculation](quadratic_line_radius_strip_singular_grid_cmsecant.md).
Test a short rule for the next twelve digits. Subtract
\((m\bmod2)z\) first. Predict that each digit depends
only on \(i\bmod2\) with the scale fixed, and test
the stronger hypothesis that the corrected digits agree
at successive scales. If either fails, find the first
failure and determine the smallest power-of-two period
in the index of each digit. Check whether the *difference*
between successive scales has shorter period.

Use complete periods at \(L=4,8\) through fourteen digits
of \(E_L\), then reserve \(L=16\) and a larger precision
where needed for a targeted check. Compare the corrected
power traces and the first affected terms of the normalized
tails at rational starts with unit and nonunit numerators.
Include the actual production lengths on small jets.
Reject a rule on the first mismatch, and quantify what
a surviving rule would buy for the selected bits of the
[rational-index series](quadratic_line_radius_strip_singular_grid_cmrays.md).
No large powers, new prime labels, accelerator or cloud.

### Pilot predictions

At \(L=4,8,16\) the first four starts gave leading
digits \(2+(i\bmod2)\) in the encoding \(a+2b\)
for \(a+\omega b\) and then \(0,1,0\) respectively.
At offset two the digits at zero were \(0,3,1\),
and at the other starts they differed by
\(\omega(i\bmod2)+\lfloor i/2\rfloor\) for \(i<4\).
Test two explanations on the next scale \(L=32\).
An order-four cycle in \(m\) predicts \(2\) at zero.
A transient at gap four followed by order two predicts
\(3\). Compare the complete fourteen-digit difference
at zero between gaps 8 and 32 to that between gaps
4 and 16, which was the same at all four sampled starts.
Also fill the unvisited starts at gap 16 and check whether
the first fourteen digits have period four there.

## Checks on complete periods

Write \(A_L=G_{i+L}/G_i=1+z^{4L-2}E_L(i)\).
Multiplying \(A_L(i)\) by \(A_L(i+L)\) gives
\(A_{2L}(i)\). It follows that
\[
 E_L(i)+E_L(i+L)=z^{4L-2}E_L(i)E_L(i+L)
                          +z^{4L} E_{2L}(i).
\]
Consequently the first fourteen digits at all three
gaps use only \(i\bmod L\). These windows are complete.
The [replay](quadratic_line_radius_strip_singular_grid_cmnextdigits.py)
found the following smallest index periods in order,
starting at the coefficient of \(z^{4L-2}\) of the
quotient. Removing the scale parity at offset one
does not change an index period.

| Gap | Least periods at offsets zero through thirteen |
| ---: | --- |
| 4 | 2, 1, 4, 1, 1, 2, 4, 2, 4, 4, 4, 4, 4, 4 |
| 8 | 2, 1, 4, 1, 1, 2, 4, 1, 4, 2, 4, 2, 4, 4 |
| 16 | 2, 1, 4, 1, 1, 2, 4, 2, 4, 4, 4, 4, 4, 4 |

Thus two index bits suffice in these three windows.
One bit fails already at offset two, for example at
gap eight and starts zero and two. The corrected
quotient at zero still changes at offset two between
each pair of successive gaps. The first fourteen
digits at gap 32 and start zero were 21313002011100,
matching gap eight and ruling out the proposed
order-four pattern beginning at gap four. For
comparison, gap four gave 20000222313323 and
gap sixteen gave 20100222201200. Both successive
differences on the complete windows had periods
1, 1, 1, 1, 1, 1, 2, 2, 4, 4, 4, 4, 4, 4.

The [phase law](quadratic_line_radius_strip_singular_grid_cmphase.md)
explains the later difference as a derivative and
extends the calculation to rational tails. The
[uniform three-digit argument](quadratic_line_radius_strip_singular_grid_cmuniform.md)
gives the exact all-gap threshold for the first
two digits and a period bound at the third.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmnextdigits.py
~~~

The gap 4–16 pilot and the targeted 32 lift used
.77 and .99 M4 CPU seconds, **1.76 CPU seconds**
total, 1.79 summed wall, peak RSS 20,512,768 bytes.
The full-period census was executed as part of the
phase replay and charged there. The command above
combines that census with the extra lift for standalone
reproduction. No candidate powers or accelerator.
