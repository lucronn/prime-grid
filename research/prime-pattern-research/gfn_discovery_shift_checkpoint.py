"""Generate the two checkpoint conversions in physical column order."""

from math import prod

from gfn_aligned_octet_boundary import Boundary, REPLAY
from gfn_discovery_scale_bridge import COFACTORS, INPUT, MODULUS, ORDINARY
from gfn_dither import center
from gfn_dither_device import initializer


def generate(folder, plan, fields):
    """Write scaled export, ordinary restore and midpoint tables for the host replay."""
    fields = tuple(fields)
    boundary = Boundary(fields[:5])
    assert fields == boundary.fields and boundary.s == plan.s and plan.raw
    assert set(fields) == set(plan.primes) and prod(ORDINARY) > 2*(plan.radix+2**24)
    scale = [plan.scale[plan.primes.index(q)] for q in fields]
    factors = [center(pow(z*(plan.s//q), -1, q), q)
               for z, q in zip(scale[:5], fields[:5], strict=True)]
    correction = boundary.correction.copy()
    correction[5] = center(pow(scale[5]*plan.s, -1, fields[5]), fields[5])
    export = [[center(512*m, p) for m in row]
              for p, row in zip(REPLAY, boundary.reduction, strict=True)]
    restore = []
    for q, z in zip(fields, scale, strict=True):
        multiplier = z*pow(512, -1, q)
        restore.append([center(m*multiplier, q)
                        for m in (*COFACTORS, MODULUS, -1, plan.radix)])
    adjustment = [[center((prev-plan.radix*h)*z, q)
                   for q, z in zip(fields, scale, strict=True)]
                  for h in (-1, 0, 1) for prev in (-1, 0, 1)]

    lines = []
    for name, values in (("compact", fields), ("ordinary", REPLAY), ("scale", scale),
                         ("factor", factors), ("correction", correction),
                         ("input", INPUT), ("projection", boundary.projection)):
        lines.append(f"constexpr I {name}[] = {initializer(values)};")
    for name, rows in (("export_weights", export), ("import_weights", restore),
                       ("adjustment", adjustment)):
        data = initializer(map(initializer, rows))
        lines.append(f"constexpr I {name}[][{len(rows[0])}] = {data};")
    lines.append(f"constexpr I projection_error = {boundary.error};")
    (folder/"gfn_discovery_shift_tables.h").write_text("\n".join(lines)+"\n")
