"""Replay the wrapped-line census. Optional arguments are extra sums as s,b pairs."""
from argparse import ArgumentParser
from json import loads
from pathlib import Path
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory


def viewer_tables():
    html = Path(__file__).with_name("prime_thirteen_bows.html").read_text()
    records = loads(html.split('id="layouts">', 1)[1].split("</script>", 1)[0])
    layers = [{int(key): pack("=13H", *values) for key, values in layer.items()}
              for layer in records["curves"]]
    output = bytearray()
    for fourth, front, back in records["groups"]:
        for a, b, c in front:
            inner = layers[0][a] + layers[1][b] + layers[2][c] + layers[3][fourth]
            for e, f in back:
                output.extend(inner + layers[4][e] + layers[5][f])
    assert len(output) == 123283 * 6 * 13 * 2
    return output


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, help="verify the lower bound from pairs of board IDs")
    parser.add_argument("extra", nargs="*", help="slope,intercept for x = s*r + b modulo 13")
    args = parser.parse_args()
    selected = []
    for line in args.extra:
        s, b = (int(value) % 13 for value in line.split(","))
        if s > 6:
            s, b = 13-s, -b % 13
        if not s or (s, b) == (1, 0) or (s, b) in selected:
            parser.error(f"repeated or already available line {line}")
        selected.append((s, b))
    labels = [str(value) for line in selected for value in line]
    with TemporaryDirectory(prefix="thirteen-wrap-") as work:
        binary = Path(work) / "replay"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
        run([binary, args.pairs or "", *labels], input=viewer_tables(), check=True)


if __name__ == "__main__":
    main()
