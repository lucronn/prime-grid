"""Build and compare two anchored fourth-power terminals with the linked control."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_fourth_anchor import anchor
from gfn_fourth_link import linked, panels, port_data
from gfn_fourth_link_cost import BASE, cases, interval, native, profile, standalone
from gfn_fourth_port import dense, rounded


TRIALS = ("wide", "narrow")
PUBLIC = (230_686_116_240, 498_989_671_330, 12_951_768_394)


def variant(files, mode):
    if mode == "public":
        return files
    assert mode in TRIALS
    data = anchor(files, narrow=mode == "narrow")
    assert [name for name in data if data[name] != files[name]] == [rounded.LAYOUT]
    reference, header = files[rounded.LAYOUT], data[rounded.LAYOUT]
    marker = "PAIR_INLINE int column_lane"
    assert reference[reference.index(marker):] == header[header.index(marker):]
    first = "PAIR_INLINE S relative_scan"
    changed = "// Replace u[i]"
    assert reference[:reference.index(first)].replace(
        "%q*((q+1)/2)%q;", "%q;"
    ) == header[:header.index(changed)]
    return data


def stage(root, write):
    files = linked(panels()["public"], False)
    for mode in ("public", *TRIALS):
        folder = root/mode
        if write:
            folder.mkdir(parents=True)
        for name, contents in variant(files, mode).items():
            path = folder/name
            if write:
                path.write_text(contents)
            assert path.read_text() == contents


def endpoints():
    for position in ("low", "high"):
        radix = panels()[position]
        files = port_data(radix, False)
        for mode in TRIALS:
            print("Endpoint and join", position, mode)
            with TemporaryDirectory() as tmp:
                dense(Path(tmp), radix, variant(files, mode))


def audit(root):
    """The dispatch table and all code outside the changed middle must agree."""
    original, original_hash = profile(root/"public")
    with redirect_stdout(None):
        _, _, reference, schedule = native(root/"public")
    name, = [symbol for symbol in reference if "middle" in symbol]
    assert reference.pop(name) == original_hash and len(reference)==6
    launches = list(cases())
    assert len(launches)==8
    for _, count, last in launches:
        assert interval(original,count,last)==PUBLIC
    for mode in TRIALS:
        code, times, digests, dispatch = native(root/mode)
        middle_hash = digests.pop(name)
        assert digests==reference and dispatch==schedule and middle_hash!=original_hash
        changed = standalone(code[name],times[name],"middle",mode)
        print(mode,"digest, combined visits, spacing, waits, loads, requested bytes",
              middle_hash,changed)
        data = dict(original, middle=changed[:3])
        results = {interval(data,n,last) for _,n,last in launches}
        trial, = results
        print(mode,"interval",trial)
        for label,control in (("public",PUBLIC),("B",BASE)):
            print("Change vs",label,[f"{a/b-1:+.8%}" for a,b in zip(trial,control,strict=True)])
        print("Both static conditions pass",all(trial[i]<PUBLIC[i] for i in (0,1)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    cli = ArgumentParser()
    cli.add_argument("action", choices=("stage", "dense", "audit"))
    cli.add_argument("root", nargs="?", type=Path)
    args = cli.parse_args()
    if args.action == "dense":
        endpoints()
    else:
        if args.root is None:
            cli.error("supply the stage directory")
        stage(args.root, args.action == "stage")
        if args.action == "audit":
            audit(args.root)
