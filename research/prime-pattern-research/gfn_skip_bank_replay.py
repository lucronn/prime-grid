"""Match the packed column package and require independent sustained T4 receipts."""

import gfn_skip_bank as standalone
import gfn_skip_held_replay as held
from gfn_skip_bank_t4 import configuration


MANIFESTS = {
    "one": {"6301e238ae799821815c95c6995b60c28e80cdd477cacb3c54f4ffe11fa871f4"},
    "four": {"e5a7212927cae1b581addffa063f4cc823a1e3e8b0960abfb87abe59f86894b0"},
}
KERNELS = {
    "one": ("65680806adbe66240875af187a67282c6f973dc57c28da0b60472ae3cca0afff", 8280),
    "four": ("a7147d577ac5339297daad6d7a95cd4b1a63677ff7d231d099df34d140f36d3d", 8280),
}
EDGES = {
    "one": "27e94342745d5e817e6c5d3c78159b88fe20a6162f852feda0b16fb093816a48",
    "four": "f50e869d39d3b562f96a3d8528c3639b4a851ecc9ef3609fc4d1d9703e7fb4ff",
}
reader = held.timing.build_parser(configuration, MANIFESTS)


if __name__ == "__main__":
    held.main(reader, description=__doc__, kernels=KERNELS, arm="packed",
              verifier=standalone, file_count=76, edges=EDGES, edge_sites=3688)
