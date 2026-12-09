"""Block-label patch needed to run the 23 heavy routes through the public block drivers (native cross-check only).

routes.Graph._blocks in benchmarks/gg-factorized-top-current marks a block as a closed fermion 'trace' only when it
contains light-quark edges.  A closed top bubble (all edges pdg +-6, no external top in the block) is otherwise
labelled 'scalar', and its Dirac trace would never be taken.  This wrapper relabels exactly those blocks as 'trace';
every other block keeps the public label.  It is the producer's patch, shipped here verbatim in function; the public
routes.py is not modified.  COUNT records how many blocks were relabelled (light routes: none).
"""
import routes

COUNT = {"relabelled": 0}
_orig = routes.Graph._blocks


def _blocks(self):
    _orig(self)
    for b in self.blocks:
        if (b["mode"] == "scalar" and b["edges"] and "t" not in b["exts"]
                and all(abs(self.E[e]["pdg"]) == 6 for e in b["edges"])):
            b["mode"] = "trace"
            COUNT["relabelled"] += 1


def apply():
    routes.Graph._blocks = _blocks
