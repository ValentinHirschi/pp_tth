"""Portable graph words for the selected graphs, derived from the native routes.

Top word: tokens along the open top line from the outgoing top (u-bar) to the outgoing antitop (v):
  H   Higgs vertex      G   s-channel gluon (to the light factor)
  a,b abelian loop gluon (both ends carry the same letter)
  n   end of a loop gluon that meets the three-gluon vertex of the s-channel gluon (non-abelian)
  [   ]  the top propagators between them that carry the loop momentum are marked with '~'
Light word: 'B' (bubble on the s-channel gluon after the tree g1 g2 G vertex) or 'T(x y z)'
(triangle; the gluon legs met along the light-quark flow, starting from g1).
"""
from inventory import KIND, LIGHT


def word(r):
    E = {e["edge"]: e for e in r["edges"]}
    ext = dict(zip(("g1", "g2", "t", "tbar", "H"), r["external_vertices"]))
    vk = {int(k): KIND[v] for k, v in r["vertices"].items()}
    inc = {}
    for e in r["edges"]:
        inc.setdefault(e["source"], []).append(e["edge"])
        inc.setdefault(e["target"], []).append(e["edge"])

    def loopdep(e):
        return E[e]["coeff"][0] != 0 or E[e]["coeff"][1] != 0

    def particle(e):
        return (E[e]["source"], E[e]["target"]) if E[e]["pdg"] > 0 else (E[e]["target"], E[e]["source"])

    into = {}
    for e in E:
        if abs(E[e]["pdg"]) == 6:
            into[particle(e)[1]] = e
    letters = {}
    toks = []
    v = ext["t"]
    while True:
        tk = []
        if ext["H"] == v:
            tk.append("H")
        for e in inc.get(v, []):
            if E[e]["pdg"] != 21:
                continue
            if not loopdep(e):
                tk.append("G")
            else:
                other = E[e]["target"] if E[e]["source"] == v else E[e]["source"]
                if vk[other] == "ggg":
                    tk.append("n")
                else:
                    if e not in letters:
                        letters[e] = "ab"[len(letters)]
                    tk.append(letters[e])
        toks.append("".join(tk))
        if v not in into:
            break
        e = into[v]
        toks.append("~" if loopdep(e) else "-")
        v = particle(e)[0]
    top = "t" + "".join(toks) + "tb"
    # light factor
    lv = [x for x in vk if vk[x] == "qqg"]
    lin = {}
    for e in E:
        if abs(E[e]["pdg"]) in LIGHT:
            lin[particle(e)[1]] = e
    if len(lv) == 2:
        light = "B"
    else:
        start = ext["g1"]
        seq = []
        v = start
        for _ in range(3):
            if ext["g1"] == v:
                seq.append("g1")
            elif ext["g2"] == v:
                seq.append("g2")
            else:
                seq.append("G")
            v = particle(lin[v])[0]
        light = "T(" + " ".join(seq) + ")"
    return light + " x " + top
