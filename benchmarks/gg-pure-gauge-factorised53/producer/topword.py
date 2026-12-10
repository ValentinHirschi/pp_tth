"""Top-side structure word of a factorised graph (own code; token meaning follows the public words.py).

Walk the open top line from the outgoing top to the outgoing antitop and list at every vertex:
  H  Higgs;  G  tree gluon (towards the light factor);
  a, b  loop gluon whose other end is on the top line (same letter at both ends);
  n  loop gluon whose other end is a three-gluon vertex;  m  loop gluon whose other end is a four-gluon
  vertex (the vertex shared with the massless loop);
and between vertices '~' (top propagator carrying loop momentum) or '-' (tree top propagator).
"""
KIND = {"V_141": "ttH", "V_137": "ttg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}


def top_word(r):
    E = {e["edge"]: e for e in r["edges"]}
    ext = dict(zip(("g1", "g2", "t", "tbar", "H"), r["external_vertices"]))
    vk = {int(k): KIND.get(v, v) for k, v in r["vertices"].items()}
    inc = {}
    for e in r["edges"]:
        inc.setdefault(e["source"], []).append(e["edge"])
        inc.setdefault(e["target"], []).append(e["edge"])

    def loopdep(e):
        return bool(E[e]["coeff"][0] or E[e]["coeff"][1])

    def particle(e):
        return (E[e]["source"], E[e]["target"]) if E[e]["pdg"] > 0 else (E[e]["target"], E[e]["source"])
    into = {particle(e)[1]: e for e in E if abs(E[e]["pdg"]) == 6}
    letters, toks, v = {}, [], ext["t"]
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
                elif vk[other] == "gggg":
                    tk.append("m")
                else:
                    letters.setdefault(e, "ab"[len(letters)])
                    tk.append(letters[e])
        toks.append("".join(tk))
        if v not in into:
            break
        e = into[v]
        toks.append("~" if loopdep(e) else "-")
        v = particle(e)[0]
    return "t" + "".join(toks) + "tb"
