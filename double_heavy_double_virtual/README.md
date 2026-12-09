# Double-heavy two-loop sector of top-pair plus Higgs production

The coefficient of `n_h²` selects two closed top traces in the amputated QCD graphs for `qqbar, gg → ttH`. At two loops each such graph contains two one-loop massive fermion cycles. Collapsing each cycle to a point leaves a tree. Every gluon that joins the cycles or the open line thus carries a fixed external momentum. With incoming beams `p1,p2`, outgoing top pair `K=p3+p4` and Higgs `pH`, the bridge labels below are `s=(p1+p2)²`, `K=K²` and `r_a=(pH−p_a)²`.

| Higgs placement and subgraphs | qqbar | gg | Dressing |
|---|---:|---:|---|
| Open line, two successive vacuum polarizations | 2 | 2 | s |
| Open line, massive three-gluon vertex and vacuum polarization | 0 | 4 | s |
| Closed-H box and vacuum polarization | 0 | 6 | K |
| Closed-H Compton term and vacuum polarization | 0 | 8 | four per beam at r_a |
| Closed-H triangle with a vacuum polarization on either bridge | 4 | 12 | two per allowed bridge, K and s (both channels), K and r_a (gg) |
| Closed-H triangle with a massive three-gluon vertex | 0 | 12 | four in each of the s, r_1 and r_2 channels |
| **Directed graphs** | **6** | **44** | |

The quark generator enumerates 647 labelled fermionic graphs with at least one closed trace. Its filter admits every two-top-trace graph. The unrestricted gluon generator enumerates 5,678 labelled graphs. Both use five active light flavours and the project’s amputated graph model. Among the selected graphs every massive edge belongs to one of the two closed cycles or to the open top line. The directed routes retain the fermion PDGs, edge momenta, propagator powers, external vertices, graph weights and labels. Both cycle momenta have disjoint support. The two closed-fermion signs multiply to +1. The external fermion-ordering sign is −1 in qqbar and +1 in gg, and the labelled automorphism factor is one. The two identical bubbles on one gluon line occur once for each Higgs placement. Gluon external-leg self-energies belong in the on-shell residues in the UV assembly. The census checks their exclusion by the generator and by direct inspection of every bridge.

Run the directed-ID and graph-structure check with standard-library Python from a checkout or a Git archive.

```sh
make -C double_heavy_double_virtual check
```

The frozen subset stores 50 full routes and the two generator histograms. To re-enumerate all 6,325 labelled inputs with the licensed Symbolica launcher and compare every selected route, use a fresh directory.

```sh
make -C double_heavy_double_virtual regenerate-census OUT=/absolute/path/to/new-output
```

Every directed ID and its classification appear in [the census](fixtures/census.json). The numerical setup and graph model are versioned with [the native generator](../examples/double_heavy_qqbar_census.rs). This graph census establishes the membership and product topology of the double-heavy sector. Its scope excludes the single-heavy, mixed light-heavy and zero-trace amplitudes.
