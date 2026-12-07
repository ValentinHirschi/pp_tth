# Complete one-loop amplitudes on a five-invariant physical ray

One RustFlow kernel transported the complete ordered 82-master vector from the authors’ 1 TeV event to three physical endpoints. The quark channel reads its 33 columns from that vector. The gluon channel uses all 82. Both channels use independently recomputed HEPKit numerators and physical IBP weights at each destination. The validation includes 1,224 signed complex MadLoop comparisons across the two routes and 1,554 complex scalar comparisons.

The exact ray is $X(z)=X_0+z(1,1/3,-1/4,1/5,-1/6)$, with $X=(s_{12},t_{13},t_{14},t_{23},t_{24})/m_t^2$ and $z=1/1000,2/1000,3/1000$. The mass ratio stays fixed, the native orientation is negative, and $\mu=175$ GeV. The real route follows the straight segment. The complex route passes through $z/2+iz/4$. Each endpoint includes exact independent coordinates and four-momenta. The determinant certificate excludes a varying modified Cayley or chord-Gram zero out to $|z|=0.015974$, more than five times the largest physical displacement. [Kinematics and path certificate](oracle/authors_mixed_path.json)

## Amplitude and scalar accuracy

Each entry below gives the worst complex error divided by the Born square at the same helicity or spin sum, with a $10^{-12}$ spin-summed Born floor. It covers all 16 signed helicities and their sum, bare and UV-renormalized, from $\epsilon^{-2}$ through $\epsilon^0$. The original acceptance threshold is $10^{-7}$. The scalar column gives the largest difference between the real and complex scalar solutions divided by $\max(1,|I|)$ across all transported columns and orders.

| Endpoint | Quark, real | Quark, complex | Gluon, real | Gluon, complex | Scalar path difference |
|---|---:|---:|---:|---:|---:|
| authors_mix1 | 6.505e-13 | 6.505e-13 | 4.359e-11 | 4.359e-11 | 2.465e-32 |
| authors_mix2 | 2.559e-13 | 2.559e-13 | 3.125e-11 | 3.125e-11 | 2.29e-32 |
| authors_mix3 | 3.875e-13 | 3.875e-13 | 2.779e-11 | 2.779e-11 | 2.152e-32 |

The scalar bank was independently measured with OneLOop and checked with COLLIER. Each route and endpoint has 82 comparisons at every pole and the finite order, plus 13 elementary integrals at $\epsilon^1$. All 33 quark scalar keys are selected from the 82-master ordering, and the independently labelled quark controls and uncertainties match the shared columns. These endpoint controls enter the comparison after transport. The uncertainty ratio divides the complex residual by the sum of the transported and independent absolute uncertainties. [Independent raw scalars](oracle/ordered_scalar_authors_mixed.csv) · [Independent uncertainties](oracle/ordered_scalar_authors_mixed_errors.csv) · [Positive-order controls](oracle/ordered_elementary_authors_mixed.csv) · [MadLoop helicities](oracle/authors_mixed_madloop.csv)

| Path | Scalar order | Compared | Max. scaled absolute error | Max. error / combined uncertainty |
|---|---:|---:|---:|---:|
| real | -2 | 246 | 2.065e-31 | 2.046e-22 |
| real | -1 | 246 | 1.546e-26 | 1.394e-17 |
| real | 0 | 246 | 5.18e-22 | 4.653e-13 |
| real | 1 | 39 | 5.366e-23 | 5.366e-14 |
| complex | -2 | 246 | 2.065e-31 | 2.044e-22 |
| complex | -1 | 246 | 1.546e-26 | 1.377e-17 |
| complex | 0 | 246 | 5.18e-22 | 4.596e-13 |
| complex | 1 | 39 | 5.366e-23 | 5.366e-14 |

The compressed replay output contains all signed real and imaginary amplitude values, references and differences, plus every transported scalar value, absolute uncertainty and independent control. [Complete benchmark details](full-virtual-transport-mixed-details.json.gz) · [Timing and accuracy summary](full-virtual-transport-mixed.json)

## Fresh arithmetic and coherent source fits

The nominal transports used 106 arithmetic bits and a 15-digit local error budget. Each fresh transport used 316 arithmetic bits and a 19-digit local budget, while retaining the same seven-digit requested accuracy and the same measured source. It re-evaluated the real and complex paths from the physical source and checked the signed amplitudes and scalar controls again. The numerator and IBP weights were held fixed for this transport arithmetic comparison.

The coherent alternative fits omit one of the eight finite-epsilon source samples in all 82 masters at once. For each omitted index the entire replacement vector and its uncertainties are propagated through the same prepared kernel on both paths. Each column gives the largest change relative to the central fit over endpoints, both paths and both channels. The scalar change uses $\max(1,|I|)$ as its denominator. The last two columns give signed-helicity interference change divided by the same Born square, and the absolute spin-summed change in GeV$^{-2}$.

| Check | Fresh flows | Max. scaled scalar change | Max. scalar change / combined uncertainty | Max. helicity change / Born | Max. absolute spin-sum change |
|---|---:|---:|---:|---:|---:|
| Raised arithmetic precision | 6 | 1.62e-32 | 8.101e-24 | 9.998e-29 | 7.704e-34 |
| Coherent regulator refits | 48 | 3.004e-14 | 1.332e-05 | 3.626e-14 | 8.251e-20 |

The raised-precision runs and checks took 2.265 s. Preparing, transporting and comparing the eight coherent fits took 10.5 s. Both timing figures are reported separately from the normal path. The largest componentwise relative discrepancies for physically nonzero resolved components were 2.023e-09 for real parts and 5.781e-10 for imaginary parts. Both paths give the same printed maxima.

The component reference floor is $64\epsilon_{\rm mach}\max(B_h,10^{-12}B_{\rm sum},|V_{\rm ref}|)$ in binary64. The largest raw relative error above that floor is 47.158 on both routes, for the analytically zero imaginary double pole of gluon helicity `+-+-` at `authors_mix2`. The reference is 8.416e-21 and the absolute difference is 3.969e-19 GeV$^{-2}$. All equal-incoming-helicity quark components vanish exactly.

## Cold preparation and warm evaluation

Cold preparation starts with the published finite-epsilon AMFlow samples already on disk. Generating both channels’ diagram programs took 4.497 s, constructing the physical differential equation took 6.378 s, loading and fitting the boundary data took 0.1328 s, and compiling the regularized kernel took 1.94 s. These four setup stages total 12.95 s. The initial numerator and reduction passes at all three destinations took 64.94 s. The measured wall time to the first verified destination was 78.34 s, including those three initial passes.

Each warm trial rebuilds both channels’ numerator and IBP weights at the same physical event, reuses the existing source and kernel, transports one common scalar vector per route, and assembles both amplitudes again. The route totals sum the independently measured weight, scalar-transport and assembly stages. Each positive-energy event is evaluated at one Rayon worker.

| Endpoint | Fresh weights, both channels (s) | Real transport (s) | Complex transport (s) | Full real online stages (s) | Full complex online stages (s) |
|---|---:|---:|---:|---:|---:|
| authors_mix1 | 22.34 | 0.01696 | 0.4331 | 22.36 | 22.77 |
| authors_mix2 | 22.02 | 0.01747 | 0.3863 | 22.04 | 22.41 |
| authors_mix3 | 21.18 | 0.01913 | 0.3938 | 21.2 | 21.58 |

The normal benchmark took 146.2 s, including both routes, independent checks and one warm repeat at each destination. The total including the higher-precision and coherent-fit diagnostics was 158.9 s. Timings are from an AMD EPYC 9754 on a shared host. The kernel uses one affine parameter. Changing its direction requires building another physical differential equation and kernel. [Published boundary validation](full-virtual-buccioni.json)

## Replay

Build in release mode, then provide the authors’ ancillary directory containing `config`, `calc.wl`, and `results`. `--ray mixed` selects this five-invariant direction. The original two-positional-argument invocation selects the three $s_{12}$ endpoints. A JSON file passed after `--ray` defines a custom rational direction and named endpoints. Optional `raw`, `errors`, `elementary` and `certificate` paths are relative to that file. `--warm-repeats N` controls additional fully projected trials at every endpoint. The default `--diagnostics all` adds a fresh higher-precision transport and the eight coherent fit variations. `normal`, `precision` and `fits` select the corresponding subset.

```sh
cargo build --release --locked --offline --example full_published_transport
SYMBOLICA_HIDE_BANNER=1 RAYON_NUM_THREADS=1 target/release/examples/full_published_transport /path/to/one_loop_amflow benchmarks/oracle/authors_mixed_madloop.csv --ray mixed --warm-repeats 1 > mixed.json
python3 benchmarks/analyze-oneloop-amplitudes.py mixed.json --route real --components real.csv
python3 benchmarks/analyze-oneloop-amplitudes.py mixed.json --route complex --components complex.csv
```

A custom configuration uses the same coordinate order and the endpoint identifiers from its MadLoop table.

```json
{
  "name": "scan",
  "direction": ["1", "1/3", "-1/4", "1/5", "-1/6"],
  "endpoints": [
    {"point": "authors_mix1", "parameter": "1/1000"},
    {"point": "authors_mix2", "parameter": "1/500"}
  ]
}
```
