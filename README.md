[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![build](https://github.com/meelgroup/cmsgen/actions/workflows/build.yml/badge.svg)](https://github.com/meelgroup/cmsgen/actions/workflows/build.yml)

# CMSGen: a fast, weighted, uniform-like sampler
CMSGen generates random solutions of a CNF formula. It aims for the uniform
distribution, or for the one given by the weights, but **does not guarantee it**. If you
need a guarantee, use [UniGen](https://github.com/meelgroup/unigen).

**[Try it in your browser](https://meelgroup.github.io/cmsgen/)**

## Installing
Download a [released binary](https://github.com/meelgroup/cmsgen/releases) for Linux, Mac
or Windows, or use [Nix](https://nixos.org/download/):
```shell
nix shell github:meelgroup/cmsgen#cmsgen
```

To build from source:
```shell
git clone https://github.com/meelgroup/cmsgen
cd cmsgen
mkdir build && cd build
cmake ..
make -j$(nproc)
sudo make install
sudo ldconfig
```

## Command line
To get 50 samples of a DIMACS CNF:
```shell
cmsgen --samples 50 --seed 0 --samplefile samples.out input.cnf
```

### Weights
The weight of a variable is the probability of it being true. Here, variable 1 is true in
10% of the samples:
```plain
p cnf 2 1
w 1 0.1
2 0
```
Weights must be between 0 and 1, come after the header, and be given to positive
literals. The default is 0.5.

### Quality or speed
CMSGen tends to find some solutions more often than others. To counter this, it picks each
sample from `K` candidates, or up to 16 times more if the formula needs it. Set `K` with
`--resample K`:

| `K` | |
|---|---|
| 1 | Fastest, most biased |
| 16 | Default |
| more | Closer to uniform, but slower |

Formulas that cause many conflicts can still give biased samples.

## Python
```shell
pip install pycmsgen
```
```python
import pycmsgen
solver = pycmsgen.Solver(seed=0)
solver.add_clause([1, 2, 4])
solver.add_clause([1, 2, -5])
sat, sol = solver.solve()
```
If `sat` is `True`, then `sol[1]`, `sol[2]`, etc. are the values of variables 1, 2, etc.
See [python/README.md](python/README.md) for more.

## Testing
This needs Python with `numpy`, `scipy` and `lit`:
```shell
git submodule update --init
cd build
cmake -DENABLE_TESTING=ON ..
make -j$(nproc)
ctest -j$(nproc)
```

| In `fuzzer/` | |
|---|---|
| `fuzz.py` | Generates CNFs, and fails if the samples are wrong or biased |
| `urs.py` | Runs the five uniformity tests below on many CNFs |
| `sha_switch.py` | Checks for bias against solutions that are hard to find. Needs [CryptoMiniSat](https://github.com/msoos/cryptominisat) |
| `compare.py` | Compares CMSGen with SPUR, UniGen and Smarch |
| `related/fetch.sh` | Downloads what `compare.py`, `sha_switch.py` and `urs.py --dir` need |

To build the web page, with [Emscripten](https://emscripten.org/) in your `PATH`:
```shell
./scripts/build_emscripten.sh
python3 -m http.server -d html
```

## Comparison with other samplers
Simplify your CNF with [Arjun](https://github.com/meelgroup/arjun)'s `--defs` first, then:
- If you need speed, and quality is not paramount, use CMSGen with `--resample 16`, its default.
- Otherwise, use Ganak with `--hc 0 --tditers 20`. Its samples are guaranteed to be uniform.

Arjun's README explains how to
[extend the samples](https://github.com/meelgroup/arjun#extending-solutions---defs) to the
original variables.

Time to generate 500 samples, on 20 CNFs of the Model Counting Competitions, with a limit of
60 s:

| Sampler | Uniform? | Finished | Median | Total |
|---|---|---|---|---|
| CMSGen `--resample 1` | not guaranteed | 20 | 0.2 s | 175 s |
| CMSGen `--resample 16` (default) | not guaranteed | 12 | 25 s | 589 s |
| Arjun + CMSGen `--resample 16` | not guaranteed | 17 | 13 s | 403 s |
| Arjun + Ganak `--hc 0 --tditers 20` | guaranteed | 13 | 15 s | 584 s |
| Arjun + [Ganak](https://github.com/meelgroup/ganak) | guaranteed | 13 | 17 s | 644 s |
| Arjun + SPUR | guaranteed | 8 | over 60 s | 832 s |
| [SPUR](https://github.com/ZaydH/spur) | guaranteed | 5 | over 60 s | 936 s |
| [UniGen](https://github.com/meelgroup/unigen) | approximate | 2 | over 60 s | 1156 s |
| [Smarch](https://github.com/jeho-oh/Smarch) | guaranteed | 0 | over 60 s | 1200 s |
| Arjun + Smarch | guaranteed | 0 | over 60 s | 1200 s |

The CNFs are from track 1. The CNFs are:
- `mc2023_track1_*.cnf` from the [2023 competition](https://doi.org/10.5281/zenodo.10012864):
  `000`, `011`, `014`, `025`, `028`, `040`, `071`, `101`, `130`, `138`, `144`, `163`, `177`, `180`
- `mc2024_track1_*.cnf` from the [2024 competition](https://doi.org/10.5281/zenodo.14249068):
  `004`, `032`, `096`, `124`, `166`, `197`

SPUR and Smarch have fixes for bugs that made them biased
([SPUR](https://github.com/ZaydH/spur/pull/7), [Smarch](https://github.com/jeho-oh/Smarch/pull/2)).

The CNFs and the uniformity tests below are from the paper of Zeyen et al., [Testing Uniform Random
Samplers: Methods, Datasets and Protocols](https://arxiv.org/abs/2503.14079). See there for the
details of both:
- The CNFs are its [Ω dataset](https://github.com/serval-uni-lu/urs_test): feature models and
  industrial formulas that UniGen3 could sample 1000 times within 10 minutes and 400 MB.
- The tests are Monobit, variable frequency (VF), birthday, selected features per configuration
  (SFpC), and goodness of fit (GOF).

Time to generate 500 samples, on the 193 satisfiable CNFs of Ω, with a limit of 10 s. These are
much easier than the CNFs above:

| Sampler | Finished | Median | 90th percentile | Total |
|---|---|---|---|---|
| CMSGen `--resample 1` | 193 | 0.02 s | 0.11 s | 9 s |
| CMSGen `--resample 16` (default) | 192 | 0.15 s | 1.28 s | 96 s |
| Arjun + CMSGen `--resample 16` | 193 | 0.06 s | 0.40 s | 40 s |
| Arjun + Ganak `--hc 0 --tditers 20` | 193 | 0.04 s | 0.19 s | 24 s |
| Arjun + Ganak | 193 | 0.07 s | 0.50 s | 42 s |
| Arjun + SPUR | 193 | 0.04 s | 0.20 s | 23 s |
| SPUR | 185 | 0.09 s | 0.54 s | 116 s |
| UniGen | 177 | 1.58 s | 8.24 s | 490 s |
| Smarch | 5 | over 10 s | over 10 s | 1881 s |
| Arjun + Smarch | 53 | over 10 s | over 10 s | 1467 s |


Uniformity: CNFs rejected (p ≤ 0.01) / CNFs tested. A uniform sampler is rejected on about 1%
of them. Monobit to GOF use every third CNF of Ω, with a limit of 10 s, and SPUR's samples as
the reference. SHA-1 uses CNFs of reduced SHA-1, with a limit of up to 60 s, and checks for bias
against solutions that are hard to find:

| Sampler | Monobit | VF | Birthday | SFpC | GOF | SHA-1 |
|---|---|---|---|---|---|---|
| CMSGen `--resample 1` | 1/62 | 61/62 | 19/30 | 54/62 | 4/4 | 19/20 |
| CMSGen `--resample 16` (default) | 0/61 | 0/61 | 0/30 | 1/61 | 0/4 | 5/20 |
| Arjun + CMSGen `--resample 16` | 0/62 | 1/62 | 0/30 | 2/62 | 0/4 | 0/5 |
| Arjun + Ganak `--hc 0 --tditers 20` | 0/62 | 0/62 | 1/30 | 0/62 | 0/4 | 0/8 |
| Arjun + Ganak | 0/62 | 1/62 | 1/30 | 0/62 | 0/4 | 0/5 |
| Arjun + SPUR | 1/62 | 2/62 | 1/30 | 1/62 | 0/4 | 1/8 |
| SPUR | 0/62 | 0/62 | 0/30 | 0/62 | 0/4 | 0/20 |
| UniGen | 1/42 | 0/42 | 0/24 | 0/42 | 0/4 | 0/20 |
| Smarch | 0/1 | 0/1 | - | 0/1 | - | - |
| Arjun + Smarch | 0/15 | 0/15 | 0/4 | 0/15 | 0/2 | 0/5 |

Fewer CNFs are tested where a sampler timed out. Smarch never repeats a solution, so for these
tests we changed it to sample with replacement.

## Acknowledgements
Our uniformity testing builds on the work of Olivier Zeyen, Maxime Cordy, Martin Gubri,
Gilles Perrouin and Mathieu Acher: [Testing Uniform Random Samplers: Methods, Datasets and
Protocols](https://arxiv.org/abs/2503.14079). We use the five tests from their paper (Monobit, variable
frequency, birthday, selected features per configuration, and goodness of fit) and their
[datasets](https://github.com/serval-uni-lu/urs_test). Their work was very helpful in
finding and fixing the bias of CMSGen.

We also use [ScalBarbarik](https://github.com/meelgroup/scalbarbarik), and CNF generators
by Armin Biere and Robert Brummayer.

## Citing
Please cite our [FMCAD'21
paper](https://meelgroup.github.io/files/publications/fmcad21_shakuni.pdf)
([bibtex](https://meelgroup.github.io/publication/fmcad21/cite.bib)).
