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
