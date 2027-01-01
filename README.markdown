[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![build](https://github.com/meelgroup/cmsgen/actions/workflows/build.yml/badge.svg)](https://github.com/meelgroup/cmsgen/actions/workflows/build.yml)

# CMSGen a fast weighted, uniform-like sampler
This system provides CMSGen, a fast weighted uniform-like sampler. While we give no
guarantees that the sampling follows the desired distribution, it is currently
the best non-guaranteed (uniform) sampler as per our testing with
[Barbarik](https://github.com/meelgroup/barbarik). In case you need guaranteed
uniform sampling, please check out
[UniGen](https://github.com/meelgroup/unigen). When citing CMSGen, always
reference our [FMCAD'21
paper](https://meelgroup.github.io/files/publications/fmcad21_shakuni.pdf)
(bibtex [here](https://meelgroup.github.io/publication/fmcad21/cite.bib)).

## Try it in your browser
CMSGen runs in the browser, compiled to WebAssembly:
**<https://meelgroup.github.io/cmsgen/>**. To build that page locally, with
[Emscripten](https://emscripten.org/) in your `PATH`:
```shell
./scripts/build_emscripten.sh
python3 -m http.server -d html
```

## Obtaining CMSGen
Easiest way to run CMSGen is to use one of our [released
binaries](https://github.com/meelgroup/cmsgen/releases). We support all major
platforms: Linux, Mac, and Windows, and support ARM and x86_64 too. The second
best thing to use is Nix. Simply [install nix](https://nixos.org/download/) and
then:
```shell
nix shell github:meelgroup/cmsgen#cmsgen
```
Then you will have `cmsgen` binary available and ready to use.

Finally, you can also build cmsgen from source:
```bash
git clone https://github.com/meelgroup/cmsgen
cd cmsgen
mkdir build && cd build
cmake ..
make
sudo make install
sudo ldconfig
```

## Command-line usage
Let's take a DIMACS CNF file `input.cnf`. To get 50 uniform-like samples, run:
```plain
./cmsgen input.cnf --samplefile mysamples.out --samples 50 --seed 0
 Writing samples to file: mysamples.out
```

You can add weights for polarities like this:
```plain
p cnf 2 1
w 1 0.1
2 0
```

The above gives solutions where variable 2 is TRUE always, and where variable 1 is TRUE
with a probability of 0.1. This is indeed the case:
```bash
$ echo "p cnf 2 1
w 1 0.1
2 0" | ./cmsgen
c Writing samples to file: samples.out
c Finished generating all 100 samples
c Total time: 0.0016 s
$ sort -n samples.out | uniq -c
     92 -1 2 0
      8 1 2 0
```

In other words, we got 8% samples where we had variable 1 as TRUE.

Weights must be between 0 and 1, come after the `p cnf` header, and be given to
positive literals. They can be written as `0.05`, `.05` or `5e-2`. A variable
without a weight has weight 0.5. If the formula ties variables together (e.g. it
forces two of them to be equal), the samples can be noticeably off from the
weighted distribution.

CMSGen favours solutions that it can reach with few decisions. To counter this,
each sample is picked from 16 candidates, or up to 16 times more if they turn out
to be too unevenly distributed. Use `--resample K` to change the 16: a larger `K` is closer to the uniform (or weighted) distribution but slower, and
`--resample 1` is the fastest and the most biased.
`fuzzer/urs.py` measures how far the samples are from uniform.

## Python usage

Install via pip:
```bash
pip install pycmsgen
```

Then:
```python
import pycmsgen
solver = pycmsgen.Solver(seed=0)
solver.add_clause([1,2,4])
solver.add_clause([1,2,-5])
sat, sol = solver.solve()
```

Where the return value `sat` will be `True`, indicating there is a solution
found (i.e. it's not unsatisfiable), and `sol[1]`, `sol[2]`, etc. will indicate
the solution to variables 1, 2, etc.
