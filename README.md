# Behind the Horizon

**Dark Geometry, Book Zero. The Dark Clock: One Field, Two Regimes**

This repository holds the founding volume of the **Dark Geometry** series by Hugo Hertault: the dark clock.

The book follows one idea. A scalar field whose gradient is held at unit length, $g^{\mu\nu}\partial_\mu\varphi\,\partial_\nu\varphi=-1$, is a clock: $\varphi=t$. That one field behaves as a pressureless dust plus a vacuum energy that trade energy with each other. The book derives what follows from this, confronts it with DESI, supernova and CMB data, and separates what is computed from what is guessed:

* `*` marks a numerical coincidence (numerology), kept because it is suggestive, not because it is derived;
* `†` marks a conjecture.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book0.pdf` | The compiled book (6 × 9 in, colour) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, three primers (P1–P3), ten chapters each followed by its calculation section, the vision, the data appendix and the bibliography |
| `book/figs/` | Figures used in the book |
| `book/derivations/` | Python scripts that check the algebra (SymPy) and redo the numbers quoted in the text |
| `cover/` | KDP paperback full cover (LaTeX and PDF) and Kindle front cover (JPEG) |

## Building the book

```sh
cd book
pdflatex main && pdflatex main && pdflatex main
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed. A standard TeX Live installation is enough.

## Running the checks

```sh
pip install numpy scipy sympy matplotlib
cd book/derivations
python3 a_checks.py      # and b_, c_, d_, h_, i_checks.py
```

`f_growth.py` and `make_fig_extra.py` use the companion code, the Python package `darkclock`, archived on Zenodo at [doi:10.5281/zenodo.24877864](https://doi.org/10.5281/zenodo.24877864). Set `DARKCLOCK_PATH` to the folder that contains the package:

```sh
DARKCLOCK_PATH=/path/to/dark-clock python3 make_fig_extra.py
```

Figures 1 to 8 are produced by the companion code itself.

## Links

* Author: [github.com/hugohertault](https://github.com/hugohertault)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark-geometry](https://zenodo.org/communities/dark-geometry)
* Companion code: [doi:10.5281/zenodo.24877864](https://doi.org/10.5281/zenodo.24877864)

## Licence

Text, figures and LaTeX sources: [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). See `LICENSE`.

© Hugo Hertault, 2026.
