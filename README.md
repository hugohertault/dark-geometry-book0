# Behind the Horizon

**Dark Geometry, Book Zero. The Dark Clock: One Field, Two Regimes**

This repository holds the founding volume of the **Dark Geometry** series by Hugo Hertault: the dark clock.

The mimetic constraint $g^{\mu\nu}\partial_\mu\varphi\,\partial_\nu\varphi=-1$ makes a smooth scalar a proper-time clock along its flow. On the increasing homogeneous branch one can choose $\varphi=t$. The multiplier gives a pressureless component. A potential supplies a vacuum term that can exchange energy with it. The text distinguishes assumptions, mathematical consequences, numerical estimates and observational fits. An asterisk marks a numerical coincidence and a dagger marks a conjecture.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book0.pdf` | The compiled book (6 × 9 in, colour) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, three primers (P1–P3), ten chapters with calculation sections where applicable, the vision, the data appendix and the bibliography |
| `book/figs/` | Figures used in the book |
| `book/derivations/` | Python scripts for selected algebraic and numerical checks |
| `cover/` | Typeset paperback wrap and Kindle front (LaTeX, PDF and front JPEG) |

## Building the book

```sh
cd book
pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed. Use a full TeX Live installation with the Palatino fonts and the packages listed in `main.tex`. The supplied PDF has 174 pages. The full cover assumes 174 interior pages and uses the original template's factor of 0.002347 inches per page. The resulting spine is 0.4084 inches. Confirm the print stock, trim, bleed and spine against the intended printer's template before ordering. Compile each LaTeX file in `cover/` twice from that directory. `Book0_Kindle.tex` includes the command to export the front panel.

## Running the checks

```sh
python3 -m pip install numpy scipy sympy matplotlib
cd book/derivations
for file in *_checks.py; do python3 "$file" || exit 1; done
```

The eight `*_checks.py` scripts work without the external analysis package. The last one, `k_checks.py`, integrates the cosine history with two solvers, reconstructs CPL, checks linear velocities and spherical collapse, and evaluates trace and causal-volume relations. It runs fixed-parameter tests. Repeating the cosmological fits, spectrum likelihoods and chains requires the corresponding data and external analysis software.

`f_growth.py` and `make_fig_extra.py` use the companion code, the Python package `darkclock`, at [github.com/hugohertault/dark-clock](https://github.com/hugohertault/dark-clock). Set `DARKCLOCK_PATH` to the folder that contains the package:

```sh
DARKCLOCK_PATH=/path/to/dark-clock python3 make_fig_extra.py
```

Figures 1 to 8 are produced by the companion analysis code.

## Links

* This book on Zenodo (all versions): [doi:10.5281/zenodo.25508673](https://doi.org/10.5281/zenodo.25508673)
* Paperback edition: ISBN 9798155550426
* Author: [github.com/hugohertault](https://github.com/hugohertault)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark_geometry](https://zenodo.org/communities/dark_geometry)
* Companion code: [github.com/hugohertault/dark-clock](https://github.com/hugohertault/dark-clock)

## Licence

Text, figures, LaTeX sources, cover and scripts: [MIT License](LICENSE).

© Hugo Hertault, 2026.
