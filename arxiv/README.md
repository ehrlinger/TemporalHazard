# TemporalHazard arXiv technical report

Quarto source for the technical report *TemporalHazard: Multiphase Parametric
Hazard Analysis in R, a Successor to the SAS/C HAZARD Procedure*, written in
the manner of the ggRandomForests arXiv tutorials and using the same
[quarto-journals/jss](https://github.com/quarto-journals/jss) format
(`classoption: nojss`).

This folder is excluded from the package build by `.Rbuildignore` and from
`lintr` by `.lintr`; nothing in it ships to CRAN.

## Build

```sh
cd arxiv
quarto render TemporalHazard-arxiv.qmd
```

It needs TemporalHazard installed, with ggplot2, gridExtra and numDeriv, and a
LaTeX that runs `pdflatex`. An uncached render takes about four minutes, most
of it the stepwise selection and the CABGKUL three-phase fit; `cache: true`
keeps later renders short. Delete `TemporalHazard-arxiv_cache/` after any
change to the fitting code.

## arXiv upload

arXiv takes LaTeX, not Quarto. Upload the kept `TemporalHazard-arxiv.tex`,
its `.bbl` (run `pdflatex`, `bibtex`, `pdflatex` on the `.tex` if Quarto did
not leave one), `jss.cls`, `jss.bst`, `jsslogo.jpg` and the figure directory
`TemporalHazard-arxiv_files/figure-pdf/`.
