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

It needs TemporalHazard installed from source at commit `1a1e3590` or later
(`hzr_cumhaz_starts()` is not in the 1.4.2 release, and the setup chunk stops
without it), with ggplot2 and gridExtra, and a LaTeX that runs `pdflatex`.
The commit is recorded as `th_commit` in the setup chunk and printed in the
paper's computational details; update it when you render against a later one. An uncached render takes about four minutes, most
of it the stepwise selection and the CABGKUL three-phase fit; `cache: true`
keeps later renders short. The cache is keyed on a checksum of the installed
package's code, so reinstalling TemporalHazard refits the cached chunks.

## arXiv upload

arXiv takes LaTeX, not Quarto. Upload the kept `TemporalHazard-arxiv.tex`,
its `.bbl` (run `pdflatex`, `bibtex`, `pdflatex` on the `.tex` if Quarto did
not leave one), `jss.cls`, `jss.bst`, `jsslogo.jpg` and the figure directory
`TemporalHazard-arxiv_files/figure-pdf/`.
