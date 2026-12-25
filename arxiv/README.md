# TemporalHazard arXiv technical report

Quarto source for the technical report *TemporalHazard: Multiphase Parametric
Hazard Analysis in R*, written in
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

It needs TemporalHazard installed from source at commit `3b1780da` or later
(`hzr_cumhaz_starts()` is not in the 1.4.2 release; the setup chunk stops
without it, or on a build from before #867, which that commit merges), with
ggplot2 and gridExtra, and a LaTeX that runs `pdflatex`.
The commit is recorded as `th_commit` in the setup chunk and printed in the
paper's computational details; update it when you render against a later one. An uncached render takes about four minutes, most
of it the stepwise selection and the CABGKUL three-phase fit; `cache: true`
keeps later renders short. The cache is keyed on a checksum of the installed
package's code, so reinstalling TemporalHazard refits the cached chunks.

## Local change to the vendored JSS extension

`_extensions/quarto-journals/jss/partials/title.tex` carries one local edit:
an `author-plain` field that sets `\Plainauthor` (the running author header
and the PDF's Author metadata), falling back to the full names. `quarto
update` would silently revert it; reapply it after any update.

## arXiv upload

arXiv takes LaTeX, not Quarto. Upload the kept `TemporalHazard-arxiv.tex`,
its `.bbl` (run `pdflatex`, `bibtex`, `pdflatex` on the `.tex` if Quarto did
not leave one), `jss.cls`, `jss.bst`, `jsslogo.jpg` and the figure directory
`TemporalHazard-arxiv_files/figure-pdf/`.
