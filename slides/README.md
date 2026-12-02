# Slides: algorithms

`algorithms.tex` is a short Beamer deck (16:9, metropolis theme) on the algorithms used for CRAS placement and the delivery route. `algorithms.pdf` is the compiled deck.

```bash
cd slides
make             # build algorithms.pdf (latexmk; rebuilds only when algorithms.tex changed)
make watch       # rebuild on every save
make clean       # remove LaTeX aux files, keep the PDF
make distclean   # remove aux files and the PDF
```

| # | Slide | Content |
|---|---|---|
| 1 | QUBO formulation and solvers | the QUBO; classical ILP and TSP (Held–Karp), quantum QAOA and BF-DCQO: full name, base paper, O() time |
| 2 | QAOA vs BF-DCQO | QAOA tunes its angles with a classical optimiser; BF-DCQO follows a fixed counterdiabatic sweep and feeds back measured bias fields |

Paper names on the slides are clickable links; the DOIs and arXiv ids are the ones in `docs/papers/README.md`, plus Held & Karp 1962. The medium-tier numbers on slide 2 come from `docs/methods_overview.md`. Update the deck when it changes.
