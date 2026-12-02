# Build the slide deck. Run `make` from this folder.
#   make           build algorithms.pdf
#   make watch     rebuild on every save
#   make clean     remove LaTeX aux files, keep the PDF
#   make distclean remove aux files and the PDF

DECK    := algorithms
LATEXMK := latexmk -pdf -interaction=nonstopmode -halt-on-error

.PHONY: all watch clean distclean

all: $(DECK).pdf

$(DECK).pdf: $(DECK).tex
	$(LATEXMK) $(DECK).tex

watch:
	$(LATEXMK) -pvc $(DECK).tex

clean:
	latexmk -c $(DECK).tex
	rm -f $(DECK).nav $(DECK).snm

distclean: clean
	latexmk -C $(DECK).tex
