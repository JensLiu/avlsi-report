# Build the slides with latexmk
SLIDES  := main
LATEXMK := latexmk -pdf -interaction=nonstopmode

.PHONY: pdf watch clean distclean

pdf:
	$(LATEXMK) $(SLIDES).tex

# Rebuild automatically on every save
watch:
	$(LATEXMK) -pvc $(SLIDES).tex

# Remove auxiliary files, keep the PDF
clean:
	latexmk -c $(SLIDES).tex
	rm -f $(SLIDES).vrb $(SLIDES).nav $(SLIDES).snm

# Remove everything, including the PDF
distclean: clean
	latexmk -C $(SLIDES).tex
