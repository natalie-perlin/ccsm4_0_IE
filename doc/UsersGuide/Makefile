LATEX       := latex
MAKEINDEX   := makeindex
DVIPS       := dvips
PDFLATEX    := pdflatex
LATEX2HTML  := latex2html
#LATEX2HTML := latex2html -split +1 -show_section_numbers

DOC         := UsersGuide
VPATH       := .
TEX         := $(wildcard $(addsuffix /*.tex , $(VPATH)))

# The title page for the Appendix, used to create the short version of the
# PostScript document.
APPTITLEPAGE := 20

.SUFFIXES :
.SUFFIXES : .tex .dvi .ps .pdf .html

.tex.dvi:
	$(LATEX) $<
	$(LATEX) $<
	$(MAKEINDEX) $*.idx
	$(LATEX) $<
	$(LATEX) $<

.dvi.ps:
	$(DVIPS) -o $@ $<

.tex.pdf:
	$(PDFLATEX) $<

.tex.html:
	$(LATEX2HTML) $<

$(DOC): $(DOC).ps $(DOC).pdf $(DOC)/$(DOC).html

$(DOC)/$(DOC).html: $(TEX)
	latex2html -white -toc_depth 5 -split 4 -show_section_numbers \
           -address "<A HREF="mailto:csm@ucar.edu">csm@ucar.edu</A>" \
	   $(DOC).tex

$(DOC).dvi: $(TEX)

$(DOC).ps: $(DOC).dvi

# Make these appear to depend upon the DVI file so that all the auxiliary files
# for the table of contents and the index are updated before they are created.

$(DOC)/$(DOC).html: $(DOC).dvi

$(DOC).pdf : $(DOC).dvi 

all: $(DOC).dvi $(DOC).ps $(DOC).pdf $(DOC)/$(DOC).html

dvi: $(DOC).dvi

pdf: $(DOC).pdf

html: $(DOC)/$(DOC).html

clean:
	rm -f $(DOC).aux $(DOC).bbl $(DOC).blg $(DOC).idx $(DOC).ilg $(DOC).ind $(DOC).lof $(DOC).log $(DOC).lot $(DOC).out $(DOC).toc texput.log
	rm $(DOC).dvi $(DOC).ps $(DOC).pdf
	rm -rf $(DOC)

