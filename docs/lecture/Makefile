# RANS_Solver 技術資料 ビルド（LuaLaTeX + solver-doc.sty）
# make           → Python 図版生成 + LuaLaTeX + BibTeX → main.pdf
# make figures   → Python 図版のみ再生成
# make clean     → 中間生成物を削除
# make distclean → 生成 PDF・図版も削除

TEX   = lualatex
BIB   = bibtex
PY    = uv run --with matplotlib --with numpy python
SHELL = /bin/bash

FIGURES = figures/fig_reynolds_favre.pdf \
          figures/fig_boundary_layer_wall.pdf \
          figures/fig_turb_functions.pdf \
          figures/fig_muscl_limiters.pdf \
          figures/fig_slau_lowmach.pdf \
          figures/fig_solver_convergence.pdf \
          figures/fig_verification_mms_blasius.pdf

SOURCES = main.tex solver-doc.sty reference.bib \
          $(wildcard chapters/*.tex) \
          $(wildcard figures/tikz_*.tex) \
          $(wildcard figures/*.py)

.PHONY: all figures bib clean-aux clean distclean

all: figures
	$(TEX) -interaction=nonstopmode main.tex
	$(BIB) main
	$(TEX) -interaction=nonstopmode main.tex
	$(TEX) -interaction=nonstopmode main.tex

figures: $(FIGURES)

figures/%.pdf: figures/%.py
	$(PY) $<

bib: main.aux
	$(BIB) main

clean-aux:
	rm -f main.aux main.log main.out main.toc main.lof main.lot main.bbl main.blg main.run.xml main.fls main.fdb_latexmk

clean: clean-aux

distclean: clean
	rm -f main.pdf $(FIGURES)
