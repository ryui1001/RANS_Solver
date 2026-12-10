# RANS ソルバー講義ノート（デモ）ビルド
# make          → PDF 生成
# make clean    → 中間生成物を削除
# make figures  → 図だけ再生成（asy + python）
# make distclean → 生成 PDF も削除

TEX    = xelatex
ASY    = asy
PY     = uv run --with matplotlib --with numpy python
SHELL  = /bin/bash

FIGURES = figures/control_volume.pdf \
          figures/fig_blasius_convergence.pdf

SOURCES = main.tex reference.bib $(wildcard chapters/*.tex) $(wildcard figures/*.asy) $(wildcard figures/*.py)

.PHONY: all clean distclean figures bib clean-aux

all: figures
	$(TEX) -interaction=nonstopmode main.tex
	$(TEX) -interaction=nonstopmode main.tex
	bibtex main
	$(TEX) -interaction=nonstopmode main.tex
	$(TEX) -interaction=nonstopmode main.tex

figures: $(FIGURES)

figures/control_volume.pdf: figures/control_volume.asy
	$(ASY) -f pdf figures/control_volume.asy

figures/fig_blasius_convergence.pdf: figures/fig_blasius_convergence.py
	$(PY) figures/fig_blasius_convergence.py

bib: main.aux
	$(TEX) -interaction=nonstopmode main.tex
	$(TEX) -interaction=nonstopmode main.tex
	bibtex main

main.log: $(SOURCES)
	$(TEX) -interaction=nonstopmode main.tex

clean-aux:
	rm -f main.aux main.log main.out main.toc main.lof main.lot main.bbl main.blg main.run.xml main.fls main.fdb_latexmk *.aux *.log *.out *.toc *.lof *.lot *.bbl *.blg *.run.xml *.fls *.fdb_latexmk

clean: clean-aux

distclean: clean
	rm -f main.pdf

.PHONY: clean-aux
