# Makefile for single-cell & spatial multi-omics demo
# Usage:  make install   # install python deps into current env
#         make scrna     # run scRNA-seq preprocessing + clustering
#         make spatial   # run spatial (Visium) analysis
#         make cite      # run CITE-seq (RNA + protein) with totalVI
#         make atac      # run scRNA + scATAC integration with multiVI
#         make figs      # run the two lightweight (no-GPU) modules
#         make all       # install + figs

PY := python
SRC := src/python

.PHONY: help install scrna spatial cite atac figs all clean

help:
	@echo "Targets: install scrna spatial cite atac figs all clean"

install:
	pip install -r requirements.txt

scrna:
	$(PY) $(SRC)/01_scrna_preprocess.py

spatial:
	$(PY) $(SRC)/04_spatial.py

cite:
	$(PY) $(SRC)/02_cite_seq.py

atac:
	$(PY) $(SRC)/03_scrna_atac.py

figs: scrna spatial

all: install figs

clean:
	rm -rf results/figures/*.png results/figures/*.pdf .venv
