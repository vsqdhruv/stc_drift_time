# Makefile
#   make        build both fitters
#   make run    fit onetrack.raw and manytracks.raw, then run ROOT analysis
#   make clean  remove binaries and fits.txt (keeps plots and results)
#   make reset  runs clean, then removes plots and results as well
# raw data files (onetrack.raw, manytracks.raw) must be in this directory.

SHELL    := /bin/bash
CXX      ?= g++
# CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra
CXXFLAGS ?= -O2
ROOT     ?= root -l -b -q

BINS = onetrack_fitter manytrack_fitter

.PHONY: all run onetrack manytracks analysis clean reset

all: $(BINS)

%: %.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

run: onetrack analysis

onetrack: onetrack_fitter
	./onetrack_fitter onetrack.raw | tee onetrack_result.txt

fits.txt: manytrack_fitter manytracks.raw
	time ./manytrack_fitter manytracks.raw > fits.txt

manytracks: fits.txt

analysis: fits.txt
	$(ROOT) 'explore.C("fits.txt")'
	$(ROOT) 'analyse.C("fits.txt")'

clean:
	rm -f $(BINS) fits.txt

reset: clean
	rm -f onetrack_result.txt results.txt
