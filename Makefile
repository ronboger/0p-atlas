PYTHON ?= python3
CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -pthread

.PHONY: run test scan_pdb_titles clean

run:
	./scripts/run_atlas.sh

test:
	$(PYTHON) tests/test_atlas.py

scan_pdb_titles: bin/scan_pdb_titles

bin/scan_pdb_titles: tools/build_pdb_titles.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -rf bin cache/wire __pycache__ tests/__pycache__ tools/__pycache__
