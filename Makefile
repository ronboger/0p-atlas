PYTHON ?= python3
CC ?= gcc
CXX ?= g++
CFLAGS ?= -O3 -fPIC -shared
CXXFLAGS ?= -O3 -std=c++17 -pthread

.PHONY: run test scan_pdb_titles fast_star_msa build_incoming_domain_edges clean

run:
	./scripts/run_atlas.sh

test:
	$(PYTHON) tests/test_atlas.py

scan_pdb_titles: bin/scan_pdb_titles

fast_star_msa: bin/libfast_star_msa.so

build_incoming_domain_edges: bin/build_incoming_domain_edges

bin/scan_pdb_titles: tools/build_pdb_titles.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/libfast_star_msa.so: tools/fast_star_msa.c
	mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

bin/build_incoming_domain_edges: tools/build_incoming_domain_edges.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -rf bin cache/wire __pycache__ tests/__pycache__ tools/__pycache__
