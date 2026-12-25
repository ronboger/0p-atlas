PYTHON ?= python3
CC ?= gcc
CXX ?= g++
CFLAGS ?= -O3 -fPIC -shared
CXXFLAGS ?= -O3 -std=c++17 -pthread

.PHONY: run test native scan_pdb_titles fast_star_msa fast_ca_feat fast_superpose build_incoming_domain_edges build_neighbor_browse clean

run:
	./scripts/run_atlas.sh

test:
	$(PYTHON) tests/test_atlas.py

native: scan_pdb_titles fast_star_msa fast_ca_feat fast_superpose build_incoming_domain_edges build_neighbor_browse

scan_pdb_titles: bin/scan_pdb_titles

fast_star_msa: bin/libfast_star_msa.so

fast_ca_feat: bin/libfast_ca_feat.so

fast_superpose: bin/libfast_superpose.so

build_neighbor_browse: bin/build_neighbor_browse

build_incoming_domain_edges: bin/build_incoming_domain_edges

bin/scan_pdb_titles: tools/build_pdb_titles.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/libfast_star_msa.so: tools/fast_star_msa.c
	mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

# No fused multiply-add: the output must match the stored feature files bit for bit.
bin/libfast_ca_feat.so: tools/fast_ca_feat.c
	mkdir -p bin
	$(CC) $(CFLAGS) -ffp-contract=off -o $@ $< -lm

bin/libfast_superpose.so: tools/fast_superpose.c
	mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

bin/build_incoming_domain_edges: tools/build_incoming_domain_edges.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

bin/build_neighbor_browse: tools/build_neighbor_browse.cpp
	mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -rf bin cache/wire __pycache__ tests/__pycache__ tools/__pycache__
