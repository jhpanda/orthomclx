PYTHON ?= python3
CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
OPENMP_CFLAGS ?=
else
OPENMP_CFLAGS ?= -fopenmp
endif
MCL_CFLAGS ?= -O3 -DNDEBUG -D_THREAD_SAFE -fcommon

.PHONY: all clean test build-cli build-parse-blast-compiled build-similarity-indexes build-reciprocal-edges build-indexed-orthologs build-indexed-inparalogs build-indexed-coorthologs build-indexed-rbh build-cat-edges build-write-mcl-tab build-select-group-representatives build-group-edges-from-blast build-group-edges-from-compiled build-orthomclx-accumulate-edges build-mcl build-mcxload

all: build/orthomclx build/parse_blast_compiled build/build_similarity_indexes build/build_reciprocal_edges build/indexed_orthologs build/indexed_inparalogs build/indexed_coorthologs build/indexed_rbh build/orthomclx_cat_edges build/orthomclx_write_mcl_tab build/select_group_representatives build/build_group_edges_from_blast build/build_group_edges_from_compiled build/orthomclx_accumulate_edges build/mcl build/mcxload

build/orthomclx: src/orthomcl/cli.py
	mkdir -p build
	printf '%s\n' '#!/usr/bin/env bash' 'set -euo pipefail' 'ROOT=$$(cd "$$(dirname "$$0")/.." && pwd)' 'export PYTHONPATH="$$ROOT/src$${PYTHONPATH:+:$$PYTHONPATH}"' 'exec "$(PYTHON)" -m orthomcl.cli "$$@"' > $@
	chmod +x $@

build-cli: build/orthomclx

build/parse_blast_compiled: src/c/parse_blast_compiled.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-parse-blast-compiled: build/parse_blast_compiled

build/build_similarity_indexes: src/c/build_similarity_indexes.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-similarity-indexes: build/build_similarity_indexes

build/build_reciprocal_edges: src/c/build_reciprocal_edges.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-reciprocal-edges: build/build_reciprocal_edges

build/indexed_orthologs: src/c/indexed_orthologs.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-indexed-orthologs: build/indexed_orthologs

build/indexed_inparalogs: src/c/indexed_inparalogs.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-indexed-inparalogs: build/indexed_inparalogs

build/indexed_coorthologs: src/c/indexed_coorthologs.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-indexed-coorthologs: build/indexed_coorthologs

build/indexed_rbh: src/c/indexed_rbh.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-indexed-rbh: build/indexed_rbh

build/orthomclx_cat_edges: src/c/orthomclx_cat_edges.c
	mkdir -p build
	$(CC) $(CFLAGS) $< -o $@

build-cat-edges: build/orthomclx_cat_edges

build/orthomclx_write_mcl_tab: src/c/orthomclx_write_mcl_tab.c
	mkdir -p build
	$(CC) $(CFLAGS) $< -o $@

build-write-mcl-tab: build/orthomclx_write_mcl_tab

build/select_group_representatives: src/c/select_group_representatives.c
	mkdir -p build
	$(CC) $(CFLAGS) $< -lm -o $@

build-select-group-representatives: build/select_group_representatives

build/build_group_edges_from_blast: src/c/build_group_edges_from_blast.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-group-edges-from-blast: build/build_group_edges_from_blast

build/build_group_edges_from_compiled: src/c/build_group_edges_from_compiled.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-group-edges-from-compiled: build/build_group_edges_from_compiled

build/orthomclx_accumulate_edges: src/c/orthomclx_accumulate_edges.c
	mkdir -p build
	$(CC) $(CFLAGS) $(OPENMP_CFLAGS) $< -lm $(OPENMP_CFLAGS) -o $@

build-orthomclx-accumulate-edges: build/orthomclx_accumulate_edges

build/mcl: src/mcl/configure
	mkdir -p build
	@if [ ! -x src/mcl/configure ]; then \
		echo "No vendored MCL source found in src/mcl."; \
		echo "Place the upstream MCL source tree in src/mcl/ and rerun make build-mcl."; \
		exit 1; \
	fi
	@echo "Reconfiguring vendored MCL for the current machine"
	@if [ -f src/mcl/Makefile ]; then $(MAKE) -C src/mcl distclean >/dev/null 2>&1 || true; fi
	@cd src/mcl && build_triplet=$$(sh autofoo/config.guess 2>/dev/null || true); \
		case "$$build_triplet" in ""|-*) \
			case "$(UNAME_S)" in \
				Darwin) build_triplet="x86_64-apple-darwin" ;; \
				*) build_triplet="x86_64-pc-linux-gnu" ;; \
			esac ;; \
		esac; \
		CFLAGS="$(MCL_CFLAGS)" ./configure --build="$$build_triplet"
	@$(MAKE) -C src/mcl/util CFLAGS="$(MCL_CFLAGS)" libutil.a
	@$(MAKE) -C src/mcl/src/clew CFLAGS="$(MCL_CFLAGS)" libclew.a
	@$(MAKE) -C src/mcl/src/mcl CFLAGS="$(MCL_CFLAGS)" libmcl.a
	@$(MAKE) -C src/mcl/src/gryphon CFLAGS="$(MCL_CFLAGS)" libgryphon.a
	@$(MAKE) -C src/mcl/src/impala CFLAGS="$(MCL_CFLAGS)" libimpala.a
	@$(MAKE) -C src/mcl/src/shmcl CFLAGS="$(MCL_CFLAGS)" mcl
	@$(MAKE) -C src/mcl/src/shmx CFLAGS="$(MCL_CFLAGS)" mcxload
	@if [ -x src/mcl/src/shmcl/mcl ]; then cp src/mcl/src/shmcl/mcl build/mcl; \
	elif [ -x src/mcl/bin/mcl ]; then cp src/mcl/bin/mcl build/mcl; \
	elif [ -x src/mcl/mcl ]; then cp src/mcl/mcl build/mcl; \
	else echo "Built src/mcl but could not find the mcl executable."; exit 1; fi
	@if [ -x src/mcl/src/shmx/mcxload ]; then cp src/mcl/src/shmx/mcxload build/mcxload; \
	elif [ -x src/mcl/bin/mcxload ]; then cp src/mcl/bin/mcxload build/mcxload; \
	elif [ -x src/mcl/mcxload ]; then cp src/mcl/mcxload build/mcxload; \
	else echo "Built src/mcl but could not find the mcxload executable."; exit 1; fi

build-mcl: build/mcl

build/mcxload: build/mcl
	@if [ ! -x build/mcxload ]; then \
		echo "Rebuilding vendored MCL to produce build/mcxload."; \
		$(MAKE) -B build/mcl; \
	fi

build-mcxload: build/mcxload

test:
	$(PYTHON) -m unittest discover -s tests -v

clean:
	rm -rf build tmp/compat
