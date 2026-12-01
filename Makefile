# PrinTE build and check targets. Nothing here needs root.

# The mutator goes in bin/ of this checkout unless PREFIX is given on the make command
# line. A PREFIX in the environment is ignored, so it cannot move the build, or what
# `make clean` removes, outside the checkout.
PREFIX  := $(CURDIR)
BIN     := $(PREFIX)/bin
MUTATOR := $(BIN)/ltr_mutator
SRC     := src/printe/cpp/ltr_mutator.cpp
SHELL_SCRIPTS := PrinTE.sh scripts/*.sh conda/build.sh containers/*.sh nf/bin/* \
                 examples/arabidopsis/*.sh examples/arabidopsis/steps/*.sh
VERSION := $(shell sed -n 's/^__version__ = "\(.*\)"/\1/p' src/printe/__init__.py)

UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
  # macOS compilers have no OpenMP library of their own. Use the active conda
  # environment's (llvm-openmp, which environment.yml brings in on macOS), else
  # Homebrew's libomp. A static libomp.a is linked in when there is one; otherwise the
  # binary loads libomp.dylib from the prefix it was built against.
  ifneq ($(wildcard $(CONDA_PREFIX)/include/omp.h),)
    OMP_PREFIX ?= $(CONDA_PREFIX)
  else
    OMP_PREFIX ?= $(shell brew --prefix libomp 2>/dev/null)
  endif
  CXX        ?= clang++
  OMPFLAGS   := -Xpreprocessor -fopenmp -I$(OMP_PREFIX)/include
  OMPLIBS    := $(if $(wildcard $(OMP_PREFIX)/lib/libomp.a),$(OMP_PREFIX)/lib/libomp.a,-L$(OMP_PREFIX)/lib -lomp -Wl,-rpath,$(OMP_PREFIX)/lib)
else
  CXX      ?= g++
  OMPFLAGS := -fopenmp
  OMPLIBS  :=
endif

.PHONY: all ltr-mutator test test-fast lint check-release fetch-data docker apptainer clean help

help:
	@echo "PrinTE $(VERSION)"
	@echo "  make ltr-mutator   build the point-mutation binary into $(BIN)"
	@echo "  make test          run the full test suite"
	@echo "  make test-fast     skip the end-to-end tests"
	@echo "  make lint          ruff + shellcheck"
	@echo "  make check-release check that every image, tag and file the docs pin exists"
	@echo "  make fetch-data    download the optional LTR-RT exemplar database into data/"
	@echo "  make docker        build the container image"
	@echo "  make apptainer     build a .sif from the published image"
	@echo "  make clean         remove build output and caches"

all: ltr-mutator

ltr-mutator: $(MUTATOR)

# Built under a temporary name and renamed into place, so runs that share the binary and
# build it at the same time never execute one that is still being written.
$(MUTATOR): $(SRC)
	@mkdir -p $(dir $@)
ifeq ($(UNAME),Darwin)
	@test -f "$(OMP_PREFIX)/include/omp.h" || { echo "OpenMP (libomp) not found. Activate PrinTE's conda environment, which includes it, or run: brew install libomp"; exit 1; }
endif
	$(CXX) -std=c++17 -O3 $(OMPFLAGS) $< -o $@.tmp$$$$ $(OMPLIBS) && mv -f $@.tmp$$$$ $@

test: ltr-mutator
	PYTHONPATH=src python -m pytest tests -v

test-fast: ltr-mutator
	PYTHONPATH=src python -m pytest tests -v -m "not slow"

lint:
	ruff check src tests
	shellcheck -S warning -x $(SHELL_SCRIPTS)

check-release:
	python3 scripts/check_release_refs.py

# Next to the bundled libraries, where printe.paths looks. The database is attached to
# the v1.0.0 release only (38,009,345 bytes). It is downloaded beside the target and
# kept only if its checksum matches, so a failed or partial download never replaces it.
LTRDB_URL    := https://github.com/cwb14/PrinTE/releases/download/v1.0.0/ltr-db.fa.gz
LTRDB_SHA256 := 6d653594ca08c78b3433d940bdd47c36e3fdd335352daecdb5a77c9c10cfa91e
SHA256SUM    := $(shell command -v sha256sum 2>/dev/null || \
                  { command -v shasum > /dev/null 2>&1 && echo shasum -a 256; })
fetch-data:
	@test -n "$(SHA256SUM)" || { \
	  echo "Error: fetch-data checks the download with sha256sum or shasum, and neither is on PATH." >&2; \
	  exit 1; }
	curl -fsSL -o data/ltr-db.fa.gz.part $(LTRDB_URL) || { rm -f data/ltr-db.fa.gz.part; exit 1; }
	@echo "$(LTRDB_SHA256)  data/ltr-db.fa.gz.part" | $(SHA256SUM) -c - > /dev/null 2>&1 || { \
	  rm -f data/ltr-db.fa.gz.part; \
	  echo "Error: the download from $(LTRDB_URL) failed its checksum; nothing was kept." >&2; \
	  exit 1; }
	mv -f data/ltr-db.fa.gz.part data/ltr-db.fa.gz
	@echo "Fetched data/ltr-db.fa.gz"

docker:
	docker build -t printe:$(VERSION) -t printe:latest .

apptainer:
	apptainer build --build-arg VERSION=$(VERSION) printe_$(VERSION).sif containers/printe.def

clean:
	rm -f $(MUTATOR)
	rmdir $(BIN) 2>/dev/null || true
	rm -rf build dist src/*.egg-info .pytest_cache .ruff_cache
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
