#!/bin/bash
set -euo pipefail

# The mutator is compiled here rather than by PrinTE.sh at first run, so an installed
# package needs no compiler and no writable install prefix. CXXFLAGS and LDFLAGS carry
# the environment's include path and rpath (and libomp on macOS).
mkdir -p "${PREFIX}/bin"
# shellcheck disable=SC2086  # the flag variables hold several words
${CXX} ${CXXFLAGS:-} -std=c++17 -O3 -fopenmp src/printe/cpp/ltr_mutator.cpp \
  -o "${PREFIX}/bin/ltr_mutator" ${LDFLAGS:-}

${PYTHON} -m pip install . -vv --no-deps --no-build-isolation

# PrinTE.sh is installed to share/printe (pyproject data-files). The reference
# libraries and the R scripts go beside it, and activating the environment points
# PRINTE_DATA at the libraries, which is where printe.paths looks first.
mkdir -p "${PREFIX}/share/printe"
cp -R data R "${PREFIX}/share/printe/"
mkdir -p "${PREFIX}/etc/conda/activate.d" "${PREFIX}/etc/conda/deactivate.d"
# shellcheck disable=SC2016  # expanded when the environment is activated, not now
echo 'export PRINTE_DATA="${CONDA_PREFIX}/share/printe/data"' \
  > "${PREFIX}/etc/conda/activate.d/printe.sh"
echo 'unset PRINTE_DATA' > "${PREFIX}/etc/conda/deactivate.d/printe.sh"
