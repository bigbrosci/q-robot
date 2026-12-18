#!/usr/bin/env bash
# The TS image is the HIGHEST-energy image.  The old lexical
# "sort -k 2 | head -n 1" only returned it when all negative energies had the
# same number of digits; a numeric sort (-g) does not depend on that.
"$(dirname "${BASH_SOURCE[0]}")/liste.sh" | awk 'NF >= 2' | sort -g -k 2 | tail -n 1 | awk '{print $1}'
