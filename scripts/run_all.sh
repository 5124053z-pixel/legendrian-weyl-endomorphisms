#!/bin/sh
# Reproduces the table of Section 5 of the paper (nine curves). Python 3 with sympy. About one hour in total.
set -e
cd "$(dirname "$0")"
run() { echo "=== $*"; python solve_h.py "$@" | cut -c1-300; python -u check_commutators.py "$@" | grep -E 'kappa|\[F|ALL SIX' | cut -c1-300; }
run n3 5 9
run n4even 8 14
run n4odd 8 14
run n5a 11 19
run n5odd 11 19
run n6a 14 24
run n5b 11 19 1
run fam_5_1 11 19 1
run fam_7_2 24 14 2
for m in n3 n4odd n5a; do echo "=== frame $m"; python check_frame.py $m; done
