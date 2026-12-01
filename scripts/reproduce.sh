#!/usr/bin/env bash
# Reproduce the results of Team 4, Challenge 2, from the repository root.
#
#   bash scripts/reproduce.sh            # quick: tests and consistency checks (~1 min, no data needed)
#   bash scripts/reproduce.sh results    # + rebuild the model and every table and figure that takes minutes (needs data/)
#   bash scripts/reproduce.sh full       # + every QAOA and BF-DCQO experiment (hours)
#
# Needs: pip install -r requirements.txt; for "results" and "full", the organiser data in data/ (data/read-data.md).
# Every step is a module run from the root (python -m src.<package>.<module>); outputs go to results/ and figures/.
# Seeds are fixed, so the committed results should come back unchanged (check with git status afterwards).
set -euo pipefail
MODE="${1:-quick}"
PY="${PYTHON:-python}"
run() { echo; echo ">>> $*"; "$PY" -m "$@"; }

# ---------------------------------------------------------------- quick
run pytest -q                                   # tests/: model, scoring, encodings, solvers, committed results
run src.quantum.check                           # energy table, F(S*), XY mixer keeps sum x = p, Aer == Ket
[ "$MODE" = quick ] && { echo; echo "quick checks passed"; exit 0; }

# ---------------------------------------------------------------- results (minutes)
[ -f data/hexagons.csv ] || { echo "data/ is missing: see data/read-data.md"; exit 1; }
run src.exploration.eda                         # figures/eda/
run src.exploration.network 30                  # figures/network/
run src.model.build                             # results/network/<tier>/cutoff30_income/ (default weights)
run src.model.build --weights insecure          # sensitivity weightings
run src.model.build --weights plan
run src.model.build --weights pop
run src.model.build --access decay --tau 20
run src.model.check                             # encoding_report.csv, reference_optima.csv
run src.classical.run                           # exact solvers, lambda sweep
run src.classical.report 10000
run src.classical.tsp                           # exact delivery route
run src.classical.route_map                     # final plan maps
run src.classical.robustness                    # every weighting's plan under every other
run src.classical.tradeoff --tier small medium all47   # coverage vs route Pareto front
run src.classical.vrp                           # fleet routing, OR-Tools (~5 min, deterministic)
run src.quantum.qiskit.decompose                       # all 47 CRAS by Planning Area (~30 s)
run src.quantum.decompose_figure
run src.quantum.qiskit.vrp_bfdcqo                      # BF-DCQO on 4-stop windows of each truck route (~1 min)
run src.quantum.compare                         # quantum vs classical table (uses the committed quantum runs)
run src.quantum.qiskit.hardware                        # compiled CX and depth for all-to-all and heavy-hex (~2 s)
run src.quantum.pitch_figures                          # scaling_overview, hardware and greedy_fails figures
[ "$MODE" = results ] && { echo; echo "results rebuilt"; exit 0; }

# ---------------------------------------------------------------- full (hours): the main quantum experiments
# (parameter sweeps such as the beta points, penalty scales and route windows of other plans are listed in src/quantum/README.md)
ANG=results/quantum/small/cutoff30_income
run src.quantum.qiskit.qaoa --tier small --mixer x  --depth 5
run src.quantum.qiskit.qaoa --tier small --mixer xy --depth 5
run src.quantum.qiskit.qaoa --tier medium --mixer xy --depth 4 --maxiter 120 --refine --angles $ANG/qaoa_xy_gibbs.json
run src.quantum.qiskit.qaoa --tier medium --mixer x  --depth 4 --maxiter 120 --refine --angles $ANG/qaoa_x_gibbs.json
for t in n12 n16 n20; do
  run src.quantum.qiskit.qaoa --tier $t --mixer x --depth 3 --refine --maxiter 120 --angles $ANG/qaoa_x_gibbs.json --tag _reopt
done
run src.quantum.qiskit.scaling                         # n06-n22, transferred angles
run src.quantum.figures
run src.quantum.qiskit.bfdcqo                          # small, medium
run src.quantum.qiskit.bfdcqo --no-cd
run src.quantum.qiskit.bfdcqo --three-body
run src.quantum.qiskit.bfdcqo --tier n22
run src.quantum.qiskit.decompose --no-cd
run src.quantum.qiskit.decompose --three-body
for s in 1 2 3 4; do run src.quantum.qiskit.decompose --seed $s --tag _s$s; done
for k in 4 auto; do                                # where greedy fails: p = 7-8 on two sensitivity weightings
  run src.quantum.qiskit.decompose --variant cutoff30_insecure --p 7 --keep $k
  run src.quantum.qiskit.decompose --variant cutoff30_insecure --p 8 --keep $k
  run src.quantum.qiskit.decompose --variant cutoff30_plan --p 8 --keep $k
done
for s in 1 2 3 4; do for vp in "cutoff30_insecure 7" "cutoff30_insecure 8" "cutoff30_plan 8"; do
  set -- $vp; run src.quantum.qiskit.decompose --variant $1 --p $2 --keep auto --seed $s --tag _s$s
done; done
run src.quantum.greedy_fails_benchmark            # greedy vs SA (20/200/1,000 sweeps) vs decomposition seeds
run src.quantum.qiskit.route_tuning                       # h_x x penalty x seeds for the route BF-DCQO (~30 min)
run src.quantum.qiskit.tsp_qaoa
run src.quantum.qiskit.tsp_qaoa --mixer perm
run src.quantum.qiskit.tsp_bfdcqo
run src.quantum.qiskit.tsp_bfdcqo --no-cd
run src.quantum.qiskit.pareto
run src.quantum.tradeoff_figure
run src.quantum.compare
echo; echo "full reproduction done"
