"""BF-DCQO over many seeds, with the cost counted in shots and compared with random sampling at equal shots.

The single-seed BF-DCQO results (src.quantum.qiskit.bfdcqo) quote the last round's P(opt), which is
measured after the bias field has already locked onto the incumbent. The fair questions are how many
shots the loop needs before S* first appears, how many it uses in total before it stops, and whether
blind sampling with the same number of shots would also have found S*. This runs the loop (with and
without the CD step) for SEEDS seeds per tier, with the same defaults as bfdcqo.py and its stopping
rule (--stop), and reports per seed and as a summary:

    first_round           round in which S* first appears among the shots (None: never before the stop)
    shots_until_seen      first_round x shots (round granularity, so an upper bound)
    stop_round, shots_used   when the loop stops (bias field repeats, or --rounds), and shots drawn by then
    answer_is_opt         the run's answer (lowest-energy shot) is S*
    p_random_valid        P(a uniformly random valid set hits S* at least once in shots_used draws)
    p_random_bits         the same for uniformly random bitstrings (what the penalty encoding samples from)

The seed only changes the shot sampling (the state is an exact statevector), but through the bias
field that changes the whole trajectory.

Usage (from the repository root):
    python -m src.quantum.qiskit.bfdcqo_seeds                 # small and medium, seeds 0-9, CD and no CD (~5 min)
    python -m src.quantum.qiskit.bfdcqo_seeds --tier medium --seeds 20

Writes results/quantum/bfdcqo_seeds_<variant>.csv (one row per run), bfdcqo_seeds_summary_<variant>.csv
(one row per tier x CD) and bfdcqo_seeds_<variant>.json (every parameter).
"""
import argparse
import contextlib
import io
import json
from argparse import Namespace
from math import comb

import numpy as np
import pandas as pd

from src.core.instance import DEFAULT_VARIANT, load
from src.core.paths import RESULTS
from src.quantum.qiskit.bfdcqo import solve

DEFAULTS = dict(lam=None, beta=0.0, hx=0.25, n_trot=3, rounds=10, alpha=0.1, shots=1024, stop=True,
                three_body=False)  # the bfdcqo.py defaults, with --stop


def run(tier, variant, seeds, cd):
    inst = load(tier, variant)
    C = comb(inst.n, inst.p)
    rows = []
    for seed in seeds:
        args = Namespace(**DEFAULTS, seed=seed, no_cd=not cd)
        with contextlib.redirect_stdout(io.StringIO()):
            out = solve(args, inst)
        a, last = out["answer"], out["round_results"][-1]
        used = a["shots_used"]
        rows.append(dict(tier=tier, n=inst.n, p=inst.p, feasible_sets=C, cd=cd, seed=seed,
                         first_round=out["first_round_opt_in_shots"], shots_until_seen=out["shots_until_opt_seen"],
                         stop_round=a["stop_round"], shots_used=used, answer_is_opt=a["is_target"],
                         answer_ratio=a["F"] / out["F_opt"] if a["feasible"] else np.nan,
                         p_opt_last_round=last["p_opt"], p_feasible_last_round=last["p_feasible"],
                         p_random_valid=1 - (1 - 1 / C) ** used, p_random_bits=1 - (1 - 2.0 ** -inst.n) ** used))
        print(f"{tier} {'CD' if cd else 'no CD'} seed {seed}: S* first seen in round {rows[-1]['first_round']}, "
              f"stop {a['stop_round']}, answer = S*: {a['is_target']}")
    return rows


def summarise(df):
    def q(s, x):
        s = s.dropna()
        return float(np.percentile(s, x)) if len(s) else np.nan
    out = []
    for (tier, cd), g in df.groupby(["tier", "cd"], sort=False):
        seen = g.shots_until_seen.astype(float)
        out.append(dict(tier=tier, cd=cd, seeds=len(g), feasible_sets=int(g.feasible_sets.iloc[0]),
                        answer_is_opt=int(g.answer_is_opt.sum()), opt_seen=int(seen.notna().sum()),
                        shots_until_seen_median=q(seen, 50), shots_until_seen_p25=q(seen, 25),
                        shots_until_seen_p75=q(seen, 75), shots_used_median=float(g.shots_used.median()),
                        shots_used_over_feasible_sets=float(g.shots_used.median() / g.feasible_sets.iloc[0]),
                        p_opt_last_round_median=float(g.p_opt_last_round.median()),
                        p_random_valid_same_shots=float(g.p_random_valid.median()),
                        p_random_bits_same_shots=float(g.p_random_bits.median())))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--seeds", type=int, default=10, help="seeds 0 .. seeds-1")
    args = ap.parse_args()
    seeds = list(range(args.seeds))
    rows = [r for tier in args.tier for cd in (True, False) for r in run(tier, args.variant, seeds, cd)]
    df = pd.DataFrame(rows)
    summary = summarise(df)
    out = RESULTS / "quantum"
    df.to_csv(out / f"bfdcqo_seeds_{args.variant}.csv", index=False)
    summary.round(5).to_csv(out / f"bfdcqo_seeds_summary_{args.variant}.csv", index=False)
    (out / f"bfdcqo_seeds_{args.variant}.json").write_text(json.dumps(
        dict(variant=args.variant, tiers=args.tier, seeds=seeds, **DEFAULTS,
             note="bfdcqo.py defaults with --stop; seed s draws round r's shots with seed s + r"), indent=1))
    pd.set_option("display.width", 220)
    print(summary.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
