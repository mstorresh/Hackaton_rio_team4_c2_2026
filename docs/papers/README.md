# Literature for Challenge 2 (QUBO, QAOA, DCQO, classical baselines)

Metadata verified with OpenAlex (via Inciteful) on 2026-11-30. Open-access PDFs are kept locally in this folder but are not committed (see `.gitignore`); use the DOI / arXiv links below.
`[inference]` = our reading, not stated in the paper.

## A. DCQO: the engine behind Kipu's feature-extraction paper (suggested reading order)

1. **Cadavid et al. 2025, "Bias-field digitized counterdiabatic quantum optimization"**, PRR 7, L022010. DOI 10.1103/physrevresearch.7.l022010. Local: `cadavid2025biasfield.pdf` (6 pages, read in full).
   - Reference 16 of the feature-extraction paper (where α comes from).
   - Circuit: $H_i=-\sum_i\sigma^x_i$, initial state $|+\rangle^{\otimes N}$; problem $H_f=\sum_{i<j}J_{ij}\sigma^z_i\sigma^z_j+\sum_i h_i\sigma^z_i$.
   - First-order CD term: $A^{(1)}_\lambda=-2\alpha_1[\sum_i h_i\sigma^y_i+\sum_{i<j}J_{ij}(\sigma^y_i\sigma^z_j+\sigma^z_i\sigma^y_j)]$, i.e. $R_y$ gates and $YZ$/$ZY$ gates.
   - **Bias field**: the algorithm iterates; the measured $\langle\sigma^z_i\rangle$ of one run becomes the longitudinal field $h^b_i$ of the initial Hamiltonian of the next run. The new initial state is prepared with $R_y(\theta_i)$. **No classical optimizer** (not variational).
   - Results: 10–20 qubits, 10 iterations, $n_{trot}=3$, $\Delta t=0.1$: better scaling of ground-state success probability than DCQO; vs QAOA p=3 (COBYLA, 20 random initializations) up to 75× success probability at 20 qubits and 1.3× average approximation ratio. Hardware: IonQ 36 qubits (weighted MIS) and ibm_brisbane 100 qubits.
   - Exact α for the biased case: in the Supplemental Material (not downloaded).

2. **Cadavid et al. 2024, "Efficient DCQO algorithm within the impulse regime for portfolio optimization"**, PR Applied 22, 054037. DOI 10.1103/physrevapplied.22.054037. Local: `cadavid2024impulse.pdf` (arXiv 2308.15475).
   - Reference 12 of the feature-extraction paper. Defines the **impulse regime**: fast evolution where the CD term dominates, $H(t)\approx\dot\lambda A_\lambda$.
   - **Very close to our problem**: 20-asset portfolio, pick a subset under a cardinality constraint $\sum x_i\le B$, added as the penalty $\theta_3(\sum x_i-B)^2$ (Eq. 2). Replace "assets" with "CRAS" and the structure is almost the same `[inference]`.
   - Gives the **analytical formula for $\alpha_1$** (Eq. 7) for $H_i=-\sum X$ and an Ising $H_f$; derivation in Appendix A.
   - Schedule: $\lambda(t)=\sin^2[\frac{\pi}{2}\sin^2(\frac{\pi t}{2T})]$. Gates with angle < 0.1 are pruned.
   - Hybrid version h-DCQO: ansatz made of the CD term only, one parameter per term.
   - Reports a circuit-depth reduction of 2.5 to 40× vs QAOA and digitized adiabatic evolution; up to 20 qubits on IonQ.

3. **Romero et al. 2025, "Bias-field digitized counterdiabatic quantum algorithm for higher-order binary optimization"**, Commun. Phys. DOI 10.1038/s42005-025-02270-3. Local: `romero2025hubo.pdf` (abstract only read).
   - BF-DCQO for **HUBO with 3-body terms**, 156 qubits on IBM. Reports outperforming QAOA, quantum annealing, simulated annealing and Tabu search on the studied instances.
   - Relevant if our coverage objective needs $x_ix_jx_k$ terms (see modelling note below).

4. **Hegade, Chen, Solano 2022, "Digitized counterdiabatic quantum optimization"**, PRR 4, L042030. DOI 10.1103/physrevresearch.4.l042030. Local: `hegade2022dcqo.pdf`. The original DCQO (polynomial enhancement over finite-time adiabatic protocols).

Other DCQO papers found (no local PDF): DC-QAOA (Chandarana 2022, 10.1103/physrevresearch.4.013141), benchmarking hybrid DCQO with classical optimizers up to 28 qubits (Xu 2024, 10.1103/physrevresearch.6.013147), logistics scheduling (Dalal 2024, 10.1103/physrevapplied.22.064068). Gauge-potential theory: Sels & Polkovnikov 2017 (10.1073/pnas.1619826114), Claeys et al. 2019 (10.1103/physrevlett.123.090602).

## B. QAOA and constraints

5. **Farhi, Goldstone, Gutmann 2014, "A Quantum Approximate Optimization Algorithm"**, arXiv 1411.4028. Local: `farhi2014qaoa.pdf`. The original QAOA.
6. **Hadfield et al. 2019, "From the Quantum Approximate Optimization Algorithm to a Quantum Alternating Operator Ansatz"**, Algorithms 12, 34. DOI 10.3390/a12020034. Local: `hadfield2019qaoa_ansatz.pdf`.
   - Mixers that stay inside the feasible subspace (hard constraints). Key for "open exactly p sites" without a penalty: **XY mixer** (Hamming-weight preserving) + an initial state with Hamming weight p.
7. **He et al. 2023, "Alignment between initial state and mixer improves QAOA performance for constrained optimization"**, npj Quantum Inf. DOI 10.1038/s41534-023-00787-5. Local: `he2023alignment_xy.pdf`.
   - Best performance when the initial state is the ground state of the mixer. Constrained portfolio optimization (Hamming-weight constraint), QAOA with XY mixer on 32 trapped-ion qubits.
8. Review: Blekos et al. 2024, Physics Reports, DOI 10.1016/j.physrep.2024.03.002 (arXiv 2306.09198), no local PDF.

## C. QUBO and location science

9. **Lucas 2014, "Ising formulations of many NP problems"**, Front. Phys. DOI 10.3389/fphy.2014.00005. Local: `lucas2014ising.pdf`. Ising recipes (covering, TSP, etc.).
10. **Glover, Kochenberger, Du 2018, "A Tutorial on Formulating and Using QUBO Models"**, arXiv 1811.11538. Local: `glover2018qubo.pdf`. Penalties for constraints.
11. **Broesamle & Nickel 2026, "Quantum Optimization in Loc(Q)ation Science"**, arXiv 2602.10951. Local: `broesamle2026locqation.pdf` (Sec. 3.2 and 4 read). **Closest to our problem.**
    - **p-median** QUBO (Eq. 7): variables $y_i$ (open) and $x_{ij}$ (assign), with assignment, linking and $P(p-\sum y_i)^2$ penalties.
    - Penalty bound that guarantees equivalence between the QUBO and the integer program (Corollary 2: $P=\sum_{ij}d_jc_{ij}+1$).
    - **Scaling issue**: needs $|I||J|+|I|$ qubits; n=4 already takes 20 qubits. Their experiments stop at n=3–4.
    - Benchmark: Gurobi (exact), simulated annealing and Tabu (D-Wave implementations), QAOA p=1–3 and warm-start QAOA (Qiskit Aer, 8000 shots, COBYLA). Metrics: feasibility, objective ratio to optimum, frequency of sampling the best solution.
12. Gabbassov 2022, "Transit facility allocation: Hybrid quantum-classical optimization", PLoS ONE. DOI 10.1371/journal.pone.0274632. QUBO for transit-stop consolidation in Vancouver, with facility–demand interactions and competition between facilities.
13. Abbas et al. 2023, "Quantum Optimization: Potential, Challenges, and the Path Forward", DOI 10.2172/2229681. Proposes clear metrics for benchmarking against classical methods; names sustainability as an application domain.
14. **Kotil, Pelofske, Riedmüller, Egger, Eidenbenz, Koch, Woerner 2025, "Quantum Approximate Multi-Objective Optimization"**, Nature Computational Science, DOI 10.1038/s43588-025-00873-y, arXiv 2503.22797 (read in full). **The reference for our coverage vs delivery-route trade-off.**
    - Goal: approximate the Pareto front of multi-objective weighted MAXCUT (m = 3, 4 objectives, 42 nodes, unconstrained). Quality = hypervolume (HV) against a reference point, plus the number of non-dominated points.
    - Weighted-sum method (WSM): one QUBO $Q_c=\sum_i c_iQ_i$ per weight vector $c$ on the simplex. It only reaches **supported** Pareto points (on the convex hull); non-supported points need the ε-constraint method (constraints $f_j\ge\epsilon_j$) or exact multi-objective solvers (DPA-a, DCM).
    - Their algorithm: 5,000–20,000 random $c$ vectors, QAOA with **angles trained once** on a 27-qubit instance (JuliQAOA, p = 1–6) and **transferred without re-optimisation**, 5,000 shots each; keep the non-dominated samples. Low depth on purpose: diverse, unconverged samples can be Pareto optimal for the multi-objective problem, including non-supported points that no weighted sum reaches.
    - Results (m = 3): exact HV 43,471.7 (DPA-a 3.6 min, DCM 8 min; weights rounded to integers); ε-CM 43,471.2 after 167 min; plain WSM 43,088 with only 158 non-dominated points against 2,063. On ibm_fez (p = 4–6, assumed 10 kHz sampling) QAOA overtakes the ε-CM after 535–1,230 s. m = 4: DPA-a needs ~5.5 h; noise-free MPS simulation reaches the maximum HV first. Hardware time scaled by the estimated circuit fidelity matches the noise-free simulation.
    - Their conclusion also suggests treating constraints as extra objectives instead of tuning penalties.
    - For us `[inference]`: our β sweep is the WSM with m = 2, and it misses the non-supported plans C and D of the front (`src/classical/tradeoff.py`); the same transferred-angle QAOA sampling is tested in `src/quantum/qiskit/pareto.py`. Unlike their instances, ours is small enough to enumerate exactly in seconds, so it can show the mechanism, not a speed advantage.

## D. Classical baselines (found through the citation graph, not by keywords)

- **Hakimi 1964**, original p-median. DOI 10.1287/opre.12.3.450.
- **Toregas, Swain, ReVelle 1971**, location set covering (emergency services). DOI 10.1287/opre.19.6.1363.
- **Church & ReVelle 1974, "The Maximal Covering Location Problem"** (MCLP). DOI 10.1111/j.1435-5597.1974.tb00902.x. Maximize demand covered within a distance/time with p facilities: **exactly our "population within T minutes"**.
- **Teitz & Bart 1968**, interchange (vertex substitution) heuristic for the p-median. DOI 10.1287/opre.16.5.955.
- **Daskin 1983**, maximum expected covering location. DOI 10.1287/trsc.17.1.48.
- **Kirkpatrick, Gelatt, Vecchi 1983**, simulated annealing. DOI 10.1126/science.220.4598.671.
- Reese 2006, annotated bibliography of p-median solution methods. DOI 10.1002/net.20128.

## Modelling note `[inference]`

- Coverage of the **union** of sites is not quadratic: $\text{pop}(\cup_i S_i)=\sum_i a_i x_i-\sum_{i<j}a_{ij}x_ix_j+\sum_{i<j<k}a_{ijk}x_ix_jx_k-\dots$
  - Truncating at order 2 gives a QUBO with N qubits (an approximation that over-penalizes triple overlaps).
  - Truncating at order 3 gives a HUBO, which BF-DCQO handles (Romero 2025) and which connects to the 3-body terms of the feature-extraction paper.
  - The "full" p-median with $x_{ij}$ variables is exact but does not fit (hundreds of qubits).
- With N=10 or 20 and p=3–4, brute force gives the exact optimum (C(20,4)=4845), so approximation ratio and optimum probability can be measured exactly.
