# Theoretical & Hardware Evolution-Time Scaling (N and p)

Calibrated to IBM Heron r2 (`ibm_fez` / `FakeFez`: median CZ duration = 84 ns, median T2 = 88 us, median T1 = 145 us).

Single-shot coherent circuit duration is `T_evol = D_2Q * tau_2Q`, where `D_2Q` is the two-qubit circuit depth.

| Problem | Method | Qubits | Logical 2Q Gates | All-to-All 2Q Depth | Heavy-Hex 2Q Depth | p-Dependence | Outer Loop | T_evol small (us) | T_evol medium (us) |
| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :--- | :---: | :---: |
| CRAS site placement | BF-DCQO (2-body, n_trot steps) | `N` | 2 n_trot N(N-1) = Theta(n_trot N^2) | Theta(n_trot N) | Theta(n_trot N^1.5..2.1) | Independent of p (O(1)) | R ~ 4-10 bias rounds (no optimizer) | 27.0 | 119.4 |
| CRAS site placement | HUBO BF-DCQO (3-body overlaps) | `N` | 2 n_trot N(N-1) + 12 n_trot T_3 (sparse: +O(N), worst: O(N^3)) | Theta(n_trot N) sparse / O(n_trot N^2) dense | Theta(n_trot N^1.5..2.1) sparse | Independent of p (O(1)) | R ~ 4-10 bias rounds (no optimizer) | 28.6 | 126.8 |
| CRAS site placement | Penalty QAOA (X-mixer, depth L) | `N` | L N(N-1) = Theta(L N^2) | Theta(L N) | Theta(L N^1.0..1.5) | Independent of p (O(1)) | ~100-500 COBYLA evals (or 1 w/ transfer) | 27.7 | 53.1 |
| CRAS site placement | XY-mixer QAOA (Dicke + L layers) | `N` | 5 N p + L(2|E_ov| + 2N) = Theta(N p + L N) | Theta(N + L) | Theta(N + L sqrt(N)) | Linear in p (Dicke prep 5 N p CX) | ~100-500 COBYLA evals (or 1 w/ transfer) | 9.3 | 15.7 |
| CRAS site placement | PA-Decomposed BF-DCQO (N_sub <= 20) | `min(N, 20)` | K_PA * O(n_trot N_sub^2) = O(N) total | O(n_trot N_sub) = O(1) per circuit | O(n_trot N_sub^2) = O(1) per circuit | Independent of p (O(1)) | K_PA subproblems + 1 pooled stage | 27.0 | 119.4 |
| Delivery route (TSP) | TSP BF-DCQO (n_trot steps) | `p^2` | 4 n_trot p(p-1)(2p-1) = Theta(n_trot p^3) | Theta(n_trot p) | Theta(n_trot p^3..4) | Cubic gates (p^3), quartic on heavy-hex (p^4) | R ~ 4-8 bias rounds (no optimizer) | 14.8 | 50.2 |
| Delivery route (TSP) | Penalty TSP QAOA (X-mixer, depth L) | `p^2` | 2 L p(p-1)(2p-1) = Theta(L p^3) | Theta(L p) | Theta(L p^3..4) | Cubic gates (p^3), quartic on heavy-hex (p^4) | ~500-1500 COBYLA evals | 25.8 | 84.0 |
| Delivery route (TSP) | Swap-mixer TSP QAOA (depth L) | `p^2` | ~10.5 L p(p-1)^2 = Theta(L p^3) + perm prep | Theta(L p^2) | Theta(L p^4) | Cubic gates (larger constant), 100% valid tours | ~1000-2000 COBYLA evals | 87.1 | 275.3 |
