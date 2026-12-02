# Delivery Route (TSP) BF-DCQO: Ideal Statevector vs. IBM Noisy Hardware

| Tier (stops, qubits) | Backend | Mode | `n_trot` | Rounds × Shots | ISA 2Q (overhead) | d2q | Peak `P(opt)` | Retention | Peak Valid | Best km (ratio) | Exact Opt? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| small (3s, 9q) | `ideal_statevector` | ideal | 1 | 10 × 1024 | 120 CX (1.00×) | 148 | 0.8938 | 100.0% | 89.4% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_fez` | fake | 1 | 10 × 1024 | 254 cz (2.12×) | 171 | 0.3965 | 44.4% | 39.7% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_torino` | fake | 1 | 10 × 1024 | 250 cz (2.08×) | 197 | 0.2998 | 33.5% | 30.3% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_brisbane` | fake | 1 | 10 × 1024 | 255 ecr (2.12×) | 197 | 0.1562 | 17.5% | 15.8% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `ideal_statevector` | ideal | 3 | 25 × 1024 | 360 CX (1.00×) | 402 | 0.8722 | 100.0% | 87.2% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_fez` | fake | 3 | 10 × 1024 | 784 cz (2.18×) | 512 | 0.0156 | 1.8% | 9.8% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_torino` | fake | 3 | 10 × 1024 | 800 cz (2.22×) | 550 | 0.0098 | 1.1% | 3.2% | 135.6 (1.000×) | Yes |
| small (3s, 9q) | `fake_brisbane` | fake | 3 | 10 × 1024 | 770 ecr (2.14×) | 490 | 0.0117 | 1.3% | 2.3% | 135.6 (1.000×) | Yes |
| medium (4s, 16q) | `ideal_statevector` | ideal | 1 | 10 × 1024 | 336 CX (1.00×) | 379 | 0.7194 | 100.0% | 72.0% | 131.6 (1.000×) | Yes |
| medium (4s, 16q) | `fake_fez` | fake | 1 | 10 × 512 | 952 cz (2.83×) | 584 | 0.0000 | 0.0% | 1.6% | 143.0 (1.087×) | No |
| medium (4s, 16q) | `ideal_statevector` | ideal | 3 | 25 × 1024 | 1008 CX (1.00×) | 1071 | 0.6875 | 100.0% | 68.8% | 131.6 (1.000×) | Yes |
| medium (4s, 16q) | `fake_fez` | fake | 3 | 5 × 128 | 3107 cz (3.08×) | 1849 | 0.0000 | 0.0% | 0.0% | — | No |
