# double-well

Finite-difference Schrödinger solver for a tunable double well. Gets the tunnel splitting $2t$ and decay constant $\kappa$ under the barrier.

<p align="center">
<img src="figures/avoided_crossing.svg" alt="Avoided crossing of the two lowest levels as the wells are tilted">
</p>

Avoided crossing as the wells are tilted by $\lambda$. Dashed: two-level fit (1).

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python levels.py
```

## Accuracy and speed

| | Measured | Expected | Error |
|---|---|---|---|
| $\kappa$ (nm⁻¹) | 2.17469, slope of $\ln 2t$ | 2.17471, from (2) | 0.001% |
| $2t$ (meV) | 1.7815, two-level fit | 1.7813, gap at $\lambda = 0$ | 0.01% |
| Error ratio on halving $h$ | 4.003 | 4 | 0.08% |

Runs in ~3 s.

## Equations

```math
\Delta E = \sqrt{(d\lambda)^2 + (2t)^2} \qquad (1)
```

```math
2t \propto e^{-\kappa w}, \qquad \kappa = \frac{\sqrt{2m_e(V_0 - E)}}{\hbar} \qquad (2)
```

$w$ is the barrier width, $V_0$ the well depth, $d$ the fraction of a state inside its own well. Derivation: [method.md](method.md).
