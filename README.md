# A Split-Operator QFT Framework for Confined Quantum State Extraction

Results and demo for the paper by Mustafa M. El-Boghdady and Mohamed A. Swillam, provisionally accepted in *Physica Scripta* (2026).

The framework finds the bound states of a quantum well one at a time on a qubit register. It moves the wavefunction forward with a split-operator step built on the quantum Fourier transform, and applies three filters at every step: an absorbing boundary, a momentum bandpass, and a projector that removes the states already found.

![Extracted states of three quantum wells compared with a classical reference](figures/overview.png)

*Extracted states (solid) and an independent finite-difference reference (dashed) for the three benchmark wells.*

## Results

| Well | States found | Fidelity with the reference | Energy deviation |
|---|:---:|:---:|:---:|
| Finite square | 4 of 4 | 0.997 to 0.9996 | 0.35 to 1.4 % |
| Symmetric double | 4 of 4 | 0.994 to 0.998 | 0.34 to 6.5 % |
| Asymmetric double | 4 of 4 | 0.988 to 0.995 | 0.21 to 5.1 % |

All runs use an 8-qubit grid (256 points). They are classical emulations of the quantum algorithm, not runs on quantum hardware.

## Run the demo

```bash
pip install -r requirements.txt
python demo.py
```

The demo loads the extracted states, solves the same wells classically, and compares the two. It reproduces Tables 3 to 5 of the paper and stops with an error if any value differs. [`demo.ipynb`](demo.ipynb) shows the same steps with their output.

## What is here

| File | Contents |
|---|---|
| `demo.py`, `demo.ipynb` | The comparison with the classical reference |
| `data/extracted_modes.npz` | Extracted states, energies and potentials for the three wells |
| `data/published_values.json` | The values behind Tables 3 to 5 |
| `data/margin_sweep.json` | The full filter-width sweep behind Table 6 |
| `data/circuit_costs.json` | Transpiled gate counts behind Tables 7 and 9, with the compiler version |

The extraction code itself is not included. For questions about it, write to [mustafa_elboghdady@aucegypt.edu](mailto:mustafa_elboghdady@aucegypt.edu).

## Citation

> M. M. El-Boghdady and M. A. Swillam, "A Split-Operator QFT Framework for Confined Quantum State Extraction", *Physica Scripta* (2026), provisionally accepted.

The DOI will be added on publication.
