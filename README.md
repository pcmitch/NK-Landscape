# NK-Landscape

A small Python application for generating, analysing and visualising Kauffman's NK fitness landscapes.

## Features

- Random NK landscapes with configurable genome length (**N**) and epistasis (**K**).
- Random or circular-neighbour interaction structures.
- Reproducible landscapes via a random seed.
- Fitness evaluation for binary genotypes.
- Exhaustive enumeration for small landscapes.
- Identification of one-bit-flip local optima and the global optimum.
- A 2D Gray-code fitness map and 3D surface, plus fitness distributions, summary statistics and a simple ruggedness measure.
- Streamlit interface for interactive exploration.

## NK model

Each of the N loci contributes a value in [0, 1]. The contribution of locus i depends on its own allele and the alleles at K other loci. A contribution table therefore contains 2^(K+1) values. Overall fitness is the arithmetic mean of the N contributions:

\[
F(x) = \frac{1}{N}\sum_{i=1}^{N} f_i(x_i, x_{i_1}, \ldots, x_{i_K}).
\]

The default implementation uses independent uniformly distributed contribution tables. The interaction structure and contribution tables are fixed after a landscape is generated.

## Development installation (recommended)

Python 3.10 or later is recommended.

```bash
git clone https://github.com/pcmitch/NK-Landscape.git
cd NK-Landscape

# Create and activate an isolated environment
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\\Scripts\\activate

# Install the package in editable mode, plus the app and developer tools
python -m pip install --upgrade pip
python -m pip install -r requirements-dev.txt
```

The editable install means changes to files in `nk_landscape/` are immediately available to Python without reinstalling the package. Restart or allow Streamlit to reload after changing application code.

Start the interactive application:

```bash
streamlit run app.py
```

Then open the local URL printed by Streamlit (normally http://localhost:8501).

## Runtime-only installation

To install the package and its core dependency without development tools:

```bash
python -m pip install .
```

To install the Streamlit application dependencies as well:

```bash
python -m pip install ".[app]"
```

Alternatively, `requirements.txt` remains available for installing the application dependencies into an environment without installing the package itself:

```bash
python -m pip install -r requirements.txt
```

## Tests

With the development environment installed:

```bash
python -m pytest
```

## Python API

```python
from nk_landscape import NKLandscape

landscape = NKLandscape(n=8, k=2, seed=42)
genotype = "01010101"
print(landscape.fitness(genotype))
summary = landscape.analyse_exhaustive()
print(summary.global_optimum, summary.local_optima_count)
```

Exhaustive analysis requires O(2^N) evaluations. The application limits exhaustive enumeration to N <= 16 by default; use smaller N for responsive interactive analysis.

## Project layout

- `nk_landscape/landscape.py`: landscape generation and fitness evaluation.
- `nk_landscape/analysis.py`: exhaustive analysis and summary metrics.
- `nk_landscape/visualisation.py`: 2D/3D landscape maps and statistical plotting helpers.
- `app.py`: Streamlit user interface.
- `tests/`: automated unit tests.
- `pyproject.toml`: package metadata, build configuration and optional dependencies.
- `requirements-dev.txt`: editable development install.

## Notes

This is an educational/research implementation of the standard binary NK model. Fitness values are normalised to [0, 1]. Local optima are defined under single-bit mutations.
