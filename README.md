<p align="center">
  <img src="ui/icons/prism-logo-dark.svg" alt="PRISM Logo" width="128">
</p>

# PRISM

**Plasma Research Integrated System for Multi-diagnostics**

A unified visualization and data analysis platform for KSTAR tokamak.

## Citation

If you use PRISM in your work, please cite:

> J.K. Lee, *An integrated multi-diagnostic visualization platform for KSTAR tokamak*,
> **Fusion Engineering and Design**, Volume 228 (2026), 115786.
> ISSN 0920-3796.
> https://doi.org/10.1016/j.fusengdes.2026.115786

BibTeX:
```bibtex
@article{Lee2026PRISM,
  author  = {J. K. Lee},
  title   = {An integrated multi-diagnostic visualization platform for KSTAR tokamak},
  journal = {Fusion Engineering and Design},
  volume  = {228},
  pages   = {115786},
  year    = {2026},
  issn    = {0920-3796},
  doi     = {10.1016/j.fusengdes.2026.115786}
}
```

## Features

- **Modular GUI** — sidebar viewer (Diagnostics / EFIT / BiProfile / TRANSP) with on-demand tabs, dark/light themes, and persistent session state.
- **Profiles & time traces** — every diagnostic on a selectable R / ψ_N / ρ_pol / ρ_tor x-axis with multi-tree EFIT mapping.
- **Diagnostics** — ne/Te (Thomson + ECE), Ti/vT (CES + XICS), line-averaged density (TCI / mm-wave / FIR), and Neutron.
- **Profile fitting** — mtanh / spline / GPR and more, with pedestal parameters and uncertainties.
- **Spectral** — FFT spectrogram (ECE / Mirnov / BES / TCI / ECEI) and toroidal n-mode spectrum from Mirnov coils.
- **Imaging & EFIT** — TV camera viewer, IRVB 2D radiation with EFIT overlay + regional P_rad, and EFIT viewer (scalars / profiles / 2D contours / p-file).
- **BiProfile & TRANSP** — bundled/derived-quantity profiles and TRANSP UFILE input + CDF output.
- **Headless batch + Python SDK** — compute n-mode and IRVB without the GUI (`prism nmode` / `prism irvb`, or `from batch import …`), cached as one `.npz` per shot.
- **Export** — spreadsheet-style data preview, text / p-file output, and PNG / SVG / EPS figure save.

## Supported Diagnostics

| Diagnostic | Description | Parameters |
|------------|-------------|------------|
| CES | Charge Exchange Spectroscopy | Ti, vT |
| XICS | X-ray Imaging Crystal Spectrometer | Ti, vT |
| Thomson | Thomson Scattering | Te, ne, ne_avg |
| ECE | Electron Cyclotron Emission | Te |
| ECEI | ECE Imaging | 2D Te fluctuation |
| MSE | Motional Stark Effect | gamma, q, j |
| BES | Beam Emission Spectroscopy | Spectrogram |
| TCI | Two-Color Interferometer | ne, Spectrogram |
| Interferometer | mm-wave (midplane) / FIR (R=1.8 m) | ne (line-averaged) |
| Mirnov | Magnetic Probes | Spectrogram, n-mode |
| Neutron | Fusion Neutron (near J-port) | Fission, He3, Diamond |
| TV | Visible Camera (IVIS) | Image sequence |
| IRVB | Infra-Red Video Bolometer | 2D Prad |
| EFIT | Equilibrium Fitting | Scalars, profiles, 2D ψ, p-file |
| BiProfile Derived | Derived quantities from BiProfile + EFIT | Pressure, gradient scale lengths, β, collisionality, E_r, neoclassical v_θ, j_BS, … |
| TRANSP | Transport Analysis | UFILE input, CDF output profiles / traces |

## Usage

PRISM is pre-installed on nkstar and ukstar (KFE internal) — just run `prism`.

| Command | Description |
|---------|-------------|
| `prism` | Full PRISM (Diagnostics + EFIT + BiProfile + TRANSP) |
| `prism -d`, `prism --diag` | Diagnostic data viewer only |
| `prism -e`, `prism --efit` | EFIT viewer |
| `prism -b`, `prism --biprofile` | BiProfile viewer |
| `prism -t`, `prism --transp` | TRANSP CDF viewer |
| `prism -s`, `prism --select` | Select and launch individual viewers |
| `prism nmode [args]` | Headless n-mode compute + cache (see `prism nmode -h`) |
| `prism irvb [args]` | Headless IRVB radiation + regional Prad compute + cache (see `prism irvb -h`) |
| `prism python <script>` | Run a script in PRISM's environment (bundled Python + `import batch`) |
| `prism examples` | List the runnable batch-API example scripts |
| `prism -h`, `prism --help` | Show help |

| Server | PRISM Path | Note |
|--------|-----------|------|
| nkstar | `/home/users/jklee/PRISM` | All tabs |
| ukstar | `/UKSTAR_HOME/jklee/PRISM` | All tabs except TV viewers (nkstar-only) |

### Headless batch API

```python
from batch import IRVBJobSpec, run
result, status = run(IRVBJobSpec(shot=40085, efit_tree="efit01"))
print(result)       # every field with its shape and units
```

Run it with `prism python my_analysis.py`. See [docs/batch_api.md](docs/batch_api.md) for
n-mode, multi-shot runs, caching, and use outside `prism python`.

## Documentation

- [docs/manual_prism_v2.3.0.pdf](docs/manual_prism_v2.3.0.pdf) — user manual
- [docs/batch_api.md](docs/batch_api.md) — headless batch API (Python SDK)
- [docs/prism_transp_guide.md](docs/prism_transp_guide.md) — BiProfile / TRANSP viewer guide
- [CHANGELOG.md](CHANGELOG.md) — version history

## Requirements

PRISM ships its own Python 3.8 interpreter and all packages under `vendor/` (git-ignored,
deployed by rsync), so the servers' system Python is not used. Dependencies: PySide6,
numpy, scipy, matplotlib, scikit-learn, Pillow, netCDF4, h5py + hdf5plugin, MDSplus
(see `requirements.txt`).

## External Users

PRISM needs the KSTAR MDS+ server, which is reachable only from KFE internal servers, so
it cannot run outside KFE. This repository is provided for code reference and for
adaptation to other facilities. To adapt it, change the MDS+ address and paths in
`config/app_config.py` and the node paths / tree names in `config/diagnostic_config.py`.
If you are interested in adapting PRISM for another device, please contact the author.

## Directory Structure

```
PRISM/
├── main.py, run_prism.sh   # Entry point and shell launcher
├── config/                 # App settings, diagnostic metadata, channel positions by shot range
├── core/                   # Data classes, parsers, fitting, derived quantities, n-mode core
├── data_loaders/           # One MDS+/file loader per diagnostic (+ EFIT, BiProfile, TRANSP)
├── ui/                     # PySide6 main window, tab factory, theme, widgets
│   └── tabs/               # diagnostics/ (profiles, timetraces, spectral, imaging), efit/, biprofile/, transp/
├── plotting/               # Plot manager
├── batch/                  # Headless batch SDK + CLI (n-mode, IRVB)
├── examples/               # Runnable batch-API examples
└── docs/                   # Manuals and guides
```

### Adding a New Diagnostic

1. Add its metadata in `config/diagnostic_config.py`
2. Implement a loader in `data_loaders/` (inherit `BaseDiagnosticLoader`)
3. Create the tab in `ui/tabs/` (inherit `ProfileBaseTab` or `TimeTraceBaseTab`)
4. Register both in `ui/tab_factory.py`

## Author

Jekil Lee (jklee@kfe.re.kr)

Korea Institute of Fusion Energy (KFE)

## Copyright

Copyright © 2026 Korea Institute of Fusion Energy. All rights reserved.

Korea Copyright Commission Registration No. C-2026-023829 (18 May 2026).

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

This research was supported by the R&D Programs "High Performance Tokamak Plasma Research & Development (EN2601-17)" and "Korea-US Collaboration Research for High Performance Plasma on Tungsten Divertor (EN2603-02)" through the Korea Institute of Fusion Energy (KFE), and by the National Research Foundation (NRF) (No. RS-2026-25545529), funded by the Korean government (MSIT), Republic of Korea.