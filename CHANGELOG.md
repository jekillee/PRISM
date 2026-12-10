# Changelog

User-visible changes in each PRISM release. Implementation details are in the git history.

## [2.6.7] - 2026-12-09

### Fixed
- **n-Mode**: The Mirnov archive time base ran ahead of MDS+ (up to 16.6 ms on long pulses). It now matches MDS+, and the existing archive files are corrected. n-mode results may differ slightly from v2.6.6.
- **n-Mode**: The FFT frequency step is now exact (100.000 Hz for a 10 ms window). Batch results saved before v2.6.7 are not updated automatically; rerun them with `overwrite=True`.

### Changed
- **EFIT Mapping** (Ion/Electron/MSE Profile) is 7–15× faster. For example, efit01 on #23879 takes 0.7 s instead of 9.1 s. Results are unchanged.
- **EFIT Mapping** no longer refuses timepoints more than 50 ms from an EFIT slice. If the nearest slice is farther than the tree's slice interval, a dialog lists those timepoints and asks whether to map anyway. If a tree has no usable data for a shot (e.g. efit01 on #7326), the dialog says why.

## [2.6.6] - 2026-08-21

### Added
- **IRVB Time Trace** tab: plot `\IRVB1_PRAD` vs time and overplot shots.
- **IRVB**: `Use EFIT mapping` toggle. When off, it shows the 2D map and the MDS+ total Prad, and still draws the limiter.
- **Profiles**: select or deselect channels per timepoint (table with an All column).
- **Select Data**: Space adds or removes the highlighted rows.

### Changed
- **EFIT Mapping**: the tree dropdown shows the slice count for the loaded shot, e.g. `efit01 (245 slices)`.
- **R-shift**: the dialog is now a table with Set all / Fill / Clear. Values default to 0.0 and reset when the selection changes.
- Buttons renamed: "Option" → **Style**, "Select / Deselect" → **Select or Deselect**.
- **Time avg** is no longer saved between sessions.
- **IRVB / Neutron Time Trace**: figure titles removed. The IRVB Example Script also reads files saved without EFIT.

### Fixed
- **Neutron Time Trace** tab crashed on open.
- **Browse** did nothing in Time Trace tabs.
- **Profile Browse**: typing a time did not always jump to that frame.
- The channel table was white in dark mode.
- The mouse wheel over the Select Data lists scrolled the whole panel.

## [2.6.5] - 2026-08-18

### Added
- **R-shift per timepoint** (Ion/Electron Profile). Applies to R and flux plots, fitting, and export.

### Changed
- **Profile Plot group**: X-axis and Y-axis dropdowns on one row. Time avg moved from Fitting to Plot (Ion/Electron).
- **Ion/MSE Time Trace**: the bottom-panel selector moved above the Plot button.
- **EFIT Mapping**: the console shows the tree and exact equilibrium time used for each timepoint.

### Fixed
- **Ion Profile/Time Trace**: opened CES result files (mod/nn) were ignored and MDS+ data was plotted instead.
- Opening a CES result file no longer also loads XICS.

## [2.6.4] - 2026-07-03

### Added
- **`prism irvb`**: compute the IRVB 2D and regional Prad without the GUI. Saves the same NPZ as the GUI.
- **`prism python script.py`**: run your own script with PRISM's Python and the batch API. `prism examples` lists ready-to-run examples.
- **IRVB**: the saved NPZ includes ψ_N on the IRVB grid, so Prad for any ψ_N region can be computed offline.
- **n-Mode**: the saved NPZ stores both Max and Sum amplitudes, and the Example Script plots both.

### Changed
- `prism --help` is shorter. Batch options are in `prism nmode -h` and `prism irvb -h`.
- **Spectrogram** shows an error instead of hanging when a plot fails.

### Fixed
- Save dialogs no longer lock the main window over remote X11.
- **n-Mode / Spectrogram** failed on shots where the Mirnov data and time differ by one sample (e.g. #6272).

## [2.6.3] - 2026-06-30

### Added
- **Electron Time Trace**: Interferometer entry (mm-wave, FIR, and TCI line-averaged ne), loaded when available.

### Changed
- **Ion Time Trace**: XICS is chosen from the analysis dropdown instead of always loading.

## [2.6.2] - 2026-06-30

### Added
- **Mirnov archive** on the NAS (`/PRISM/mirnov_archive`). After the first load, shots are read from the archive instead of MDS+.
- **n-Mode**: Amplitude selector, Max (peak bin) or Sum (band sum, as in MCspectrogram).

### Changed
- **n-Mode** calculation matches MCspectrogram (validated on #23878 and #23879).
- Batch n-mode results are saved in `~/prism_results/nmode/`.
- **XICS**: the vT offset uses the median over overlapping times, so CES spikes no longer distort it.
- **IRVB** always downloads a fresh copy of the data.

### Fixed
- **CES** on old shots without channel radius nodes.
- **n-Mode**: the toolbar Home button after a re-plot.

## [2.6.1] - 2026-06-15

### Added
- **`prism nmode`** and a Python batch API: compute n-mode spectra without the GUI and save them as NPZ.

### Changed
- `prism --help` redesigned, with a Quick start section.

### Fixed
- **IRVB** loading after the IRVB server moved.
- **n-Mode**: mode labels in saved NPZ files for sign = neg / all.

## [2.6.0] - 2026-05-26

### Added
- **Profile fitting**: optional SOL tail with a fittable slope (mtanh/ptanh/EPED).
- **BiProfile Derived** tab: 26 derived quantities, including pressure, gradients, β, ν*, E_r, neoclassical v_pol, and bootstrap current.
- **Browse**: Dα signal selector (TOR/POL/DIV channels, raw option). Replaces ELM peak finding.
- **Ion** tabs: v_T ↔ ω_T toggle.
- PRISM ships its own Python, so it no longer depends on the server's Python or user packages.

### Changed
- Sidebar: TivT → **Ion**, neTe → **Electron**. Saved settings carry over.
- Fonts look the same over NoMachine and SSH-X11, and are slightly smaller.
- New arrow icons and a reorganized startup banner.

### Removed
- **Derived** tab: the Z_eff, ion/impurity, and v_θ selectors. Z_eff = 2 and D/C6+ are fixed, and E_r has two variables, `E_r_vp0` and `E_r_neo`.

### Fixed
- **BiProfile Derived**: errors when parameters use different grids. EFIT is no longer reloaded on every Plot.

## [2.5.5] - 2026-05-09

### Fixed
- **n-Mode** tab stuck on loading.

## [2.5.4] - 2026-04-30

### Added
- **TRANSP UFILE** tab: open a TRANSP run directory and plot any UFILE (time traces, profiles, NBI sources, flux surfaces).
- **Browse**: 2D/3D view and Fix Axes. Time Trace Browse also lists ECE and TCI channels.
- **EFIT**: rational q surfaces in 2D, R as a Profiles X-axis, and fetched trees kept for comparison.
- **Fitting**: pedestal summary (height, top, foot, width, location with uncertainties).
- EPS save button in the toolbar.

### Changed
- TRANSP sidebar split into Input (UFILE) and Output (Profiles, Time Traces).
- The vT plot range ignores outliers. 3D Time Trace Browse is sorted by R.

### Fixed
- UFILE classification and parsing, and the CDF Browse 3D variable switch.
- EFIT a-file and MDS+ scalars shown in SI units.
- Fit overlay with time averaging, and the EPED pedestal height.
- Toolbar after switching tabs, ECEI with missing position nodes, and spinbox colors.

## [2.5.3] - 2026-04-27

### Added
- **EFIT Profiles/2D**: several trees can be loaded together for comparison.

### Changed
- EFIT tab layouts made consistent.

### Fixed
- Pan/zoom after switching tabs.
- Opened g-files mixed with MDS+ trees in the Available list.
- EFIT Time Traces did not remember the shot.

## [2.5.2] - 2026-04-20

### Added
- **p-File export** of fitted profiles in Preview & Save.
- Rainbow PRISM logo and an ASCII startup banner.

### Fixed
- ne/Te raw data preview error after fitting.

## [2.5.1] - 2026-04-17

### Added
- **Electron Time Trace**: Thomson `TS_NE_AVG` (line-averaged ne).

### Fixed
- **ECEI Spectrogram** when device position nodes are missing.

## [2.5.0] - 2026-04-15

### Added
- **EFIT Viewer** (`prism -e`): Time Traces, Profiles, 2D, and p-File tabs, from MDS+ or a/g/p-files.
- `prism -d` (diagnostics only) and `prism -b` (BiProfile) modes.
- Collapsible, grouped sidebar: Diagnostics, EFIT, BiProfile, TRANSP.
- **TRANSP**: Browse, X-axis selection, and Preview & Save.

### Changed
- "Preview" buttons renamed **Browse**.

### Fixed
- BiProfile fetch in full PRISM, EFIT tab errors, and a `prism -s` crash.

## [2.4.2] - 2026-04-14

### Added
- **Time Trace Browse** in Ion, Electron, and MSE.
- BiProfile and TRANSP in the sidebar and in `prism -s`.

### Changed
- Plot style changes apply immediately.

### Fixed
- TRANSP variable filter and reopening a CDF.

## [2.4.1] - 2026-04-14

### Added
- **TRANSP CDF viewer** (`prism transp`): profile and time-trace tabs for comparing runs.
- ECE loading progress bar. BiProfile settings are saved.

### Changed
- `prism bi` renamed to `prism transp`. BiProfile uses viridis colors and applies the TS ne scale by default.

### Fixed
- ECE missing in TS+ECE profile mode.
- BiProfile entries all drawn in one color.

## [2.4.0] - 2026-04-13

### Added
- **Profile Browse**: slider and playback through the data, with Add to Selected.
- **Time averaging (dt)** for fitting and plotting.
- **ECE** loads channels in parallel (3–5× faster).
- Collapsible sidebar. Dropdown choices are saved.

### Changed
- **ukstar support** with the same launcher. TV and IRVB tabs are hidden on ukstar.
- Dialogs no longer block the main window. R-shift is included in exports.

### Fixed
- Toolbar crash after switching tabs.

## [2.3.4] - 2026-04-10

### Added
- **BiProfile viewer** (`prism bi`).

### Fixed
- Toolbar crash after switching tabs.

## [2.3.3] - 2026-04-07

### Changed
- Thomson 2024 channel R positions updated.

## [2.3.2] - 2026-03-30

### Added
- **TCI Validation**: compare the fitted ne profile with the measured TCI line averages.
- Copy to Clipboard in Preview & Save, and toggle switches.

### Changed
- Fitting is enabled only after EFIT mapping. Save writes the view currently shown.

### Fixed
- Plots used the old selection after EFIT mapping or fitting.
- TCI synthetic ne on the high-field side.
- Fit-option checkboxes were invisible in the dark theme.

## [2.3.1] - 2026-03-26

### Added
- Source column (CES/Thomson/ECE) in the Fitted Profile preview.

### Fixed
- Multi-cell clipboard copy, ne/Te preview columns, MSE γ y-axis, and fit formula display.

## [2.3.0] - 2026-03-24

### Added
- **Profile fitting** (Ti/vT, ne/Te): mtanh, ptanh, EPED, spline, RBF, GPR, with a parameter table and pedestal summary.
- **X-axis selection**: R / ψ_N / ρ_pol / ρ_tor with a single Plot button.

### Changed
- Profile sections reordered: EFIT Mapping → Plot → Fitting → Save.
- MSE q/j selector is a dropdown. Flux plots shade the region outside 0–1.

## [2.2.3] - 2026-03-23

### Fixed
- Package conflicts with other users' `~/.local`, and numpy warnings at startup.

## [2.2.2] - 2026-03-20

### Changed
- The sidebar shows the update date.

### Fixed
- **Ti/vT Time Trace**: CES file (tgf) data was not plotted.

## [2.2.1] - 2026-03-18

### Changed
- Neutron subplots share the x-axis. `prism -h` lists tabs and shortcuts.

### Fixed
- Thomson crash on negative error bars, and the toolbar zoom/pan error.

## [2.2.0] - 2026-03-16

### Added
- **Neutron Time Trace** tab: fission chamber, He3 counter, and diamond detector.
- **Global shot input** in the sidebar (Apply All).
- SVG save button. n-Mode mode checkboxes (n = 1–5) and line-width and title options.

### Changed
- Fonts, margins, and grids made consistent across tabs. Saved figures have a white background.
- MSE γ is shown in degrees.

### Fixed
- n-Mode imshow colors and the MSE time-trace y-axis.

### Removed
- IRVB no longer cuts data at the Ip fault time.

## [2.1.0] - 2026-02-24

### Added
- **Plot Options** dialog in every plot tab (colors, font sizes), saved across sessions.
- TV Startup time range, n-Mode Default palette, and a View Docs button.

### Changed
- **TV Startup**: TV01 and TV02 shots can be mixed. Taller Select Data lists. Control panels scroll.

### Fixed
- n-Mode color error, spectrogram re-plot error, and theme colors of grids and reference lines.

## [2.0.2] - 2026-02-17

### Fixed
- **n-Mode** NPZ export for negative and absolute modes, and an Example Script error.

## [2.0.1] - 2026-02-15

### Added
- PRISM logo.

### Changed
- Faster startup and a compact `prism -s` selector.

## [2.0.0] - 2026-02-13

### Changed
- **GUI rewritten in PySide6 (Qt 6)**, with a sidebar instead of tabs.
- `prism -s` opens a tab selector, replacing the per-tab commands.

### Added
- Dark/light theme toggle.
- Each tab remembers its shot number. Preview & Save and Select Channels added.

### Fixed
- X11 forwarding problems.
- ECE channel selection across shots with different BT.

## [1.1.11] - 2026-02-05

### Added
- **TV Startup** tab: compare startup frames across shots.

### Changed
- `prism spec` split into `prism spec` and `prism nmode`.

## [1.1.10] - 2026-02-04

### Fixed
- **n-Mode**: Mirnov loading error.

### Changed
- Consistent console messages and status colors.

## [1.1.9] - 2026-02-02

### Changed
- Axis-limit controls moved to the toolbar. Shot ▲/▼ buttons added to the Ti/vT, ne/Te, and MSE tabs.

## [1.1.8] - 2026-01-29

### Added
- **n-Mode**: Use full shot length option.

### Changed
- Consistent label layout, n-Mode panels split, and TV line drawing improved.

## [1.1.7] - 2026-01-29

### Changed
- **MSE**: q/j profiles drawn as lines with error bands, and exported in a single table.

## [1.1.6] - 2026-01-28

### Fixed
- **Thomson**: asymmetric error bars.

### Changed
- Save dialogs hide hidden folders. Profile text exports record the EFIT tree.

## [1.1.5] - 2026-01-27

### Fixed
- **IRVB**: Ptot was misaligned in time.

## [1.1.4] - 2026-01-22

### Added
- **TV**: compare mode (TV01 + TV02) and direct time input.

### Fixed
- **TV**: slider and frame mismatch.

## [1.1.3] - 2026-01-19

### Fixed
- **n-Mode**: error when Mirnov channels have different lengths.

## [1.1.2] - 2026-01-19

### Fixed
- **MSE Time Trace** error.

## [1.1.1] - 2026-01-08

### Changed
- Layout tweaks in the n-Mode, TV, and Ti/vT tabs.

## [1.1.0] - 2026-01-07

### Added
- Settings are saved across sessions.
- What's New popup.
- NPZ save with example scripts (Spectrogram, n-Mode, IRVB).
- Shot ▲/▼ buttons and TV 2026 campaign support.

## [1.0.0] - 2026-01-02

### Added
- First release: CES, XICS, Thomson, ECE, ECEI, MSE, Spectrogram, n-Mode, TV, and IRVB viewers, with EFIT mapping to ψ_N, ρ_pol, and ρ_tor.
