# ExampleRunning

Production-style JCORRAN driver (`main_reduced`) that reads HDF5 hydro particle files and writes flow / correlation results to a ROOT file.

## Requirements

- JCORRAN built and on `PATH` (`createJCORRANlib` from the repository root; see the top-level `README.md`)
- ROOT with `root-config` available
- C++ compiler (`g++`)
- HDF5 with the C++ API (`libhdf5`, `libhdf5_cpp`) and zlib
- One or more HDF5 particle files (not included in this folder)

The Makefile currently points HDF5 at cluster paths:

```make
-I/scratch/project_2003154/hydro/hdf5/include
-L/scratch/project_2003154/hydro/hdf5/lib
```

On that cluster, load the environment first:

```bash
source deps.sh
```

On another machine, edit those include/library paths in the Makefile to match your HDF5 install.

## Build

From this directory, with JCORRAN `bin` on `PATH`:

```bash
cd ExampleRunning
make
```

This produces `./main_reduced` and links `JCORRANdict_rdict.pcm`. Rebuild after changing the library with `make clean && make`.

## Run

Print the full option list:

```bash
./main_reduced --help
```

Minimal run with a built-in centrality table:

```bash
./main_reduced -o AnalysisResults.root --system PbPb5020 input.hdf
```

Built-in `--system` names: `PbPb2760`, `PbPb5020`, `pPb5020`, `XeXe5440`, `AuAu200`.

For a custom multiplicity table, pass a CSV from `src/dependencies/` and select the parametrization line with `--param` (0-based):

```bash
./main_reduced -o AnalysisResults.root \
  --system src/dependencies/OO5360_main_cents.csv --param 0 \
  --binning OO_cent \
  input.hdf
```

`--system` is the collision system or centrality CSV. The HDF5 file is a positional argument.

### Common options

| Flag | Default | Meaning |
|---|---|---|
| `-o`, `--outfile` | `AnalysisResults.root` | Output ROOT file |
| `-s`, `--system` | `PbPb5020` | Built-in system or centrality CSV |
| `--param` | `-1` | Line index in a centrality CSV |
| `-b`, `--binning` | `PbPb_cent` | `PbPb_cent`, `OO_cent`, `UU_cent`, `PbPb_mult_1`, `pPb_mult_1`, `pp_mult_1` |
| `--pTmin` / `--pTmax` | `0.2` / `5.0` | Track \(p_T\) window |
| `--absEtaMax` | `0.8` | Track \(\lvert\eta\rvert\) acceptance |
| `--forwardCent` | `false` | Also bin events with forward multiplicity |
| `--forwardCentBinning` | empty | Forward centrality CSV (required with `--forwardCent`) |
| `--addObs` | `none` | Extra analyses: include `spc` and/or `v02` |

Forward centrality example:

```bash
./main_reduced -o AnalysisResults.root \
  --system src/dependencies/OO5360_main_cents.csv --param 0 \
  --binning OO_cent \
  --forwardCent true \
  --forwardCentBinning src/dependencies/OO5360_main_forward_cents.csv \
  input.hdf
```

Each HDF5 event dataset must contain a particle table (`sample`, `ID`, `charge`, `pT`, `ET`, `mT`, `phi`, `y`, `eta`) and attributes `dNch_deta`, `e2`, and `e3`. `--forwardCent` also requires `dNch_deta_forward`.
