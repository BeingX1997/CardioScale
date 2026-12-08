# CardioScale 1.0.0

**Loss- and depth-dependent accuracy of cell-to-spot projection in cardiac spatial transcriptomics**

CardioScale tests how well cell centroids and cell–spot overlap areas recover directly counted panel transcripts on virtual capture spots. It compares losses, evaluates a conditional allocation model, and examines sensitivity to detected library depth and to the definition of cell-type composition. The mouse study comprises eight GEO sample records. An independent human Xenium dataset supplies three tissue sections. The four formal grid offsets are repeated technical measurements within a section. The accession count does not establish the number of independent animals or donors.

## Contents

| Location | Contents |
| --- | --- |
| [scripts](scripts/) | Input verification, numerical entry point, frozen analysis modules, table exporters and figure renderer |
| [tests](tests/) and [example_data](example_data/) | Offline tests, a real mouse gene–grid excerpt, fixed study settings and minimal public metadata |
| [data_manifest](data_manifest/) | Official accessions, file names, hashes, provenance, variable definitions and source-to-output indexes |
| [source_data](source_data/) | Frozen panel sources, indexed derived views and inputs for rebuilding the tables. Three panel sources are assembled locally from GEO as described below |
| [figures](figures/) | Six main figures, seven supplementary figures and 52 panels in vector and raster formats |
| [supplementary_tables](supplementary_tables/) | Editable Tables 1–3 and Supplementary Tables S1–S19. Table S14 is assembled locally with its original numbering |
| [docs](docs/) | Numerical workflow, data attribution and third-party font notice |

## Environment

Use Python 3.12.14 and the versions in [requirements.txt](requirements.txt). From the repository root, create and activate an isolated environment. One installation option is

```sh
conda env create -f environment.yml
conda activate cardioscale-replay
```

Alternatively, in an activated Python 3.12 virtual environment, use `python -m pip install -r requirements.txt`. These are installation instructions. The release checks used an isolated interpreter with the ten pinned libraries available. A fresh online environment installation and installation on multiple operating systems were not tested. Matplotlib uses the noninteractive Agg backend and its bundled DejaVu fonts. Font rasterization or a different native library build can change export bytes.

## Offline replay

Run these commands from the repository root. The input-integrity and small numerical tests work immediately. Before the **complete** artwork or table replay, follow the five-file preparation below. With the verified inputs on disk, the entire replay is offline.

```sh
python -B scripts/verify_integrity.py
python -B tests/test_data_inputs.py
python -B tests/run_checks.py
python -B tests/replay_artwork.py --report outputs/figure_replay.csv
python -B scripts/build_tables.py --output outputs/tables --report outputs/table_replay.csv
python -B scripts/build_display_views.py --output outputs/display
```

`tests/run_checks.py` exercises configuration, ten dependency imports, geometry, loss identities, the conditional median, thinning, the NNLS parameterization and a single observed gene. It writes `test_output/reproduction_test_results.csv` and `test_output/environment.json`. Its small Parquet/HDF5 adapter fixture is explicitly synthetic. The separate mouse example uses measured Aqp4 data from GSM8595803 at offset 0. It has 437 eligible spots, 84 count-positive matched cells and 22 observed spot molecules. It reproduces eight frozen numerical quantities.

## Prepare three panel sources and one table from GEO

The archive includes all 13 rendered figures and all 52 rendered panels. Three of the 52 underlying panel tables incorporate detailed deposited information. Figures 1B and 1C include source coordinates, and Figure S1D and Supplementary Table S14 contain the full GSM9460460 annotation dictionary alongside CardioScale results. The ZIP omits the four complete files. Its locator stores row references, CardioScale's clipped-border and grid values, and its calculated summary columns. The original coordinates and dictionary entries are read from GEO inputs on your computer.

List the five required deposited files, then assemble the frozen outputs from files you already have. The helper verifies each input and cross-checks all four outputs against the paper indexes before writing them.

```sh
python -B scripts/restore_geo_excerpts.py --list-inputs
python -B scripts/restore_geo_excerpts.py --inputs public_data
```

If you choose to obtain any missing inputs from GEO, add `--fetch` to the second command. This option contacts GEO only for missing files. The preparation copies recorded values and selects the original rows. It runs no projection, fitting or statistical analysis. Restored files are ignored by Git. Together they complete the original 52 source tables and 22 editable paper tables for local use. The distributed-file checksum manifest covers the files in the ZIP. The restored files' hashes are in the panel and table indexes.

## Figures and tables

To write all formal figure formats into the configured output directory, run

```sh
python -B scripts/reproduce.py --config config.example.yaml figures
```

Add `--figures 1 2 5 S5` after `figures` to select plates. The two figure subdirectories under `outputs/figures/` hold the plates and their `panels/` folders. Each plate has an editable PDF, an SVG, a 300 dpi PNG and a 600 dpi PNG. Each panel has an editable PDF, an SVG and a 300 dpi PNG. Dense points may appear as raster layers. The standalone artwork test checks all 208 expected exports against [figure_outputs.csv](data_manifest/figure_outputs.csv).

The table command above writes 22 CSVs. [The table index](data_manifest/table_index.csv) records the paper title, units, aggregation, dimensions and expected digest for each. [The panel index](data_manifest/figure_source_index.csv) and [display conversion index](data_manifest/display_conversions.csv) identify the sources and presentation steps. `SHA256SUMS.txt` covers every distributed file except itself.

## Public inputs and full numerical workflow

[The mouse series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280376) and [the human series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319771) remain at GEO. [geo_files.csv](data_manifest/geo_files.csv) lists the 76 required deposited files, official download URLs, sizes and SHA-256 values. Raw study files are excluded. To inspect the manifest offline, run

```sh
python -B scripts/geo_inputs.py list
```

The following are instructions for a user who elects to acquire the complete inputs and run the numerical work. The full mouse and human workflows were not rerun for version 1.0.0.

```sh
python -B scripts/geo_inputs.py fetch --study GSE280376 --output public_data
python -B scripts/geo_inputs.py fetch --study GSE319771 --output public_data
python -B scripts/geo_inputs.py verify --output public_data
python -B scripts/reproduce.py --config config.example.yaml init
python -B scripts/reproduce.py --config config.example.yaml mouse-all
python -B scripts/reproduce.py --config config.example.yaml human-all
```

For an individual input selection, append `--sample` and its GSM accession to the acquisition or verification command. Use [config.example.yaml](config.example.yaml) to set input, scratch and figure paths. Relative paths resolve against the configuration file's parent. Keep `public_data/` separate from `outputs/numerical/`. The numerical stages verify downloaded bytes before use and write caches, matrices and result tables under the configured workspace. The [workflow guide](docs/reproducibility.md) maps stages to their scientific outputs.

## Resources and scope of testing

The full manifest represents 1,939,716,660 compressed bytes (1.81 GiB). Expanded files, sparse matrices and intermediate caches require additional disk space. The maximum recorded process-memory measurement among earlier completed instrumented stages was approximately 1.58 GiB. This is a per-stage observation. The complete workflow's peak RAM, total scratch space and elapsed time have not been benchmarked in this release environment. Use a CPU workstation, allow room for the inputs and expanded intermediates, and monitor free space before running both studies. The small offline tests need neither the full datasets nor a GPU. The complete artwork and table tests use the five deposited inputs listed above to prepare the four omitted files.

The complete artwork and table replays were byte-identical on the tested environment. The small numerical tests passed there. Those results do not establish independent replay of the entire raw-to-results workflow.

## Software citation and rights

Huang, Bingxin. *CardioScale: Loss- and depth-dependent evaluation of cell-to-spot projection*, version 1.0.0. Software. Peking University Third Hospital. [ORCID 0000-0003-1371-4742](https://orcid.org/0000-0003-1371-4742). [CITATION.cff](CITATION.cff) provides the machine-readable citation. The intended repository address is [github.com/BeingX1997/CardioScale](https://github.com/BeingX1997/CardioScale). This local package does not assert that the repository is publicly accessible. No software DOI or public release date is assigned here.

The manuscript title appears at the start of this README. Cite the original data producers when using their data. [Data and attribution](docs/data_and_attribution.md) lists both GEO series and their associated publications.

The original software is under the [MIT License](LICENSE). Original figures, documentation and derived summary data that the copyright holder can license are under [CC BY 4.0 International](LICENSE-DATA). See [LICENSING.md](LICENSING.md) for the scope and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for upstream data, fonts and dependency notices.
