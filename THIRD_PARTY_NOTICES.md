# Third-party notices

## Public cardiac spatial data

| Deposit | Source and associated research |
| --- | --- |
| [GSE280376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280376) | Mouse cardiac Xenium measurements and deposited annotations from Chan and colleagues. See [the source study](https://doi.org/10.1038/s44161-025-00739-6). |
| [GSE319771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319771) | Human cardiac Xenium measurements from Neyazi and colleagues. See [the source study](https://doi.org/10.1161/CIRCULATIONAHA.126.079304). |

Retain the credit of the original submitters. [The sample index](data_manifest/studies.csv) and [input file manifest](data_manifest/geo_files.csv) give the GSM records, official download locations and integrity information. The repository does not distribute the deposited data archives, original study images or article files.

The [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) describes NCBI's distribution policy and the rights submitters may retain. The two studies do not provide a separate data license in the checked GEO records. The mouse research article carries CC BY 4.0. The [human research article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13286120/) carries CC BY-NC-ND 4.0. These article licenses do not establish a license for the files deposited at GEO. Neither CardioScale project license grants new rights to source observations, specimen aliases, labels or images.

Figure 1B uses segmented-cell centers from GSM8595803 and GSM9526112. The mouse field in Figure 1C includes selected transcript positions, centroids and cell outlines. The coordinate measurements remain attributable to their depositors. The two complete numerical coordinate sources are obtained locally from verified official inputs. Figure S1D and Supplementary Table S14 retain deposited annotation labels and reported frequencies alongside CardioScale summaries. The two complete files containing the original annotation dictionary are also assembled locally. The ZIP retains CardioScale’s own summary values and the row identifiers needed for that assembly. The small gene example includes selected observed counts. Public GSM titles, dates, platform and tissue facts in `example_data/study/` identify the source records. CardioScale's own aggregation, estimates and plot design have the scope stated in [LICENSING.md](LICENSING.md).

## Dependency software

The Python packages are external dependencies. There are no redistributed wheels, native libraries or vendored dependency trees. Copyrights and license texts in the installed distributions continue to apply, including notices for any bundled subcomponents.

| Dependency | Upstream license information |
| --- | --- |
| [NumPy](https://numpy.org/doc/stable/license.html), [SciPy](https://scipy.org/), [pandas](https://pandas.pydata.org/about/licenses.html) | BSD family |
| [Shapely](https://pypi.org/project/shapely/), [h5py](https://pypi.org/project/h5py/), [psutil](https://pypi.org/project/psutil/) | BSD-3-Clause |
| [Apache Arrow / PyArrow](https://arrow.apache.org/) | Apache-2.0 |
| [Matplotlib](https://matplotlib.org/stable/project/license.html) | Matplotlib's PSF-based license |
| [Pillow](https://pillow.readthedocs.io/en/stable/about.html#license) | MIT-CMU |
| [PyYAML](https://pyyaml.org/wiki/PyYAML) | MIT |

## Fonts and standard license texts

The PDFs embed DejaVu Sans and DejaVu Sans Bold font subsets. [The unaltered DejaVu notice](docs/third_party/DejaVu-fonts-LICENSE.txt) contains the Bitstream Vera and Arev notices and the status of DejaVu modifications. The license on a figure does not replace the terms for the embedded font software.

[LICENSE](LICENSE) uses the [standard MIT License](https://opensource.org/license/mit). [LICENSE-DATA](LICENSE-DATA) includes the [official Creative Commons English legal text](https://creativecommons.org/licenses/by/4.0/legalcode.en). These instruments retain their own provenance.
