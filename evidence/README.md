# Input trace and attribution

The included [50 ms profile](public_eta_50ms.csv) is adapted from M. Tyrovolas, K. Aliev, D. Antonelli and C. Stylios (2024), [UR3 CobotOps](https://doi.org/10.24432/C5J891), UCI Machine Learning Repository. Both the original data and this derived CSV are under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Please retain this attribution and identify further changes. The contributors made the transformations below. The data creators have no stated affiliation with this experiment.

## Rebuild the 2,000 rows

The six experiments use the bundled CSV offline. To verify the conversion, download the original ZIP from the [UCI record](https://archive.ics.uci.edu/dataset/963/ur3%2Bcobotops), keep its bytes unchanged, and run the following from the repository root. Choose a new output directory.

```sh
python -m pip install -r evidence/requirements.txt
python evidence/rebuild.py /path/to/original.zip --out build/uci
```

The ZIP containing `dataset_02052023.xlsx` has SHA-256 `233334eeb5370e594ea621796ca2d693bd4980cc2bb24fa749b1b633a4993c8d`. The script checks this digest before reading the workbook. The generated CSV must match the bundled file byte for byte, including CRLF line endings. The optional output folder also retains the source row numbers and time coordinates.

1. Read the data worksheet with cached values. Decode one JSON string wrapper on a quoted Timestamp. Read the printed Speed_J0 value as a rational. Of 7,409 rows, 863 timestamps were decoded and 54 records were unusable. Missing speeds are never imputed.
2. Break a run at each invalid record, nonpositive time step or gap above two seconds. Select the longest span and break ties by earliest start. Retain the first 100 seconds through the right interpolation endpoint. The selected Excel rows are 2871 through 2971, inclusive.
3. Interpolate linearly at k/20 seconds for k from 0 to 1999. Divide by the largest absolute window speed, 39170429110527/50000000000000. Round the normalized value times one million to the nearest integer, with ties to even.
4. Set the innovation to that integer times 3/800000000 and hold for 50 ms. The four columns are the zero-based index, exact relative seconds, integer score and rational innovation. The bound is 0.00375.

Only the two public-input ablations use the profile. It supplies a repeatable input shape for a mathematical joint model. It provides no robot identification, field trial or physical validation. The raw workbook and original ZIP are omitted.
