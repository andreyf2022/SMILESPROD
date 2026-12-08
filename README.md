# SMILESPROD

SMILESPROD is a Python command-line tool for generating combinatorial SMILES libraries. It takes one fragment from each input column, concatenates the fragments in column order, and writes each product with a numbered identifier.

Co-created by **Attila Jones** and **Andrey Feklistov**.

## Dependencies

Use Python 3 with NumPy, pandas, and RDKit. Excel input also requires openpyxl.

```sh
python3 -m pip install numpy pandas rdkit
# For Excel input
python3 -m pip install openpyxl
```

## Input and usage

Use a headerless CSV file or the first sheet of an XLSX workbook. Each column defines one fragment position. List alternative SMILES for a position down its column. The script uses `*` and `[At]` as left and right attachment markers, respectively, and removes them before concatenation.

The included `example.csv` has three fragment columns and one combination.

```csv
CC[At],*N[At],*CCO
```

```sh
python3 smilesprod.py example.csv -o products.smi
```

This writes the line shown in `example.smi`. Omit `-o` to print to standard output.

```text
CCNCCO mol_1
```

SMILESPROD is available under the MIT License. See [LICENSE](LICENSE).
