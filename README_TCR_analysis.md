# TCR plasmid sequencing — standardized layouts

Install Biopython once: `py -m pip install biopython`.

## Layouts for every sequencing plate

Create one **required sequencing CSV** and one **optional miniprep CSV** for each sequencing plate ID. Both use precisely the same two-column format:

```csv
well,sample_name
A1,A1C1
A2,B1C1C3
A3,Blank
```

- `well` is the physical well on **that** plate (A1 through H12).
- `sample_name` is the original colony identifier (`A1C1`, restreaked `B1C1C3`, `unknown`, etc.).
- `Blank` or an empty name means no sample. You may include all 96 positions or just occupied wells.
- The sequencing well automatically determines sample number (A1=1, B1=13, H12=96).
- The optional miniprep CSV gives the location of the **same sample names** on their independently arranged miniprep plate.
- The original cloning relocations (e.g., assembly D2 → IDT A10) remain recognized.
- TCRα and TCRβ may coexist on any plate.

**No third CSV column is required.** The miniprep plate is provided as its own 96-well map.

## Folder structure

```text
working_folder/
  analyze_tcr_plasmids.py
  layouts/
    IDT-eBlocks_v4.xlsx
    1198368_layout.csv         # sequencing map
    1198368_miniprep.csv       # optional miniprep map
    1198373_layout.csv
    1198373_miniprep.csv
    NEWPLATEID_layout.csv
    NEWPLATEID_miniprep.csv    # optional
  10282026_1198368/
    1198368_summary.csv
    1198368_FASTA_FILES/
    1198368_PER_BASE_DATA/
  DATE_NEWPLATEID/
    ...
```

The ZIP includes **converted layouts for both original plates** (all four CSVs), made from your previous four-sheet Excel workbook. Place those CSVs in `layouts/`. The original `Miniprep sequencing.xlsx` can remain for reference, but the script no longer reads it.

The included `mixed_plate_layout.csv` represents your new 67-sample plate. Rename it to `NEWPLATEID_layout.csv` with the actual plate ID; create `NEWPLATEID_miniprep.csv` only when you have a miniprep map.

## Run

To process all dataset folders with matching plate layouts:

```powershell
py analyze_tcr_plasmids.py
```

To process one:

```powershell
py analyze_tcr_plasmids.py --data-folder 11212026_1234567
```

Optional `--diagnostics` writes detailed colony-level evidence. Sequence-purity thresholds at the script's top remain adjustable. **There is no plate-chain map or `--plate-chain` argument.** Each sample determines its own TCR chain.

## Output

Inside each dataset's `results/`:

- `TCRa_REPORT.html`, `TCRb_REPORT.html`: human-readable decisions and a gallery of sequencing, miniprep (if provided), and Gibson plates.
- `TCRa_ACTIONS.csv`, `TCRb_ACTIONS.csv`: one action per intended eBlock.
- `UNKNOWN_IDENTIFICATION.csv`: only when an unknown sample occurs; unique sequence identification or explicit ambiguity and nearest matches.

The script shows per-sample progress. It still accepts full-length expected inserts with the defined TCRβ junction G→A variant and synonymous substitutions. Insert consensus >98% is ready; >90% can be purified. Outside-insert 500 bp median-consensus windows below 99% are flagged. Provider-reported `Fail` is treated as no plasmid.

An identified `unknown` sequence does **not** independently establish physical colony provenance; confirm the recovered isolate before expansion.
