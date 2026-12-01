# TCR whole-plasmid analysis — recovery workflow

The script produces **one `PLASMID_REPORT.html` and one `PLASMID_ACTIONS.csv` per sequencing run**. It supports mixed alpha/beta plates, restreaked colonies, original IDT-to-Gibson well relocations, accepted synonymous changes, and the previously defined TCR-beta junction variant.

## Installation

Python 3.10+; install the only runtime dependency:

```powershell
py -m pip install biopython
```

## Layout workbook

Put **one file named `PLATEID_layouts.xlsx`** in `layouts/` for each sequencing run. For example, run `11302026_1198368` uses `layouts/1198368_layouts.xlsx`. Each workbook needs these **five exact worksheet names**:

| Worksheet | Contents |
|---|---|
| `IDT-eBlocks` | Original eBlock plate, including references. Preferred table: columns **well, name, sequence** (e.g. `A1`, `4009-neg-TCR2A`, `ACGT...`). Alternatively, an IDT well/name map can be supplied if `layouts/IDT-eBlocks_v4.xlsx` is also provided as the original sequence reference. |
| `Miniprep Plate` | Physical miniprep positions and colony IDs. Used to test whether a mixed read contains minority alleles characteristic of a *neighboring miniprep well*. |
| `Sequencing Plate` | Physical sequencing positions and colony IDs. Defines the expected sample-to-eBlock association. |
| `Patches` | A **single-column list** of colony IDs for which a patch still exists. No well coordinates. |
| `Glycerols` | A **single-column list** of colony IDs for which a glycerol stock exists. No well coordinates. |

For the **Miniprep Plate** and **Sequencing Plate** tabs, use **either** format:

**Format A: 96-well grid**: columns B–M represent wells 1–12, rows 2–9 represent rows A–H; column A contains A–H and row 1 contains the column numbers. Or supply a simple 12-column × 8-row array in A1:L8 without headings.

**Format B: two-column table**: column headers `well,sample_name` with one colony ID per row, e.g.:

| well | sample_name |
|---|---|
| A1 | A1C1 |
| A2 | B1C1C3 |
| A3 | Blank |

Plate coordinates always refer to physical positions **on that worksheet's plate**. Colony names refer to **Gibson assembly wells**, not unrelocated IDT wells. The script maps Gibson wells back to IDT references using the existing relocation table.

- `A1C1`: colony 1 from Gibson assembly well A1.
- `A1C1C3`: colony 3 restreaked from A1C1.
- `unknown`: unknown provenance. Identifications are suggestions until provenance is independently confirmed.
- `Blank` or an empty cell: unoccupied.
- For **regrowth and stock checking, colony names must match exactly**. `A1C1` and `A1C1C3` are distinct colonies. A stock or patch of the first **does not** establish availability of the second. There is no automatic ancestor/descendant matching.

**Patches and Glycerols tabs** use the following simpler format in **column A only**, starting at cell A1. Both tabs must have the exact header `Colony` (capitalization is not important):

| Colony |
|---|
| A1C1 |
| B1C1C3 |
| D2C2 |

Each row represents **one currently available colony**. Leave a tab with only its `Colony` header if there are no available patches or glycerols. A colony may be listed in both tabs. Duplicate or invalid colony identifiers produce an error. No second column, physical well coordinate, or placeholder rows are needed.

**Important:** The script cannot infer stocks from sequencing results. Patches/Glycerols must accurately record material that still exists. It does not assume all sequenced colonies have been stocked.

## Folder structure

```text
working_folder/
  analyze_tcr_plasmids.py
  layouts/
    1198368_layouts.xlsx
    1198373_layouts.xlsx
    NEWPLATEID_layouts.xlsx
    IDT-eBlocks_v4.xlsx          # optional when references are embedded in each run workbook
  11302026_1198368/
    1198368_summary.csv
    1198368_FASTA_FILES/
    1198368_PER_BASE_DATA/
    results/                      # script creates automatically
```

Run all DATE_PLATEID folders with available matching layout workbooks:

```powershell
py analyze_tcr_plasmids.py
```

Or one run:

```powershell
py analyze_tcr_plasmids.py --data-folder 11302026_1198368
```

Optional `--diagnostics` generates one detailed colony table in `results/diagnostics/`. Normal operation produces only the HTML and CSV. Runtime messages show per-sample progress.

## The eight categories

1. **Verified pairs** — verified pure alpha/beta pairs, regardless of whether one or both members have glycerol stocks. A paired colony still only available as a patch has the exact note `not stocked, still only in patch`. Both the alpha and beta members must be verified for either to enter this category.
2. **Verified and stocked (unpaired)** — pure, expected insert, glycerol exists, partner not yet verified.
3. **Verified, not stocked (unpaired)** — pure, expected insert, patch exists; partner not yet verified (make glycerol stock).
4. **Re-grow from patch** — matching sequence 90–98% mean insert consensus, with minority alleles consistent with a physically adjacent *miniprep* colony; patch exists. Regrow, make glycerol, miniprep, resequence.
5. **Re-grow from glycerol** — same evidence, with glycerol available. Regrow, miniprep, resequence.
6. **Problematic** — failed sequencing, pure insert in a wrong well, or other unresolved identity/purity/QC issue. Review notes and resequence from confirmed material.
7. **Re-streak for isolation** — mean insert consensus 90–98% with an accepted expected sequence, but **no detected contaminant characteristic of an adjacent miniprep well**. The original isolate is likely mixed; restreak to isolate a new colony, then miniprep and resequence. If neither a patch nor a glycerol stock is listed, the Notes column flags that missing source.
8. **Absent** — no satisfactory colony identified and no better available evidence; retransform Gibson assembly.

Category 7 requires enough miniprep mapping and per-base allele data to check for an adjacent contaminant. If that evidence is unavailable, the script flags the sample for follow-up rather than assuming no adjacent source exists.

The HTML action sections show **numbered headings and an explanatory subtitle** for every category with results. For ordinary category 4 and 5 recovery candidates, the Notes column is intentionally left blank; detailed minority-allele statistics are only used internally to choose the category.

**Thresholds at top of script:** `PURE_MEAN_THRESHOLD=98.0` (strictly greater than 98% is pure) and `RECOVERABLE_MEAN_THRESHOLD=90.0` (90–98% only qualifies for miniprep-specific supported recovery). An insert's mean consensus is calculated over its aligned full-length reference region and reported to one decimal place.

The separate plasmid-backbone QC still calculates **median** consensus for 500-bp windows outside the insert; any window below 99% triggers follow-up. A backbone warning prevents calling a plasmid verified even if the insert itself is pure.

**Pairing:** `4009-neg-TCR2A` and `4009-neg-TCR2B` constitute a pair; pair readiness is assessed across **all selected sequencing runs**, so running one plate alone may mark otherwise stocked sequences as unpaired. A pure insert found in a wrong well is *not* considered verified for pair readiness without independent reassessment.

## Outputs

- `PLASMID_ACTIONS.csv` — one row per intended eBlock with the **eight category names**, and short headers: `Colony`, `eBlock`, `Chain`, `IDT well`, `Gibson well`, `Mean %`, `Notes`. Sortable subject, A4B7, TCR number, pair ID, and physical-location columns are also included.
- `PLASMID_REPORT.html` — compact category-by-category action tables and an interactive gallery of **Sequencing**, **Miniprep**, **IDT**, and **Gibson** physical layouts. Patches and glycerols are tracked as colony availability, not fictitious plate diagrams.

**Interpretation caveat:** Neighbor-associated minority alleles support possible well-to-well contamination but do not prove at which laboratory step it occurred. “Verified” means an accepted full-length insert, high mean consensus, known recovery source, intact backbone screen, and no unresolved sample-specific plate-QC warning; whole-plasmid structural verification remains a separate concern.
