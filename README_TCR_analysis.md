# TCR whole-plasmid analysis — recovery workflow

The script produces **one combined `results/PLASMID_REPORT.html` and one combined `results/PLASMID_ACTIONS.csv` for all sequencing datasets analyzed in the same invocation**, saved under the parent working directory (next to the script). **Every sequencing sample appears in its own row**, even if a second colony contains a better match to the same eBlock. If an eBlock has no sequenced colony across any included run, it receives an `Absent` placeholder row only after all plates have been considered. The CSV has a `Preferred` column identifying the best actionable colony for each eBlock; other sequenced colonies remain visible. It supports mixed alpha/beta plates, restreaked colonies, original IDT-to-Gibson well relocations, accepted synonymous changes, and the previously defined TCR-beta junction variant.

## Installation

Python 3.10+; install the only runtime dependency:

```powershell
py -m pip install biopython
```

## Layout workbook

Put **one file named `PLATEID_layouts.xlsx`** directly in the root of its sequencing dataset folder. For example, run `11302026_1198368` uses `11302026_1198368/1198368_layouts.xlsx`. Each workbook needs these **five exact worksheet names**:

| Worksheet | Contents |
|---|---|
| `IDT-eBlocks` | Original eBlock plate, including references. Preferred table: columns **well, name, sequence** (e.g. `A1`, `4009-neg-TCR2A`, `ACGT...`). Alternatively, an IDT well/name map can be supplied if `IDT-eBlocks_v4.xlsx` in the same dataset folder is also provided as the original sequence reference. |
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
  11302026_1198368/
    1198368_layouts.xlsx         # required five-tab workbook for this dataset
    IDT-eBlocks_v4.xlsx          # optional when reference sequences are embedded
    1198368_summary.csv
    1198368_FASTA_FILES/
    1198368_PER_BASE_DATA/
    results/                      # script creates automatically
```

Run all DATE_PLATEID folders, each with its matching layout workbook at the dataset root:

```powershell
py analyze_tcr_plasmids.py
```

Or one run:

```powershell
py analyze_tcr_plasmids.py --data-folder 11302026_1198368
```

Optional `--diagnostics` generates one detailed colony table in `results/diagnostics/`. Normal operation produces only the HTML and CSV. Runtime messages show timed progress every 10 samples, followed by final per-colony classifications.

## The eight categories

1. **Verified pairs** — verified pure alpha/beta pairs, regardless of whether one or both members have glycerol stocks. A paired colony still only available as a patch has the exact note `not stocked, still only in patch`. Both the alpha and beta members must be verified for either to enter this category.
2. **Verified and stocked (unpaired)** — pure, expected insert, glycerol exists, partner not yet verified.
3. **Verified, not stocked (unpaired)** — pure, expected insert, patch exists; partner not yet verified (make glycerol stock).
4. **Re-grow from patch** — impure insert with a supported minority-allele match to one of the **eight surrounding miniprep wells** (including diagonals), and an exact-ID patch but no glycerol stock. Regrow from patch, prepare glycerol stock, miniprep, and resequence.
5. **Re-grow from glycerol** — impure insert with an adjacent-miniprep minority-allele match and an exact-ID glycerol stock. Regrow, miniprep, and resequence. The match is consistent with miniprep-stage carryover but does not prove it.
6. **Problematic** — failed sequencing, convincingly pure wrong insert, unresolved sequencing/identity QC, or missing data that prevent determining whether an impure colony needs regrowth or restreaking.
7. **Re-streak for isolation** — impure insert **without a detected minority-allele match to any of the eight surrounding miniprep wells**. Restreak from its existing glycerol stock (preferred if listed) or patch and re-pick a colony, then miniprep and resequence. This includes impure glycerol-stocked colonies, even with mean consensus well below 90%.
8. **Absent** — no sequenced colony for an eBlock, or an impure colony without any exact-ID patch or glycerol source; retransform Gibson assembly. Existing sequencing rows remain visible.

A missing miniprep map or per-base allele data means the adjacent-well question **cannot be assessed**; it is not treated as a negative match. Such samples are classified **Problematic** with an explicit QC explanation rather than assuming either regrowth or restreaking is appropriate.

## Reading the report

- **Colony-level results:** Each sequenced sample gets its own CSV/HTML row. For example, `A7C1` and `B3C2C1` never replace one another, even if both involve the A7 insert.
- **Expected versus observed:** `eBlock` and `IDT well` identify what the submitted colony *should* contain. `Matched eBlock` identifies a different insert if a unique full-length match was detected.
- **Mean %:** Mean insert consensus from the per-base file for the expected insert, or for the identified alternative when the sample is a confirmed wrong-insert match. A missing mean is not silently interpreted as zero.
- **Preferred:** `Yes` marks the strongest actionable candidate for that eBlock. Poor or failed samples are never marked preferred, but remain listed.
- **Exact stock IDs:** `A1C1` and `A1C1C3` are different colonies. A glycerol of one does not confer stock status on the other.
- **Adjacent miniprep contamination:** The CSV, HTML tables, and sequencing/miniprep tooltips say whether there is a supported alternate-allele match to any of the **eight adjacent miniprep positions, diagonals included**, identifying the well and colony where found. They display **contaminant not from adjacent well; colony may be mixed** for a negative match and **Cannot assess** for missing map or allele data. When no contamination check is needed, this field is left blank. A negative match suggests, but does not prove, a mixed source stock/patch; the source of contamination cannot be definitively established from these data alone.
- **Plate galleries:** Sequencing and miniprep well colors correspond to **that colony's own** results; they do not inherit the action recommended for another colony assigned to the same eBlock.
- **Caution:** Regrowth and restreaking are proposed recovery actions, not proof of a correct stored insert. Every recovered colony requires independent resequencing.


## CPU parallelization and performance tracking

- **Automatic CPU detection:** The script detects the number of logical CPUs available to the Python process at runtime (respecting process affinity when supported). It uses up to `min(samples, available CPUs − 2, 12)` processes, with a minimum of one. The 12-process safety cap limits memory overhead; this is **not** an assumption that the computer has 12 or 16 CPUs. Change the cap in `write_actionable_reports` only if profiling on your machine justifies it.
- **Parallel work:** Independent per-colony alignment, insert purity, preliminary backbone QC, and sequencing-neighbor checks run in separate processes. Cross-colony plate QC, miniprep adjacency classification, and alpha/beta pairing remain after the sample stage, so results are consistent.
- **Fast exact matching:** The typical case (an exact full-length insert, possibly on the reverse strand or spanning the circular plasmid origin) is detected without running expensive dynamic-programming alignment. Non-exact sequences still get the same permitted synonymous/junction matching and fallback diagnostic alignments.
- **Console performance metrics:** Every ten completed colonies, the console shows elapsed analysis time, the latest sample's processing time, and mean time per sample. At the end of that stage it shows wall time, combined worker CPU time, median time per sample, and the three slowest colonies. Plate-level QC, final report generation, and total runtime are also timed. **Combined worker CPU time can exceed wall time when workers run concurrently.**
- **Interpretation:** For small plates, starting worker processes—particularly on Windows—can outweigh the speedup. The script remains single-process when only one worker is appropriate. Full speedup depends on sample difficulty, disk throughput, and available RAM. Exact matching optimization does not loosen sequence-acceptance criteria.

Terminal output during read processing prints only progress every 10 samples (and at completion). Once cross-sample QC and cross-run pairing finish, the script prints **final colony classifications** in sequencing-well order, with one-decimal purity and a concise adjacent-miniprep status (detected with well/colony, not detected, or cannot assess (blank when a check is not needed)). Full allele evidence remains in HTML/CSV. The HTML action sections show **numbered headings and an explanatory subtitle** for every category with results. For ordinary category 4 and 5 recovery candidates, the Notes column stays concise. The separate **Adjacent miniprep contamination** column makes the supporting evidence understandable without cluttering Notes.

**Single insert-purity threshold:** `PURE_MEAN_THRESHOLD=98.0` (strictly greater than 98% means pure). The previous `USABLE_MEAN_THRESHOLD` (65%) and `RECOVERABLE_MEAN_THRESHOLD` (90%) have been removed. A measured impure insert is triaged by **adjacent-well allele evidence and exact-ID recovery sources**, not by further purity bands. Mean insert consensus is reported to one decimal place. The separate backbone median-consensus threshold is retained for backbone QC.

The separate plasmid-backbone QC still calculates **median** consensus for 500-bp windows outside the insert; any window below 99% triggers follow-up. A backbone warning prevents calling a plasmid verified even if the insert itself is pure.

**Pairing:** `4009-neg-TCR2A` and `4009-neg-TCR2B` constitute a pair; pair readiness is assessed across **all selected sequencing runs**. The combined HTML has a **Verified alpha–beta pairs** table listing selected alpha and beta colonies side by side with their sequencing plate IDs. A run with only an alpha plate will not invent results for a beta plate that was not provided. A pure insert found in a wrong well is *not* considered verified for pair readiness without independent reassessment.

## Outputs

- `results/PLASMID_ACTIONS.csv` — one combined file under the parent working directory, with a `Plate` column to identify each colony's sequencing dataset; one row per **sequenced colony**, plus placeholders for expected eBlocks with no submitted colonies, with the **eight category names**, and short headers: `Colony`, `eBlock`, `Chain`, `IDT well`, `Gibson well`, `Mean %`, `Notes`. Sortable subject, A4B7, TCR number, pair ID, and physical-location columns are also included.
- `results/PLASMID_REPORT.html` — one combined HTML under the parent working directory with a side-by-side verified alpha–beta pair summary, compact category-by-category action tables and an interactive gallery of **Sequencing** and **Miniprep** physical layouts for EACH input plate, plus shared **IDT** and **Gibson** layouts. Patches and glycerols are tracked as colony availability, not fictitious plate diagrams.

**Interpretation caveat:** Neighbor-associated minority alleles support possible well-to-well contamination but do not prove at which laboratory step it occurred. “Verified” means an accepted full-length insert, high mean consensus, known recovery source, intact backbone screen, and no unresolved sample-specific plate-QC warning; whole-plasmid structural verification remains a separate concern.

## Failed-sequencing tooltips and retransformation plate

For colonies whose provider sequencing failed or yielded no sequence files, the physical sequencing and miniprep plate hover text says simply **`sequencing failed`**. It does not display an unavailable purity.

A separate, always-visible **Gibson assemblies to retransform** 8×12 plate appears at the very bottom of the combined HTML report. Red-highlighted wells indicate the physical Gibson assembly positions to retransform (including the IDT/Gibson relocations), considering all input sequencing plates together. This map is based on all sequencing datasets processed together: an assembly is highlighted only if **all** of its reported colony outcomes are **Absent**. An assembly with a failed sequencing result classified as **Problematic**, or any verified/recoverable colony, is **not** automatically called for retransformation. The existing tabbed Gibson assembly map remains unchanged.

## Combined multi-plate analysis and output location

Keep each `DATE_PLATEID` sequencing directory separate, with its own `PLATEID_layouts.xlsx` in that directory's root. Run `py analyze_tcr_plasmids.py` from the parent folder to analyze **all** detected sequencing datasets together. You may supply multiple `--data-folder` options to select a subset; the chosen plates are still combined into exactly one output.

Example:

```text
TCRBuilder/
  analyze_tcr_plasmids.py
  11302026_1198368/
    1198368_layouts.xlsx
    1198368_summary.csv
    1198368_FASTA_FILES/
    1198368_PER_BASE_DATA/
  11302026_1198373/
    1198373_layouts.xlsx
    1198373_summary.csv
    1198373_FASTA_FILES/
    1198373_PER_BASE_DATA/
  results/
    PLASMID_REPORT.html
    PLASMID_ACTIONS.csv
```

Each sequence retains its original `Plate` and physical well coordinates. Sequences with the same colony name on different plates remain separate records. Alpha–beta pairing, preferred-colony selection, missing eBlocks, and Gibson retransformation decisions are made globally after all plates are analyzed. The HTML contains separate sequencing and miniprep gallery tabs for each input plate, a common IDT/Gibson map, and a side-by-side alpha/beta pair table. The CSV contains a `Plate` column, and the HTML category tables identify the source plate. Legacy per-plate `PLASMID_REPORT.html` and `PLASMID_ACTIONS.csv` files are removed to avoid contradictory reports; other data and optional diagnostics are left unchanged.

All datasets must use identical eBlock names and reference sequences for the same IDT wells. The script stops with an explicit error instead of combining incompatible reference maps.
