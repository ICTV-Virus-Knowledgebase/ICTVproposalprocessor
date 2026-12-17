# Split: the kept-name species claims its VMR exemplar when its accession cell is blank

A species split into itself (`SPLIT=`) keeps the source's name. Its accession cell is left blank, so its accessions are inherited from taxonomy_node, which can be empty or out of date. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`. Added 2026-12-15.

## Input

`2026.991B.N.v1.Mock_split_kept_species_accessions.xlsx`. Every row's rank is species. Column AN of each row says what the row is for.

| Row | Change | Current → proposed | Accession (AE) |
| --- | --- | --- | --- |
| 5 | Split | *Villovirus Vf33* → *Villovirus Vf33* | *(blank)* |
| 6 | Split | *Villovirus Vf33* → *Villovirus testvf12* | `AB012574` |
| 7 | Split | *Villovirus Vf33* → *Villovirus testvf33* | `AB012573` |
| 8 | Split | *Orthobunyavirus gamboaense* → *Orthobunyavirus gamboaense* | *(blank)* |
| 9 | Split | *Orthobunyavirus gamboaense* → *Orthobunyavirus testgamv* | `L: KM272174; M: KM272175; S: KM272176` |
| 10 | Split | *Orthobunyavirus gamboaense* → *Orthobunyavirus testaljv* | `L: KM272186; M: KM272187; S: KM272188` |
| 11 | Split | *Vectrevirus K1E* → *Vectrevirus K1E* | *(blank)* |
| 12 | Split | *Vectrevirus K1E* → *Vectrevirus testky* | `KY435490` |
| 13 | Create new | → *Vectrevirus testkynew* | `KY435490` |

Reference data for the three source species in `current_msl/msl41v1`:

| Species | taxonomy_node `genbank_accession_csv` | VMR exemplar (E) | VMR additional isolate (A) used here |
| --- | --- | --- | --- |
| *Villovirus Vf33* | `AB012574` (out of date: this is the A isolate) | Vibrio phage Vf33, `AB012573` | Vibrio phage Vf12, `AB012574` |
| *Orthobunyavirus gamboaense* | empty | Gamboa virus, `L: KM272174; M: KM272175; S: KM272176` | Alajuela virus, `L: KM272186; M: KM272187; S: KM272188` |
| *Vectrevirus K1E* | `AM084415; KY435490` (`KY435490` is in no VMR record) | `AM084415` | none |

Rows 5–10 are the mock written for this fix. Rows 11–13 were added to it with openpyxl on 2026-12-15. To rebuild it, copy an msl41v1 test workbook such as `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`, clear rows 5 and below of the "Proposal Template" sheet, and fill in the rows above. Current lineage goes in columns A–O, proposed lineage in P–AD, the accession and descriptive columns (from the VMR records) in AE–AK, the change in AL, the rank in AM and comments in AN. Only the XLSX is needed; there is no DOCX.

## What it tests

When a split line keeps the source's name, the kept species claims the accessions it keeps. A later split child of the same source that asks for a claimed accession gets ERROR `SPLIT.REUSE_ACC`. With the accession cell blank, the kept species claims both its inherited taxonomy_node value and its VMR exemplar accessions. Before this fix it claimed only the taxonomy_node value.

- **Rows 7 and 9 (the defect):** each child asks for its source's VMR exemplar, which the kept species still holds. For Vf33 taxonomy_node has a different accession; for gamboaense it has none. Before the fix both rows were `SPLIT.OK`.
- **Rows 6 and 10 (controls):** a new species from an "A" isolate of the source is a normal split. It must stay a WARNING. Row 6's accession is also Vf33's out-of-date taxonomy_node value.
- **Rows 12 and 13 (taxonomy_node still counts):** `KY435490` is only in K1E's taxonomy_node value. The kept K1E still claims it (row 12), and a plain create still finds it taken (row 13). These results are the same as before the fix.

## Expected result

| Row | Result |
| --- | --- |
| 5, 8, 11 | `SPLIT=.OK` |
| 6, 10 | WARNING `CREATE.DUP_ADDL_ACC` naming the source, then `SPLIT.OK` |
| 7 | ERROR `SPLIT.REUSE_ACC`, "already reused on 2026.991B:5" |
| 9 | ERROR `SPLIT.REUSE_ACC`, "already reused on 2026.991B:8" |
| 12 | ERROR `SPLIT.REUSE_ACC`, "already reused on 2026.991B:11" |
| 13 | ERROR `CREATE.DUP_ACC` naming *Vectrevirus K1E*, then `CREATE.OK` |

Row 13's ERROR is a soft error in the harness's default `validate` mode: the species is still created. `--mode=final` drops it.

Run from the repository root:

```sh
bash regression_test_og.sh split_kept_species_accessions
bash regression_test_python.sh split_kept_species_accessions
```

The harnesses compare only the QC report and log, not `msl.tsv` or `msl_load.sql`. R and Python give identical results.
