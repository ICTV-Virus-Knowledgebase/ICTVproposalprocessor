# proposals_msl41v1_accession_format

Regression test for the GenBank accession-format check in `merge_proposal_zips.py` and `merge_proposal_zips.R` (WARNING `XLSX.ACCESSION.BAD_FORMAT`, 2026-12-08; ported to R on 2026-12-09). The proposals are MSL42 submissions whose exemplar accessions aren't GenBank accessions: the ones in `docs/msl42/error_proposals_not_edited/README.md` that started the check, and the two that give RefSeq accessions.

Run it against `current_msl/msl41v1`:

    bash ./regression_test_python.sh accession_format
    bash ./regression_test_og.sh accession_format

## Input

Seven MSL42 workbooks, copied from `MSL42/` on 2026-12-08 without their DOCX files (only the XLSX is needed). Six are identical to the originals in `2026/`. `2026.013S` is the MSL42 working copy, edited on 2026-10-22 (rows 33–34; `docs/snapshots/msl42/edited_proposals/2026.013S.N.v1.Dicistroviridae_29nsp.md`); the edit doesn't touch an accession this case checks. No cell was edited for this test.

## What it tests

After the other `exemplarAccession` rules, each accession of a cell that passes `XLSX.ACCESSION.NOT_A_LIST` is checked against the GenBank formats: 1 letter + 5 digits, 2 letters + 6 or 8 digits, WGS/TSA/TLS (4 letters + 8–10 digits, 6 letters + 9–11 digits), each with an optional `.version`. A `name:` label, a `(n.n)` range and the word `pending` are ignored. Each failing row gets one WARNING whose note lists the cell and the accessions that failed. The row is still processed, so the species is still created.

| Proposal | Rows | Accession that fails | Why |
| --- | --- | --- | --- |
| 2026.004F | 8, 9, 10, 14, 16, 19, 22 | `NC_021858.1` and others | RefSeq, not GenBank. Rows 10, 16, 19 and 22 mix RefSeq with GenBank accessions; only the RefSeq one is listed. Row 22 also has the WGS accession `BTJB01000001`, which passes |
| 2026.013S | 8, 9, 14, 15, 21, 22, 33 | `NC_018570` and others | RefSeq. Row 15 also has `KU754505`, which passes |
| 2026.005A | 24, 25 | `SUB16409500`, `SUB16409501` | NCBI Submission Portal IDs. Rows 20–21 (`JABUBK010000290`, `JABUBK010000395`, WGS) pass |
| 2026.005D | 48 | `C_AA071902/PQ310104` | Two values joined with `/` |
| 2026.007M | 9 | `3369509` (cell `ENA accession: 3369509`) | A taxonomy ID; `ENA accession:` is read as a label |
| 2026.007P | 5 | `PPV054128` (RNA2) | 3 letters + 6 digits: a typo for PV054128. RNA1, RNA3 and RNA4 pass |
| 2026.015M | 25 | `OR6455658135` (S) | 2 letters + 10 digits: OR645565 with `8135` added. L and M pass |

## Expected result

- 20 `XLSX.ACCESSION.BAD_FORMAT` WARNINGs, on the rows above, and no other row gets one. All 208 changes apply. R's log ends with `TOTAL  : 208 changes  from 7 proposals  with ERROR:18 WARNING:20 INFO:25 SUCCESS:208`; Python's has `INFO:27` (the two `XLSX.CODE_MISS` rows below).
- The other messages have nothing to do with the check: 2026.005A's 17 `CREATE.SPECIES_NO_GENOME_COVERAGE` ERRORs and 25 INFOs, 2026.015M row 24's `CREATE.DUP_ACC` (Joá virus, already in *Phlebovirus limboense*), and Python's `XLSX.CODE_MISS` INFO for 2026.005D and 2026.013S (`PYTHON_ONLY` `modern_header_code`).
- R and Python give identical `BAD_FORMAT` rows; their QC files differ only by Python's two `XLSX.CODE_MISS` rows.
