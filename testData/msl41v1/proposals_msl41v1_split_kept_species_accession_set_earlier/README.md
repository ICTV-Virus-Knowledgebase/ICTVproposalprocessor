# Split: the kept-name species doesn't claim its VMR exemplar when an earlier line set its accession

A species split into itself (`SPLIT=`) with a blank accession cell claims its VMR exemplar accessions, because its inherited taxonomy_node value can be empty or out of date (`proposals_msl41v1_split_kept_species_accessions`). This case covers the exception: an earlier line in the same MSL already set the species' accession. That value, in the working MSL, is what the kept species holds, so it claims only that one and leaves its old VMR exemplar to the split children. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`. Added 2026-12-16.

## Input

`2026.990B.N.v1.Mock_split_accession_examples_variant.xlsx`. Every row's rank is species.

| Row | Change | Current → proposed | Accession (AE) |
| --- | --- | --- | --- |
| 5 | Merge | *Orthobunyavirus gamboaense* → *Orthobunyavirus gamboaense* | `ZZ990012.1` |
| 6 | Split | *Orthobunyavirus gamboaense* → *Orthobunyavirus gamboaense* | *(blank)* |
| 7 | Split | *Orthobunyavirus gamboaense* → *Orthobunyavirus testc* | `L: KM272174.1` |

The column AN comments are left over from the workbook this one was made from (for example "AE7 is intentionally blank" on row 5, whose cell isn't blank). Go by the table above.

Reference data in `current_msl/msl41v1`: *Orthobunyavirus gamboaense* has no taxonomy_node accession. Its VMR exemplar (E) is Gamboa virus, `L: KM272174; M: KM272175; S: KM272176`.

## What it tests

Row 5, a same-name merge, sets gamboaense's accession to `ZZ990012.1` and marks it as set by a proposal. Row 6 leaves the cell blank, so the kept species keeps `ZZ990012.1`. Row 7's child asks for the L segment of the old VMR exemplar, which the kept species no longer holds.

The kept species claims its VMR exemplar only when the cell is blank **and** no earlier line in this MSL set its accession. Without the second condition row 6 claimed `KM272174/5/6`, and row 7 got a false ERROR `SPLIT.REUSE_ACC` ("already reused on 2026.990B:6"). The rule matches the one `dup_matches_only_additional_isolate` uses: the working MSL first, for values a proposal line set; the VMR only for values inherited unchanged from taxonomy_node.

## Expected result

| Row | Result |
| --- | --- |
| 5 | `MERGE=.OK` |
| 6 | `SPLIT=.OK` |
| 7 | `SPLIT.OK` |

Run from the repository root:

```sh
bash regression_test_og.sh split_kept_species_accession_set_earlier
bash regression_test_python.sh split_kept_species_accession_set_earlier
```

The harnesses compare only the QC report and log, not `msl.tsv` or `msl_load.sql`. R and Python give identical QC results (checked by running both scripts directly on 2026-12-16).
