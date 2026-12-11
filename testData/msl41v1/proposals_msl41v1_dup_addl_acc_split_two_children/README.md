# Duplicate accession edge case: split_two_children

Two split children claim the same "A" accession of the source. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.913B.N.v1.split_two_children_same_A.xlsx`. Rows 5 and 6 split *Orthobunyavirus gamboaense* into *Orthobunyavirus testa* and *Orthobunyavirus testb*, both with `L: KM272183; M: KM272184; S: KM272185`, an "A" isolate of *O. gamboaense* in the VMR.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

The first child may take the source's "A" isolate (a warning). The second child then duplicates the first child's new exemplar, which the split exception must not excuse.

## Expected result

Row 5: WARNING `CREATE.DUP_ADDL_ACC` (`existingSpecies=Orthobunyavirus gamboaense`), `SPLIT.OK`. Row 6: ERROR `CREATE.DUP_ACC` naming *Orthobunyavirus testa*, `SPLIT.OK` (soft error), and INFO `SPLIT.IMPLICIT_ABOLISH` for the source. Log: `ERROR:1 WARNING:1 INFO:1 SUCCESS:2`. An earlier draft of the change created the second child with no message at all.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_split_two_children
bash regression_test_python.sh dup_addl_acc_split_two_children
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
