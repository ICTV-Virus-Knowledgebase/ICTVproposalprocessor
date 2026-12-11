# Duplicate accession edge case: move

MOVE onto an accession that the VMR has only as an "A" record. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.912B.N.v1.move_onto_A_isolate.xlsx`. Row 5 moves *Kayvirus G15* (to the same lineage) and gives it accession `JX846613`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

Same accession as the `create` case: listed in *Silviavirus remus*' taxonomy row, but only an "A" record in the VMR.

## Expected result

WARNING `MOVE.DUP_ADDL_ACC` (`existingSpecies=Silviavirus remus`), then `MOVE.OK`. Log: `WARNING:1 SUCCESS:1`. Before the change this was ERROR `MOVE.DUP_ACC`, which drops the move.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_move
bash regression_test_python.sh dup_addl_acc_move
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
