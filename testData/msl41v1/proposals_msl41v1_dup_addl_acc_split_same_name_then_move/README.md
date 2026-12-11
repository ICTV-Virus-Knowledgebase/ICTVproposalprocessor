# Duplicate accession edge case: split_same_name_then_move

A same-name split assigns an exemplar; a later move claims it. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.917B.N.v1.split_same_name_then_move.xlsx`. Row 5 splits *Silviavirus remus* into *Silviavirus remus* (same name) with `JX846613`; row 6 into *Silviavirus testremus3* with `MZ999999`; row 7 moves *Kayvirus G15* with `JX846613`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

`JX846613` is only an "A" record of *Silviavirus remus* in the VMR (see the `create` case), but row 5 explicitly makes it that species' exemplar. Splits run before moves, so by row 7 the claim is a proposal's, and the "A" record no longer excuses it.

## Expected result

Rows 5 and 6: `SPLIT=.OK` and `SPLIT.OK`. Row 7: ERROR `MOVE.DUP_ACC` naming *Silviavirus remus*; the move is dropped. Log: `ERROR:1 SUCCESS:2`. An earlier draft of the change gave only WARNING `MOVE.DUP_ADDL_ACC`.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_split_same_name_then_move
bash regression_test_python.sh dup_addl_acc_split_same_name_then_move
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
