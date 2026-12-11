# Duplicate accession edge case: split_source_e_plus_other_a

Split child: source exemplar plus another species' "A" record. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.919B.N.v1.split_source_E_plus_other_A.xlsx`. Row 5 splits *Kayvirus JD7* into *Kayvirus testjd3* with `JX878671; JN700748`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

`JX878671` is the source's exemplar, so the split reuse is allowed; `JN700748` is an "A" record of *Tombusvirus moroccoense*, which must still be reported.

## Expected result

WARNING `CREATE.DUP_ADDL_ACC` (`existingSpecies=Tombusvirus moroccoense`), `SPLIT.OK`, INFO `SPLIT.IMPLICIT_ABOLISH`. Log: `WARNING:1 INFO:1 SUCCESS:1`.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_split_source_e_plus_other_a
bash regression_test_python.sh dup_addl_acc_split_source_e_plus_other_a
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
