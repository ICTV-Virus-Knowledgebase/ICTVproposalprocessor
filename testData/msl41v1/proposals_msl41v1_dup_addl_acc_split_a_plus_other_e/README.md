# Duplicate accession edge case: split_a_plus_other_e

Split child: source "A" accession plus another species' VMR exemplar. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.916B.N.v1.split_A_plus_other_E.xlsx`. Row 5 splits *Orthobunyavirus gamboaense* into *Orthobunyavirus testc* with `KM272183; JX197071`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

`KM272183` is an "A" isolate of the source; `JX197071` is the VMR exemplar of *Tombusvirus moroccoense* (whose out-of-date taxonomy row lists `JX182425` instead, so no taxonomy row matches). The split exception covers the source's own accessions, not another species' exemplar.

## Expected result

ERROR `CREATE.DUP_ACC` (`existingSpecies=Tombusvirus moroccoense`), `SPLIT.OK` (soft error), INFO `SPLIT.IMPLICIT_ABOLISH`. Log: `ERROR:1 INFO:1 SUCCESS:1`. Before the change the split exception accepted it with no message, even in final mode.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_split_a_plus_other_e
bash regression_test_python.sh dup_addl_acc_split_a_plus_other_e
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
