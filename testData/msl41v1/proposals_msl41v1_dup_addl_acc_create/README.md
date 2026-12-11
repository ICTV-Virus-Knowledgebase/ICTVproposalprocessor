# Duplicate accession edge case: create

CREATE on an accession that the VMR has only as an "A" record. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.911B.N.v1.create_on_A_isolate.xlsx`. Row 5 creates *Silviavirus testremus* in genus *Silviavirus* with accession `JX846613`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

In msl41v1, `JX846613` is in the taxonomy row of *Silviavirus remus* (`genbank_accession_csv`), but the VMR has it only as that species' "A" isolate (Staphylococcus phage vB_SauM_Romulus); the VMR exemplar is `JX846612`. The taxonomy row is out of date, so the match counts as an additional-isolate duplicate, not an exemplar duplicate.

## Expected result

WARNING `CREATE.DUP_ADDL_ACC` (`existingSpecies=Silviavirus remus`), then `CREATE.OK`. Log: `WARNING:1 SUCCESS:1`. Before the change this was ERROR `CREATE.DUP_ACC`.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_create
bash regression_test_python.sh dup_addl_acc_create
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
