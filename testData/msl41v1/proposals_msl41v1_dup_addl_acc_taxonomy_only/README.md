# Duplicate accession edge case: taxonomy_only

CREATE on an accession that only the taxonomy row lists (control). Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.914B.N.v1.create_on_taxonomy_only_acc.xlsx`. Row 5 creates *Tombusvirus testus* in genus *Tombusvirus* with accession `JX182425`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

`JX182425` is in the msl41v1 taxonomy row of *Tombusvirus moroccoense*, but not in the VMR at all (its VMR records are `JX197071` "E" and `JN700748` "A"). With no VMR record to say otherwise, the taxonomy match stays an exemplar duplicate. This is the control for `taxonomy_plus_a`.

## Expected result

ERROR `CREATE.DUP_ACC` naming *Tombusvirus moroccoense*, then `CREATE.OK`. Log: `ERROR:1 SUCCESS:1`.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_taxonomy_only
bash regression_test_python.sh dup_addl_acc_taxonomy_only
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
