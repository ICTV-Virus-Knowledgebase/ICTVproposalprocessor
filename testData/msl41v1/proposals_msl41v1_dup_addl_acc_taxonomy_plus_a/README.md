# Duplicate accession edge case: taxonomy_plus_a

Each shared accession is judged on its own. Synthetic test only; not an approved taxonomic proposal. Run against `current_msl/msl41v1`.
Part of the cases for the VMR "A" record warnings (2026-12-11); see [../dup_addl_acc_cases.md](../dup_addl_acc_cases.md).

## Input

`2026.915B.N.v1.create_on_taxonomy_acc_plus_A.xlsx`. Row 5 creates *Tombusvirus testus* with `JX182425; JN700748`.

The workbook was made from `proposals_msl41v1_new_species_using_abolished_acc/2026.030B.Kagunavirus_3ns.xlsx`: rows 5 and below of the "Proposal Template" sheet were cleared and refilled with openpyxl (2026-12-11). Only the XLSX is needed; there is no DOCX.

## What it tests

`JX182425` matches *Tombusvirus moroccoense*'s taxonomy row and has no VMR record; `JN700748` is that species' "A" record. The "A" record for one accession must not excuse the taxonomy match on the other.

## Expected result

Same as `taxonomy_only`: ERROR `CREATE.DUP_ACC` naming *Tombusvirus moroccoense*, then `CREATE.OK`. Log: `ERROR:1 SUCCESS:1`. An earlier draft of the change reported only WARNING `CREATE.DUP_ADDL_ACC`.

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc_taxonomy_plus_a
bash regression_test_python.sh dup_addl_acc_taxonomy_plus_a
```

The harnesses run in the default `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
ERROR `CREATE.DUP_ACC` is a soft error in this mode: the species is still created, and only `--mode=final` drops it.
The R and Python baselines match (`regression_compare_r_python.sh dup_addl_acc`).
