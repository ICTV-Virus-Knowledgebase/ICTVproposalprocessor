# Duplicate accession cases: VMR "A" records

All workbooks below are synthetic tests against `current_msl/msl41v1`, added 2026-12-11.

A proposal's exemplar accession that matches only a VMR "A" (additional isolate) record is reported as WARNING
`CREATE.DUP_ADDL_ACC` or `MOVE.DUP_ADDL_ACC`, and the change is still applied. A match to an exemplar ("E") record,
or to an exemplar in the working taxonomy, stays ERROR `CREATE.DUP_ACC` or `MOVE.DUP_ACC`. The same split applies to
abolished accessions (`*.ABOLISHED_ADDL_ACC`) once `abolished_accessions.tsv` has an `isolate_type` column; no case
covers that yet.

| Directory suffix (`proposals_msl41v1_dup_addl_acc_…`) | Coverage |
| --- | --- |
| [create](proposals_msl41v1_dup_addl_acc_create/README.md) | CREATE on an accession that the VMR has only as an "A" record |
| [move](proposals_msl41v1_dup_addl_acc_move/README.md) | MOVE onto an accession that the VMR has only as an "A" record |
| [split_two_children](proposals_msl41v1_dup_addl_acc_split_two_children/README.md) | Two split children claim the same "A" accession of the source |
| [taxonomy_only](proposals_msl41v1_dup_addl_acc_taxonomy_only/README.md) | CREATE on an accession that only the taxonomy row lists (control) |
| [taxonomy_plus_a](proposals_msl41v1_dup_addl_acc_taxonomy_plus_a/README.md) | Each shared accession is judged on its own |
| [split_a_plus_other_e](proposals_msl41v1_dup_addl_acc_split_a_plus_other_e/README.md) | Split child: source "A" accession plus another species' VMR exemplar |
| [split_same_name_then_move](proposals_msl41v1_dup_addl_acc_split_same_name_then_move/README.md) | A same-name split assigns an exemplar; a later move claims it |
| [split_source_e_plus_other_e](proposals_msl41v1_dup_addl_acc_split_source_e_plus_other_e/README.md) | Split child: source exemplar plus another species' VMR exemplar |
| [split_source_e_plus_other_a](proposals_msl41v1_dup_addl_acc_split_source_e_plus_other_a/README.md) | Split child: source exemplar plus another species' "A" record |

Run from the repository root:

```sh
bash regression_test_og.sh dup_addl_acc
bash regression_test_python.sh dup_addl_acc
```

The harnesses run in `validate` mode and compare only the QC report and log, not `msl.tsv` or `msl_load.sql`.
Final-mode behavior (a `CREATE.DUP_ACC` child being dropped) is not checked automatically.
