## bolt 0.2.19

- Add a `raw_pass` count: DRAGEN caller-level PASS + SAGE novel, before bolt variant filters ([bolt#39](https://github.com/umccr/bolt/pull/39))

- Compute `is_hypermutated` from `raw_pass` and `filtering_type` from the `select_variants` ramp, writing both to `{tumor}.annotation_selection.json` ([bolt#39](https://github.com/umccr/bolt/pull/39))

- Log each `select_variants` ramp and exit when the count stays over `MAX_SOMATIC_VARIANTS` ([bolt#39](https://github.com/umccr/bolt/pull/39))

- Close `cyvcf2.Writer` handles in `set_filter_pass`, `generic_exclude`, `bcftools_stats_prepare`, `transfer_annotations_somatic`, `transfer_annotations_germline`, and `prioritize_sv.run` ([bolt#38](https://github.com/umccr/bolt/pull/38))

- Bump the gpgr image dependency to `r-gpgr ==2.2.13` ([gpgr#105](https://github.com/umccr/gpgr/pull/105))

## bolt 0.2.18

- [28](https://github.com/umccr/bolt/pull/28) - gpgr version bump to 2.2.12 for cancer report hypermutated flag fix

- [17](https://github.com/umccr/bolt/pull/17) - change dragen HRD file optional

- [14](https://github.com/umccr/bolt/pull/14) - gpgr version bump to 2.2.0

- [3](https://github.com/scwatts/bolt/pull/3) - Improve PCGR / CPSR argument handling

- [6](https://github.com/umccr/bolt/pull/6) - Change oncoanalyser v2.0.0 uptade, with switch sv caller from GRIPSS to eSVee
