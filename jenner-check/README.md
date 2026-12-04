# Jenner compatibility bundles

This directory was added by a pull request from the
[Jenner](https://jenneranalytics.com) project. Each `tNNN_*` subdirectory
is a self-contained bundle built from a program in this repository, so you
can confirm that [Jenner](https://jenneranalytics.com) — a SAS-compatible
engine — runs your power and sample-size code and produces the same
numbers your SAS installation does.

## What's in here

```
jenner-check/
├── README.md         # this file
├── run_jenner.sh     # mac/linux runner
├── run_jenner.bat    # windows runner (single-file mode)
├── run_jenner.sas    # pure-SAS runner (no shell needed)
└── tNNN_<name>/
    ├── script.sas    # the SAS under test, adapted from your repo
    ├── autoexec.sas  # options + any setup the bundle needs
    ├── expected.json # frozen stable fields from a passing run
    ├── expected/     # human-readable snapshot (log, listing, file URLs)
    └── meta.json     # which source file the bundle came from
```

## How to run it

From inside `jenner-check/`:

```bash
./run_jenner.sh --list                          # list the bundles
./run_jenner.sh t001_bioequivalence_singlesequence   # run one
./run_jenner.sh --all                           # run them all
```

The runner concatenates `autoexec.sas` and `script.sas`, submits them to
the Jenner API, and prints the status, log, and listing for a quick check.
On Windows use `run_jenner.bat`; with a local Jenner install you can also
run `run_jenner.sas` directly.

You can also paste any of these scripts straight into the hosted workspace
at [jenneranalytics.com](https://jenneranalytics.com).

## The bundles

| Bundle | Source program | What it exercises |
|---|---|---|
| `t001_bioequivalence_singlesequence` | `bioequivalence/bioequivalence_singlesequence.sas` | PROBT/TINV power for a log-normal PK equivalence trial |
| `t002_macro_clopperpearson_samplesize` | `power_ExactBinomialTest.sas` | `%clopperpearson` (BETAINV) + PROBBNML sample-size search |
| `t003_survival_ci_events_power` | `programs/Survival_CI_ExpectedNoEvents_Power_Samplesize.sas` | Cox/exponential expected-events, HR precision, power |
| `t004_meta_analysis_cluster_power` | `programs/diff_proportiop_before_after_varying_over_clusters_with_varyingclustersize.sas` | inverse-variance meta-analysis of cluster proportions |
| `t005_lognormal_icc_estimation` | `programs/lognormal.sas` | ICC from median/Q1/Q3 via PROC MEANS `output=` |

## Don't want future PRs from us?

Comment `no-more-prs` (case-insensitive) anywhere on the PR, or open an
issue titled `jenner-check: opt out`, and we'll stop.
