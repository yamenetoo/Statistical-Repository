## Resubmission preparation

Revised initial submission of StressSystems, following the CRAN review email of 2026-12-22. The requested DESCRIPTION reference formatting has been addressed.

## Changes

* Added the published book identifier to DESCRIPTION and clarified the independence and distribution assumptions.
* Improved support handling, parameter and simulation validation, and accounting for failed replications.
* Added regression tests and a dedicated Windows, macOS and Linux check workflow.

## Test environments and R CMD check results

Interim verified results for package source commit `053193e4288f519f8ecff9500ee116fa7f3c968b`, from [GitHub Actions run 51334688274](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51334688274):

| Environment | R | Errors | Warnings | Notes |
| --- | --- | ---: | ---: | ---: |
| Windows Server 2022 x64 | 4.6.2 | 0 | 0 | 0 |
| Ubuntu 26.04.1 LTS x86_64 | 4.6.2 | 0 | 0 | 1 |
| Ubuntu 26.04.1 LTS x86_64 | devel (4.7.0) | 0 | 0 | 0 |
| macOS | release | pending | pending | pending |

Linux release NOTE: HTML validation skipped because the `tidy` command was unavailable, and math rendering validation skipped because the `V8` package was unavailable. PDF manual generation, examples, tests and vignette rebuilding passed. The CI workflow now installs both missing validation tools for the full Linux release check. Await the rerun before recording final results.

The preceding source revision passed macOS release (R 4.6.2, macOS Tahoe 26.7.3, aarch64) with Status: OK in [run 51330786177](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51330786177); this is not a final check of the latest revision. No fresh win-builder results are claimed.

## Reviewer response

Thank you for reviewing the package. We have revised all three references in the Description field to follow the CRAN Cookbook format:

* Kotz, Lumelskii and Pensky (2003, ISBN:981-238-057-4): added the verified ISBN.
* Bhattacharyya and Johnson (1974) <doi:10.1080/01621459.1974.10480238>: enclosed the year in parentheses and used the publisher's DOI.
* Cheng and Amin (1983) <doi:10.1111/j.2517-6161.1983.tb01268.x>: enclosed the year in parentheses and retained the DOI.

All DOI identifiers are enclosed in angle brackets with no space after `doi:`. All publication years are in parentheses. The spelling-check terms are author names and standard statistical terminology.

## Notes

The default core count is one. Explicitly seeded simulations use per-replication seeds for reproducibility across supported execution modes. Computationally intensive examples must be timed and checked before submission.

## Before resubmission

* CRAN review email: requested reference formatting corrected (2026-12-23).
* Record CI and win-builder results and time the examples.
* Download the successful Linux release source artifact and verify its version.
* Rebuild the PDF documentation in docs/ if it is to be distributed through GitHub.
* Submit using the CRAN web form only after the remaining items are resolved.
