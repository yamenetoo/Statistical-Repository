## Resubmission preparation

Revised initial submission of StressSystems, following the CRAN review email of 2026-12-22. The requested DESCRIPTION reference formatting has been addressed.

## Changes

* Added the published book identifier to DESCRIPTION and clarified the independence and distribution assumptions.
* Improved support handling, parameter and simulation validation, and accounting for failed replications.
* Added regression tests and a dedicated Windows, macOS and Linux check workflow.

## Test environments and R CMD check results

Verified on 2026-12-23 for source revision `5b7344ed04a22042b4fe8460d3936594f9148f78`. Both [pull request run 51335463328](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335463328) and [push run 51335448358](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335448358) completed successfully; all eight job logs report Status: OK.

| Environment | R | Errors | Warnings | Notes |
| --- | --- | ---: | ---: | ---: |
| [Windows Server 2022 x64 (build 26100)](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335463328/job/158593132727) | 4.6.2 ucrt | 0 | 0 | 0 |
| [Ubuntu 26.04.1 LTS x86_64](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335463328/job/158593132044) | 4.6.2 | 0 | 0 | 0 |
| [Ubuntu 26.04.1 LTS x86_64](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335463328/job/158593132400) | devel (4.7.0) | 0 | 0 | 0 |
| [macOS Tahoe 26.7.3 aarch64](https://github.com/yamenetoo/Statistical-Repository/actions/runs/51335463328/job/158593132674) | 4.6.2 | 0 | 0 | 0 |

All checks used --as-cran; Linux release included the manual, and the other three used --no-manual. The previous Linux HTML manual NOTE is resolved after installing tidy and V8 in CI. No fresh win-builder results are claimed.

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
* CI results recorded above; obtain fresh win-builder results and review example timings before submission.
* Download the successful Linux release source artifact and verify its version.
* Rebuild the PDF documentation in docs/ if it is to be distributed through GitHub.
* Submit using the CRAN web form only after the remaining items are resolved.
