## Resubmission preparation

Proposed revision of the initial StressSystems 0.1.0 submission. This is not a claim that the CRAN review comments have been resolved: the full reviewer message has not yet been provided.

## Changes

* Added the published book identifier to DESCRIPTION and clarified the independence and distribution assumptions.
* Improved support handling, parameter and simulation validation, and accounting for failed replications.
* Added regression tests and a dedicated Windows, macOS and Linux check workflow.

## Test environments and R CMD check results

Pending: record actual R versions, OS versions, and complete check results after CI and external checks finish. No zero-error or zero-warning claim is made here.

## Reviewer response

Insert a point-by-point response to the actual CRAN email before uploading.

## Notes

The default core count is one. Explicitly seeded simulations use per-replication seeds for reproducibility across supported execution modes. Computationally intensive examples must be timed and checked before submission.

## Before resubmission

* Review the actual CRAN email, including every reviewer request.
* Record CI and win-builder results and time the examples.
* Download the successful Linux release source artifact and verify its version.
* Rebuild the PDF documentation in docs/ if it is to be distributed through GitHub.
* Submit using the CRAN web form only after the remaining items are resolved.
