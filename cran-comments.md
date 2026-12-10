## Submission

This is an update of predtools (0.0.3 to 0.0.5; 0.0.4 was released on GitHub
only). It adds `cal_summary()`, which computes bias-corrected summaries of
calibration error (the integrated calibration index and percentiles of absolute
calibration error), with a new vignette. It also fixes the Rd markup flagged in
CRAN's checks of 0.0.3 (lost braces in \itemize) and corrects the descriptions
of three variables of the `gusto` dataset.

The value-of-information functions `evpi_val()`, `mu_max_trunc_bvn()`, and
`calc_NB_moments()` have moved to a separate package; they are now defunct
stubs that point there, and the vignette built on them is removed. Neither
reverse dependency uses them. predtools no longer imports mvtnorm.

This submission also changes the maintainer from Amin Adibi to Mohsen
Sadatsafavi, an existing author of the package. Amin Adibi remains an author
and will confirm the change by email.

## Test environments

* local Windows 11, R 4.6.1
* win-builder, R-devel (2026-12-09 r91045 ucrt), Windows Server 2022

## R CMD check results

0 errors | 0 warnings | 1 note (in both environments)

* The note is the maintainer change described above.

## Reverse dependencies

We checked the two reverse dependencies (EQUALPrognosis 0.1.3 and cumulcalib
0.2.0) against this version. Both pass R CMD check with no new problems.
