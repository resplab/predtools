# predtools (development version)

* `cal_summary` vignette: remove the note on inputs that cannot be checked.

# predtools 0.0.5

* `cal_summary()` now takes the calibration curve in three ways: fitted values
  and their standard errors (`ehat`, `se`); a fitted smoother (`curve`: a
  `loess()`, binomial `glm()` or `mgcv::gam()`, or `rms::lrm()` fit), with the
  predicted risks `p` optional; or a pmcalibration object (`curve`).
* `evpi_val()`, `mu_max_trunc_bvn()`, and `calc_NB_moments()` have moved to the
  voipred package (<https://amirfarahmand0.github.io/voipred/>). Calling them
  in predtools now gives an error that points there. The "Unit Normal Loss
  Integral in Two Dimensions" vignette is removed, and predtools no longer
  imports mvtnorm.

# predtools 0.0.4

Released on GitHub only.

* Add `cal_summary()` to report the integrated calibration index and percentiles
  of absolute calibration error, raw and bias-corrected. Global inversion is the
  default bias correction.
* The maintainer is now Mohsen Sadatsafavi.
* Correct the descriptions of `sho`, `hig`, and `hrt` in the `gusto` help page,
  and document `age`, `sex`, and `hyp`.

# predtools 0.0.3

* Added functions for Expected Value of Perfect Information for validation and expected value of the maximum of two random variables with zero-truncated bivariate normal distribution.

# predtools 0.0.2

* New release.
