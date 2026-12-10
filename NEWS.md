# predtools 0.0.4

* Add `cal_summary()` to report the integrated calibration index and percentiles
  of absolute calibration error, raw and bias-corrected. Global inversion is the
  default bias correction. Supply the calibration curve as fitted values and
  their standard errors (`ehat`, `se`), as a fitted smoother (`curve`: a
  `loess()`, binomial `glm()` or `mgcv::gam()`, or `rms::lrm()` fit), or as a
  pmcalibration object (`curve`).
* `evpi_val()`, `mu_max_trunc_bvn()`, and `calc_NB_moments()` are deprecated
  in favour of the voipred package (<https://amirfarahmand0.github.io/voipred/>).
  They still work but now warn; they will be removed in a future release.
* The maintainer is now Mohsen Sadatsafavi.
* Correct the descriptions of `sho`, `hig`, and `hrt` in the `gusto` help page,
  and document `age`, `sex`, and `hyp`.

# predtools 0.0.3

* Added functions for Expected Value of Perfect Information for validation and expected value of the maximum of two random variables with zero-truncated bivariate normal distribution.

# predtools 0.0.2

* New release.
