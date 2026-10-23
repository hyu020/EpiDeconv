HMD synthetic example, version 1

The reference has 120 synthetic CpG profiles and six artificial child labels.
The eight mixtures comprise six pure profiles and two known mixtures.
The group table maps the six children to three parents.
Values were generated with R's set.seed(2718) and runif(..., 0.03, 0.97).
The mixture matrix is reference %*% truth, without added noise.

These data demonstrate software behavior and mass accounting. They are not
experimental methylation measurements or physical calibration materials.
See the HMD vignette for published reference resources available via EpiDISH.
