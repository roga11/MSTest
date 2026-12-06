# Full-size tests

These files are the long versions of tests whose short versions are in
`tests/testthat/`. They run the simulated p-values in full and take from a few
minutes to about three quarters of an hour each. They are not part of the
package tarball (`.Rbuildignore`).

Run one file with the installed package:

```r
Sys.setenv(NOT_CRAN = "true")
library(testthat); library(MSTest)
test_file("tests/extended/test-mmc-box-full.R", package = "MSTest", load_package = "none")
```

Run all of them, one after the other (about an hour and a half in total):

```r
Sys.setenv(NOT_CRAN = "true")
library(testthat); library(MSTest)
for (f in list.files("tests/extended", pattern = "^test-.*[.]R$", full.names = TRUE))
  test_file(f, package = "MSTest", load_package = "none")
```

They are run before each release.
