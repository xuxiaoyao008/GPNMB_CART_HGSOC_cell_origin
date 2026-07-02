# Contributing

Thank you for considering a contribution. This repository is maintained as manuscript-associated research code for reproducible analysis of public ovarian cancer datasets.

Useful contributions include:

- fixing reproducibility issues;
- improving documentation;
- reporting package-version compatibility problems;
- clarifying GEO download or file-layout assumptions;
- improving path handling and validation checks;
- adding tests that do not require large raw datasets.

## Before Opening an Issue

Please include:

- the script name and step number;
- your R version and operating system;
- package versions for relevant packages;
- the public dataset accession and local file layout;
- the exact error message or unexpected output.

Do not include controlled-access data, private data, patient-identifiable data, access tokens, or credentials.

## Pull Requests

Pull requests should keep changes focused and should not add raw dataset files. Generated figures and tables can be described in the PR, but large outputs should generally stay out of Git history.

For code changes, please run the R syntax check locally when possible:

```r
files <- list.files("00_scripts", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(files, parse))
```
