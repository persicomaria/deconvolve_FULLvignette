# Clinical and technical characteristics of the Wirbel CRC cohort


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — Read the metadata and check
    it](#step-1--read-the-metadata-and-check-it)
  - [Step 2 — Characteristics table](#step-2--characteristics-table)
  - [Step 3 — Tumour stage of the CRC
    patients](#step-3--tumour-stage-of-the-crc-patients)
  - [Step 4 — Variables constant in the whole
    cohort](#step-4--variables-constant-in-the-whole-cohort)
- [Text for the Methods](#text-for-the-methods)
- [Interpretation](#interpretation)
- [Session information](#session-information)

# Purpose

> **Objective.** Describe the 32 healthy individuals and 22 CRC patients
> of the Wirbel et al. cohort that are used throughout the CRC
> application: demographic and clinical variables (age, sex, BMI, tumour
> stage), the technical variables of the sequencing, and the variables
> that are constant in the whole cohort. The table and the ready-made
> sentences are meant for the Methods section, not for the Results.
>
> The description is descriptive only. Differences between the groups
> are reported with nominal p-values, which are not used to select or
> adjust anything in the reconstruction.

# Workflow overview

``` mermaid
flowchart TD
    A["data/wirbel_meta.csv<br>(54 samples: hea1..32, pat1..22)"] --> B["Check sample identifiers<br>and group sizes"]
    B --> C["Continuous variables<br>median (IQR), range, Wilcoxon test"]
    B --> D["Categorical variables<br>n (%), Fisher exact test"]
    B --> E["CRC stage (AJCC)"]
    B --> F["Variables constant<br>in the whole cohort"]
    C --> G["results/cohort_characteristics.csv"]
    D --> G
    E --> H["results/cohort_ajcc_stage.csv"]
    F --> I["Methods text"]
    G --> I
    H --> I
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Sample metadata | `data/wirbel_meta.csv` | One row per sample (row names `hea1`..`hea32`, `pat1`..`pat22`) with the clinical variables (`disease`, `age`, `age_category`, `gender`, `BMI`, `ajcc`, `tnm`), the sequencing variables (`RUNS`, `number_reads`, `median_read_length`, `sequencing_platform`, `DNA_extraction_kit`) and the constant study variables (`country`, `body_site`, `antibiotics_current_use`). Curated metadata of the cohort of Wirbel et al. |

# Outputs

| Output | Type | Description |
|----|----|----|
| `results/cohort_characteristics.csv` | table | One row per variable: value in the healthy group, value in the CRC group and nominal p-value of the comparison |
| `results/cohort_ajcc_stage.csv` | table | Number of CRC patients in each AJCC stage |
| `results/sessionInfo.txt` | text | R version and loaded packages |
| `0_7_cohort_characteristics.md` | Markdown | Executed document with the tables and the text for the Methods |

# Assumptions

- The row names of the metadata are the sample identifiers used in the
  reconstructions (`hea1`..`hea32`, `pat1`..`pat22`); the document stops
  if they differ.
- `disease` is `healthy` or `CRC`; `ajcc` is recorded for CRC patients
  only.
- `NA` means that the variable was not recorded.
  `antibiotics_current_use` is `NA` for all samples, so no statement
  about antibiotic use is possible.

# Methodological decisions

- **Continuous variables** (age, BMI, number of reads, median read
  length) are given as median and interquartile range (IQR) with the
  range, and compared between the groups with the Wilcoxon rank-sum test
  (`exact = FALSE`, because of ties).
- **Categorical variables** (sex, age category, BMI ≥ 25, samples from
  several sequencing runs) are given as number and percentage and
  compared with the two-sided Fisher exact test.
- **Interpretation of p-values.** The groups were not matched by design
  and the sample is small, so the p-values are nominal and are given
  only to show which characteristics differ.
- **Tumour stage** is given as the AJCC stage recorded in the metadata,
  for CRC patients only, without a test.
- **Samples from several runs.** `RUNS` lists the sequencing runs of a
  sample (separated by commas); a sample with more than one run is
  counted as sequenced in several runs.

# Analysis

## Setup

Paths are found from the location of this document, so the repository
can be cloned anywhere. Set the environment variable
`PROJECT_ROOT_OVERRIDE` \[TODO: final name\] to point to the project
folder explicitly.

``` r
# ── Paths: found from the location of this document, no path to edit ─────────
# The folder of this document, however it is run: Quarto/knitr render, RStudio,
# source("...R"), Rscript, or the working directory as a last resort. knitr is
# asked first: under `quarto render`, --file= points to Quarto's own R script.
get_script_dir <- function() {
  inp <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NULL)   # 1. render
  if (!is.null(inp) && nzchar(inp) && file.exists(inp))
    return(dirname(normalizePath(inp, winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) {                                       # 2. source("file.R")
    f <- sys.frame(i)$ofile
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  }
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)   # 3. Rscript file.R
  if (length(file_arg) > 0)
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # 4. RStudio, line by line
    path <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(path) && nzchar(path))
      return(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)                       # 5. fallback
}

# Project root: the first folder, from the document upwards, that contains both
# data/ and src/ (e.g. .../PROJECT/docs/1_Preamble -> .../PROJECT).
# Set the environment variable PROJECT_ROOT_OVERRIDE to override.
find_project_root <- function(start, max_up = 6) {
  env <- Sys.getenv("PROJECT_ROOT_OVERRIDE")
  if (nzchar(env)) return(normalizePath(env, winslash = "/", mustWork = TRUE))
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  for (i in 0:max_up) {
    if (dir.exists(file.path(d, "data")) && dir.exists(file.path(d, "src"))) return(d)
    up <- dirname(d); if (identical(up, d)) break; d <- up
  }
  stop("No folder with data/ and src/ found above ", start,
       ". Set PROJECT_ROOT_OVERRIDE to the project folder.")
}

SCRIPT_DIR   <- get_script_dir()
PROJECT_ROOT <- find_project_root(SCRIPT_DIR)
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
FIG_DIR      <- file.path(PROJECT_ROOT, "figures")
```

## Step 1 — Read the metadata and check it

``` r
output_dir <- file.path(SCRIPT_DIR, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(file.path(DATA_DIR, "wirbel_meta.csv"),
                 row.names = 1, na.strings = "NA", stringsAsFactors = FALSE)

expected_ids <- c(paste0("hea", 1:32), paste0("pat", 1:22))
stopifnot(setequal(rownames(meta), expected_ids))
meta <- meta[expected_ids, ]

meta$group <- factor(ifelse(meta$disease == "CRC", "CRC", "Healthy"),
                     levels = c("Healthy", "CRC"))
stopifnot(identical(as.character(meta$group),
                    rep(c("Healthy", "CRC"), c(32, 22))))

meta$reads_millions <- meta$number_reads / 1e6
meta$n_runs         <- lengths(strsplit(meta$RUNS, ","))
meta$several_runs   <- meta$n_runs > 1
meta$bmi_25_plus    <- meta$BMI >= 25
meta$male           <- meta$gender == "male"
meta$senior         <- meta$age_category == "senior"

table(meta$group)
```

    Healthy     CRC 
         32      22 

## Step 2 — Characteristics table

``` r
healthy <- meta$group == "Healthy"
crc     <- meta$group == "CRC"

med_iqr <- function(x, d = 1) {
  sprintf(paste0("%.", d, "f (%.", d, "f\u2013%.", d, "f)"),
          median(x, na.rm = TRUE),
          quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
}
range_txt <- function(x, d = 1) {
  sprintf(paste0("%.", d, "f\u2013%.", d, "f"), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
}
n_pct <- function(flag) sprintf("%d (%.0f%%)", sum(flag, na.rm = TRUE), 100 * mean(flag, na.rm = TRUE))
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

row_cont <- function(label, x, d = 1, with_range = TRUE) {
  p <- wilcox.test(x ~ meta$group, exact = FALSE)$p.value
  out <- data.frame(variable = paste0(label, ", median (IQR)"),
                    healthy = med_iqr(x[healthy], d), crc = med_iqr(x[crc], d),
                    p_value = fmt_p(p))
  if (with_range) {
    out <- rbind(out, data.frame(variable = paste0(label, ", range"),
                                 healthy = range_txt(x[healthy], d), crc = range_txt(x[crc], d),
                                 p_value = ""))
  }
  out
}
row_bin <- function(label, flag) {
  p <- fisher.test(table(meta$group, flag))$p.value
  data.frame(variable = paste0(label, ", n (%)"),
             healthy = n_pct(flag[healthy]), crc = n_pct(flag[crc]), p_value = fmt_p(p))
}

characteristics <- rbind(
  data.frame(variable = "Individuals, n",
             healthy = sum(healthy), crc = sum(crc), p_value = ""),
  row_cont("Age, years", meta$age, d = 1),
  row_bin("Age category senior", meta$senior),
  row_bin("Male sex", meta$male),
  row_cont("BMI, kg/m2", meta$BMI, d = 1),
  row_bin("BMI of 25 or more", meta$bmi_25_plus),
  row_cont("Reads, millions", meta$reads_millions, d = 1),
  row_cont("Median read length, bp", meta$median_read_length, d = 0),
  row_bin("Sample sequenced in several runs", meta$several_runs)
)
names(characteristics) <- c("variable",
                            sprintf("healthy (n = %d)", sum(healthy)),
                            sprintf("CRC (n = %d)", sum(crc)),
                            "p_value")

write.csv(characteristics, file.path(output_dir, "cohort_characteristics.csv"),
          row.names = FALSE)
knitr::kable(characteristics,
             caption = "Characteristics of the healthy individuals and CRC patients. p: Wilcoxon rank-sum test (continuous variables) or Fisher exact test (categorical variables); nominal, descriptive.")
```

| variable | healthy (n = 32) | CRC (n = 22) | p_value |
|:---|:---|:---|:---|
| Individuals, n | 32 | 22 |  |
| Age, years, median (IQR) | 57.5 (50.0–64.0) | 62.5 (60.0–77.5) | 0.007 |
| Age, years, range | 28.0–75.0 | 50.0–85.0 |  |
| Age category senior, n (%) | 7 (22%) | 9 (41%) | 0.225 |
| Male sex, n (%) | 16 (50%) | 11 (50%) | 1.000 |
| BMI, kg/m2, median (IQR) | 22.9 (22.1–24.2) | 25.5 (22.0–28.7) | 0.018 |
| BMI, kg/m2, range | 18.5–24.9 | 13.3–35.8 |  |
| BMI of 25 or more, n (%) | 0 (0%) | 12 (55%) | \<0.001 |
| Reads, millions, median (IQR) | 34.5 (31.9–41.1) | 75.9 (43.2–83.1) | \<0.001 |
| Reads, millions, range | 18.3–49.9 | 22.2–93.4 |  |
| Median read length, bp, median (IQR) | 139 (138–139) | 114 (113–131) | \<0.001 |
| Median read length, bp, range | 135–141 | 108–139 |  |
| Sample sequenced in several runs, n (%) | 0 (0%) | 16 (73%) | \<0.001 |

Characteristics of the healthy individuals and CRC patients. p: Wilcoxon
rank-sum test (continuous variables) or Fisher exact test (categorical
variables); nominal, descriptive.

## Step 3 — Tumour stage of the CRC patients

``` r
stage_levels <- c("0", "i", "ii", "iii", "iv")
stage_labels <- c("0", "I", "II", "III", "IV")
ajcc <- factor(meta$ajcc[crc], levels = stage_levels, labels = stage_labels)
stopifnot(!anyNA(ajcc))

stage_table <- data.frame(ajcc_stage = stage_labels,
                          n_patients = as.integer(table(ajcc)),
                          percent = round(100 * as.numeric(table(ajcc)) / sum(crc), 0))
write.csv(stage_table, file.path(output_dir, "cohort_ajcc_stage.csv"), row.names = FALSE)
knitr::kable(stage_table, caption = "AJCC stage of the CRC patients.")
```

| ajcc_stage | n_patients | percent |
|:-----------|-----------:|--------:|
| 0          |          1 |       5 |
| I          |          3 |      14 |
| II         |          9 |      41 |
| III        |          5 |      23 |
| IV         |          4 |      18 |

AJCC stage of the CRC patients.

## Step 4 — Variables constant in the whole cohort

``` r
constant_vars <- c("study_name", "body_site", "country", "non_westernized",
                   "sequencing_platform", "DNA_extraction_kit", "antibiotics_current_use")
constant_table <- data.frame(
  variable = constant_vars,
  values = vapply(constant_vars, function(v) {
    u <- unique(meta[[v]])
    if (all(is.na(u))) "not recorded (all NA)" else paste(sort(u), collapse = ", ")
  }, character(1)),
  row.names = NULL)
knitr::kable(constant_table, caption = "Variables with a single value in all 54 samples.")
```

| variable                | values                |
|:------------------------|:----------------------|
| study_name              | WirbelJ_2018          |
| body_site               | stool                 |
| country                 | DEU                   |
| non_westernized         | no                    |
| sequencing_platform     | IlluminaHiSeq         |
| DNA_extraction_kit      | Gnome                 |
| antibiotics_current_use | not recorded (all NA) |

Variables with a single value in all 54 samples.

# Text for the Methods

The sentences below are written from the tables above; the numbers are
filled in by the code and can be copied to the manuscript. The origin of
the data (Wirbel et al. (<span class="nocase">Wirbel et al.</span>
2019); stool metagenomes from Germany, Illumina HiSeq) is already stated
in the Methods and is not repeated.

``` r
# "57.5 (50.0-64.0)" -> "57.5, IQR 50.0-64.0"
iqr_txt <- function(x, d = 1) sub("\\)$", "", sub(" \\(", ", IQR ", med_iqr(x, d)))
age_h  <- iqr_txt(meta$age[healthy]);  age_c  <- iqr_txt(meta$age[crc])
bmi_h  <- iqr_txt(meta$BMI[healthy]);  bmi_c  <- iqr_txt(meta$BMI[crc])
rd_h   <- iqr_txt(meta$reads_millions[healthy]); rd_c <- iqr_txt(meta$reads_millions[crc])
p_age  <- fmt_p(wilcox.test(meta$age ~ meta$group, exact = FALSE)$p.value)
p_bmi  <- fmt_p(wilcox.test(meta$BMI ~ meta$group, exact = FALSE)$p.value)
st <- table(ajcc)

txt <- sprintf(paste0(
  "The analysed cohort comprised %d healthy individuals and %d patients with colorectal cancer (CRC). ",
  "The median age was %s years in healthy individuals and %s years in CRC patients (nominal p = %s), ",
  "and %d of %d (%.0f%%) healthy individuals and %d of %d (%.0f%%) CRC patients were male. ",
  "The median BMI was %s kg/m2 in healthy individuals (range %s) and %s kg/m2 in CRC patients (range %s; nominal p = %s). ",
  "CRC patients were in AJCC stage 0 (n = %d), I (n = %d), II (n = %d), III (n = %d) or IV (n = %d). ",
  "The median number of reads was %s million in healthy individuals and %s million in CRC patients, ",
  "and %d of %d CRC samples were sequenced in several runs. ",
  "Information on current antibiotic use was not available."),
  sum(healthy), sum(crc),
  age_h, age_c, p_age,
  sum(meta$male[healthy]), sum(healthy), 100 * mean(meta$male[healthy]),
  sum(meta$male[crc]), sum(crc), 100 * mean(meta$male[crc]),
  bmi_h, range_txt(meta$BMI[healthy]), bmi_c, range_txt(meta$BMI[crc]), p_bmi,
  st[["0"]], st[["I"]], st[["II"]], st[["III"]], st[["IV"]],
  rd_h, rd_c,
  sum(meta$several_runs[crc]), sum(crc))
cat(strwrap(txt, width = 100), sep = "\n")
```

The analysed cohort comprised 32 healthy individuals and 22 patients
with colorectal cancer (CRC). The median age was 57.5, IQR 50.0–64.0
years in healthy individuals and 62.5, IQR 60.0–77.5 years in CRC
patients (nominal p = 0.007), and 16 of 32 (50%) healthy individuals and
11 of 22 (50%) CRC patients were male. The median BMI was 22.9, IQR
22.1–24.2 kg/m2 in healthy individuals (range 18.5–24.9) and 25.5, IQR
22.0–28.7 kg/m2 in CRC patients (range 13.3–35.8; nominal p = 0.018).
CRC patients were in AJCC stage 0 (n = 1), I (n = 3), II (n = 9), III (n
= 5) or IV (n = 4). The median number of reads was 34.5, IQR 31.9–41.1
million in healthy individuals and 75.9, IQR 43.2–83.1 million in CRC
patients, and 16 of 22 CRC samples were sequenced in several runs.
Information on current antibiotic use was not available.

# Interpretation

- **Groups differ in some characteristics.** The CRC patients are older
  and have a higher BMI than the healthy individuals; the sex ratio is
  the same in both groups. All healthy individuals have a BMI of 25 or
  less, whereas a part of the CRC patients have a higher BMI.
- **Technical variables differ between the groups.** The CRC samples
  have more reads and a shorter median read length, and most of them
  were sequenced in several runs. This is a property of the public data
  and is not used in the reconstruction, but it should be kept in mind
  when differences between the groups are interpreted.
- The reconstructions towards a CRC patient use only the metabolic
  potential of that patient, not these variables.

# Session information

``` r
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    loaded via a namespace (and not attached):
     [1] compiler_4.6.1    fastmap_1.2.0     cli_3.6.6         tools_4.6.1      
     [5] htmltools_0.5.9   otel_0.2.0        rstudioapi_0.19.0 yaml_2.3.12      
     [9] rmarkdown_2.31    knitr_1.51        jsonlite_2.0.0    xfun_0.59        
    [13] digest_0.6.39     rlang_1.3.0       evaluate_1.0.5   

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-wirbel2019" class="csl-entry">

<span class="nocase">Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, et
al.</span> 2019. “Meta-Analysis of Fecal Metagenomes Reveals Global
Microbial Signatures That Are Specific for Colorectal Cancer.” *Nature
Medicine* 25: 679–89. <https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>
