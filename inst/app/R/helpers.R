# Helpers for the pondeR app that do not need Shiny: reading data, the data
# fingerprint and quality check, templates, R code generation, running code,
# turning results into tables, and the Excel workbook.
# Shiny sources this file automatically (it sits in the app's R/ folder); the
# tests source it directly (tests/testthat/test-app.R).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Empty inputs ("" or character(0)) become NULL, so they are left out of calls
nz <- function(x) {
  if (is.null(x) || length(x) == 0) return(NULL)
  if (is.character(x)) x <- x[!is.na(x) & nzchar(trimws(x))]
  if (length(x) == 0) NULL else x
}

# ---- Reading data -------------------------------------------------------------

# Field separator: the candidate found the same number of times on every line wins
guess_sep <- function(lines) {
  lines <- utils::head(lines[nzchar(trimws(lines))], 20)
  cand <- c(",", ";", "\t", "|")
  score <- vapply(cand, function(s) {
    n <- lengths(regmatches(lines, gregexpr(s, lines, fixed = TRUE)))
    if (!length(n) || all(n == 0)) 0 else if (length(unique(n)) == 1) 1000 + n[1] else stats::median(n)
  }, numeric(1))
  cand[which.max(score)]
}

# Decimal mark: "," when numbers such as 1,5 outnumber numbers such as 1.5
guess_dec <- function(lines, sep) {
  tok <- trimws(gsub('"', "", unlist(strsplit(utils::head(lines, 50)[-1], sep, fixed = TRUE))))
  if (sep != "," && sum(grepl("^-?[0-9]+,[0-9]+$", tok)) > sum(grepl("^-?[0-9]*\\.[0-9]+$", tok))) "," else "."
}

file_kind <- function(path, name = path) {
  magic <- readBin(path, "raw", 8)
  if (length(magic) >= 4 && identical(magic[1:4], as.raw(c(0x50, 0x4b, 0x03, 0x04)))) return("xlsx")
  if (length(magic) >= 4 && identical(magic[1:4], as.raw(c(0xd0, 0xcf, 0x11, 0xe0)))) return("xls")
  raw <- readBin(path, "raw", 300)
  if (grepl("<!doctype html|<html", tolower(rawToChar(raw[raw != as.raw(0)])))) return("html")
  ext <- tolower(tools::file_ext(name))
  if (ext == "rds") return("rds")
  "text"
}

#' Read a data file and return the data with the R code that reads it.
#' The code that is run is the code that is logged: only the path differs.
read_data <- function(path, name = basename(path), sheet = NULL, sep = "auto",
                      dec = "auto", na = c("", "NA")) {
  # `name` is the file name written in the code, or a symbol (e.g. data_file)
  kind <- file_kind(path, if (is.name(name)) as.character(name) else name)
  if (kind == "html")
    stop("The file is a web page, not data. For Google Sheets, set Share > General access ",
         "to 'Anyone with the link' and paste the link again.", call. = FALSE)
  if (kind == "rds") stop("This is an .rds file; load it on the DIMS preprocessing page.", call. = FALSE)
  sheets <- NULL
  if (kind %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Reading Excel files needs the 'readxl' package: install.packages('readxl')", call. = FALSE)
    sheets <- readxl::excel_sheets(path)
    sheet <- if (!is.null(nz(sheet)) && sheet %in% sheets) sheet else sheets[1]
    cl <- call("as.data.frame", as.call(list(quote(readxl::read_excel), name, sheet = sheet,
                                                na = na, guess_max = 100000L,
                                                .name_repair = "minimal")))
    run <- cl
    run[[2]][[2]] <- path
  } else {
    lines <- readLines(path, warn = FALSE)
    enc <- if (all(validUTF8(lines))) "UTF-8-BOM" else "latin1"
    if (identical(sep, "auto")) sep <- guess_sep(lines)
    if (identical(dec, "auto")) dec <- guess_dec(lines, sep)
    cl <- as.call(list(quote(utils::read.csv), name, sep = sep, dec = dec, na.strings = na,
                       check.names = FALSE, fileEncoding = enc))
    run <- cl
    run[[2]] <- path
  }
  df <- eval(run, baseenv())
  code <- list(data = cl)
  # Unnamed columns without any data (e.g. trailing commas) are dropped
  nm <- names(df)
  unnamed <- is.na(nm) | !nzchar(trimws(nm))
  blank <- vapply(df, function(x) all(is.na(x) | (is.character(x) & !nzchar(trimws(x)))), TRUE)
  if (any(unnamed) && all(blank[unnamed])) {
    df <- df[!unnamed]
    code <- c(code, list(data = quote(data[nzchar(trimws(names(data)))])))
  }
  check_names(df)
  if (!nrow(df) || !ncol(df)) stop("The file has no data rows or columns.", call. = FALSE)
  list(data = df, code = code, sheets = sheets, sheet = sheet, kind = kind,
       md5_file = unname(tools::md5sum(path)))
}

# Column names are kept exactly as they are, so they must be usable
check_names <- function(df) {
  nm <- names(df)
  bad <- c(if (any(is.na(nm) | !nzchar(trimws(nm)))) "some columns have no name",
           if (anyDuplicated(nm)) paste0("duplicated names: ", paste(unique(nm[duplicated(nm)]), collapse = ", ")))
  if (length(bad))
    stop("Please fix the column names in the file (", paste(bad, collapse = "; "),
         "). Each column needs a unique, non-empty name in the first row.", call. = FALSE)
  invisible(TRUE)
}

# Google Sheets link -> download link (sharing must allow anyone with the link)
data_url <- function(url) {
  url <- trimws(url)
  if (!grepl("^https://", url)) stop("Paste a full link that starts with https://", call. = FALSE)
  host <- sub("^https://([^/:?#]+).*$", "\\1", url)
  if (grepl("^[0-9.]+$|^\\[|^localhost$", host))
    stop("Links to IP addresses or localhost are not allowed.", call. = FALSE)
  if (grepl("docs.google.com/spreadsheets", url, fixed = TRUE)) {
    pub <- regmatches(url, regexpr("/d/e/[A-Za-z0-9_-]+", url))
    if (length(pub)) return(paste0("https://docs.google.com/spreadsheets", pub, "/pub?output=xlsx"))
    id <- regmatches(url, regexpr("/d/[A-Za-z0-9_-]+", url))
    if (!length(id)) stop("This does not look like a Google Sheets link.", call. = FALSE)
    return(paste0("https://docs.google.com/spreadsheets", id, "/export?format=xlsx"))
  }
  url
}

download_data <- function(url) {
  url <- data_url(url)
  f <- tempfile()
  ok <- tryCatch(utils::download.file(url, f, mode = "wb", quiet = TRUE) == 0,
                 error = function(e) stop("The link could not be downloaded: ", conditionMessage(e), call. = FALSE),
                 warning = function(w) stop("The link could not be downloaded: ", conditionMessage(w), call. = FALSE))
  kind <- file_kind(f)
  if (kind == "html")
    stop("The link returned a web page instead of data. In Google Sheets choose Share > ",
         "General access > 'Anyone with the link' (Viewer), then paste the link again.", call. = FALSE)
  ext <- if (kind %in% c("xlsx", "xls")) kind else "csv"
  path <- paste0(f, ".", ext)
  file.rename(f, path)
  list(path = path, url = url, ext = ext)
}

# ---- Data fingerprint and quality check ----------------------------------------

# The same source text runs in the app and is written into the replication
# script, so both compute the fingerprint the same way.
FINGERPRINT_SRC <- 'check_data <- function(data, expected = NULL) {
  # MD5 of the data as R sees them: column names and order, column types
  # (numeric, text, factor with its level order, ...) and values. Identical
  # data give the same fingerprint on any computer.
  type <- function(x) if (is.factor(x)) paste0("factor:", paste(levels(x), collapse = "|")) else
    if (is.numeric(x)) "numeric" else class(x)[1]
  lines <- enc2utf8(c(paste(vapply(data, type, ""), collapse = ","),
                      utils::capture.output(utils::write.csv(data, row.names = FALSE, na = "NA"))))
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(charToRaw(paste0(paste(lines, collapse = "\\n"), "\\n")), f)
  md5 <- unname(tools::md5sum(f))
  if (!is.null(expected)) {
    if (identical(md5, expected)) message("Data check passed: identical to the data used in the app.")
    else warning("The data differ from the data used in the app (fingerprint ", md5,
                 ", expected ", expected, "). Results may differ.", call. = FALSE)
  }
  invisible(md5)
}'
eval(parse(text = FINGERPRINT_SRC))
fingerprint <- function(data) check_data(data)

col_kind <- function(x) {
  if (is.numeric(x)) "num" else if (is.character(x) || is.factor(x) || is.logical(x)) "cat" else "other"
}

# One row per column: type, missing values, distinct values, range or top
# values, and notes on likely problems
data_check <- function(df) {
  rows <- lapply(names(df), function(nm) {
    x <- df[[nm]]
    nn <- x[!is.na(x)]
    ux <- unique(nn)
    num <- is.numeric(x)
    notes <- character()
    if (!length(nn)) notes <- c(notes, "empty column")
    else if (length(ux) == 1) notes <- c(notes, "only one value")
    if (is.character(x) && length(nn)) {
      if (any(trimws(nn) != nn)) notes <- c(notes, sprintf("%d value(s) with leading/trailing spaces", sum(trimws(nn) != nn)))
      if (all(grepl("^\\s*-?[0-9]+([.,][0-9]+)?([eE][-+]?[0-9]+)?\\s*$", nn))) notes <- c(notes, "numbers stored as text (check the decimal mark)")
      low <- tolower(trimws(ux))
      if (anyDuplicated(low)) notes <- c(notes, "categories that differ only in case or spaces")
    }
    if (num && length(ux) > 1 && length(ux) <= 5) notes <- c(notes, "few distinct values: categorical?")
    top <- if (!num && length(ux) > 1 && length(ux) == length(nn)) "(all values different)"
    else if (!num && length(nn)) {
      tb <- sort(table(as.character(nn)), decreasing = TRUE)
      paste(sprintf("%s (%d)", names(tb)[seq_len(min(4, length(tb)))], tb[seq_len(min(4, length(tb)))]), collapse = ", ")
    } else ""
    data.frame(Column = nm, Type = class(x)[1], `Non-missing` = length(nn),
               Missing = sum(is.na(x)), `Missing (%)` = round(100 * mean(is.na(x)), 1),
               `Distinct values` = length(ux),
               Min = if (num && length(nn)) signif(min(nn), 6) else NA_real_,
               Max = if (num && length(nn)) signif(max(nn), 6) else NA_real_,
               `Most frequent` = top, Notes = paste(notes, collapse = "; "),
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

data_overview <- function(df, md5 = fingerprint(df)) {
  k <- vapply(df, col_kind, "")
  data.frame(
    Item = c("Rows", "Columns", "Numeric columns", "Categorical columns",
             "Missing cells", "Duplicated rows", "Fingerprint (MD5)"),
    Value = c(nrow(df), ncol(df), sum(k == "num"), sum(k == "cat"),
              sprintf("%d (%.1f%%)", sum(is.na(df)), 100 * mean(is.na(df))),
              sum(duplicated(df)), md5),
    stringsAsFactors = FALSE)
}

# ---- Columns offered in the pickers ------------------------------------------------

# Text columns whose values are all different (IDs): listed last in the
# pickers and never chosen by default
is_id <- function(x) (is.character(x) || is.factor(x)) && length(x) > 10 && !anyDuplicated(x[!is.na(x)])
id_cols <- function(df) names(df)[vapply(df, is_id, TRUE)]

# Named list of optgroups for selectizeInput; "cat" also offers numeric columns
# with few distinct values (codes such as 0/1)
col_choices <- function(df, kind = "any") {
  if (is.null(df) || !ncol(df)) return(list())
  k <- vapply(df, col_kind, "")
  nu <- vapply(df, function(x) length(unique(x[!is.na(x)])), 0L)
  id <- vapply(df, is_id, TRUE)
  ids <- list(`Identifiers (all values different)` = names(df)[id])
  grp <- switch(kind,
    num = list(Numeric = names(df)[k == "num"]),
    cat = c(list(Categorical = names(df)[k == "cat" & !id],
                 `Numeric with few values` = names(df)[k == "num" & nu <= 10]), ids),
    c(list(Categorical = names(df)[k == "cat" & !id], Numeric = names(df)[k == "num"]), ids,
      list(Other = names(df)[k == "other"])))
  grp <- grp[lengths(grp) > 0]
  lapply(grp, as.list)
}

# Stops when a categorical column has too many categories to test or plot
few_levels <- function(df, cols, max = 30) {
  for (cc in cols) {
    n <- length(unique(stats::na.omit(df[[cc]])))
    if (n > max) stop("'", cc, "' has ", n, " different values: choose a categorical column with at most ",
                      max, " categories.", call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Templates ------------------------------------------------------------------

with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  expr
}

dict <- function(...) {
  x <- matrix(c(...), ncol = 3, byrow = TRUE)
  data.frame(Column = x[, 1], Type = x[, 2], Description = x[, 3], stringsAsFactors = FALSE)
}

# A blocked barrier assay: 6 colonies (blocks) x 4 conditions = 24 arenas, 20
# workers released per arena. One row per arena, or with `times` one row per
# arena and time (workers inside the protected zone at each time).
assay_data <- function(times = NULL) with_seed(55, {
  a <- expand.grid(Condition = c("Untreated", "Blank", "Product", "Positive"), Colony = paste0("C", 1:6),
                   stringsAsFactors = FALSE)
  a$Arena <- sprintf("A%02d", seq_len(nrow(a)))
  shift <- c(Untreated = 0, Blank = -0.2, Product = -1.2, Positive = -2.5)[a$Condition]
  u <- stats::rnorm(6, 0, 0.3)[as.integer(factor(a$Colony))] + stats::rnorm(nrow(a), 0, 0.3)
  a$Released <- 20L
  if (!is.null(times)) {
    d <- merge(a, data.frame(Minutes = times))
    d <- d[order(d$Arena, d$Minutes), ]
    i <- match(d$Arena, a$Arena)
    d$Inside <- stats::rbinom(nrow(d), 20, stats::plogis(-0.5 + shift[i] + u[i] + 0.35 * log(d$Minutes / 30)))
    rownames(d) <- NULL
    return(d[c("Arena", "Colony", "Condition", "Minutes", "Released", "Inside")])
  }
  a$Inside <- stats::rbinom(nrow(a), 20, stats::plogis(-0.5 + shift + u))
  a$Immobile <- stats::rbinom(nrow(a), 20, ifelse(a$Condition == "Positive", 0.3, 0.03))
  t <- stats::rexp(nrow(a), c(Untreated = 0.5, Blank = 0.3, Product = 0.02, Positive = 0.005)[a$Condition])
  a$Latency <- round(pmin(t, 120), 1)
  a$Crossed <- as.integer(t <= 120)
  a[c("Arena", "Colony", "Condition", "Released", "Inside", "Immobile", "Latency", "Crossed")]
})

TEMPLATES <- list(
  clinical = list(
    title = "Participants (one row per person)",
    desc = "Cross-sectional or trial data: an ID, a group, categorical and numeric variables, and a yes/no outcome.",
    dict = dict(
      "ID", "text", "Participant identifier (unique).",
      "Group", "categorical", "Study arm or exposure group (2 or more levels): used to compare groups.",
      "Sex", "categorical", "Female / Male.",
      "Age", "numeric", "Age in years.",
      "BMI", "numeric", "Body mass index (kg/m2).",
      "SBP", "numeric", "Systolic blood pressure (mmHg).",
      "Glucose", "numeric", "Fasting glucose (mg/dL).",
      "Cholesterol", "numeric", "Total cholesterol (mg/dL).",
      "Smoker", "categorical", "Yes / No.",
      "Diabetes", "categorical", "Yes / No: a binary outcome for logistic regression and ROC curves."),
    make = function() with_seed(11, {
      n <- 150
      grp <- rep(c("Placebo", "Low dose", "High dose"), each = n / 3)
      dose <- c(Placebo = 0, `Low dose` = 1, `High dose` = 2)[grp]
      bmi <- round(stats::rnorm(n, 27, 4), 1)
      glu <- round(stats::rnorm(n, 104 - 5 * dose + 1.2 * (bmi - 27), 12))
      p <- stats::plogis(-1.6 + 0.07 * (glu - 104) + 0.12 * (bmi - 27))
      data.frame(ID = sprintf("P%03d", seq_len(n)), Group = grp,
                 Sex = sample(c("Female", "Male"), n, TRUE),
                 Age = round(pmin(pmax(stats::rnorm(n, 48, 12), 18), 85)), BMI = bmi,
                 SBP = round(stats::rnorm(n, 132 - 4 * dose, 13)), Glucose = glu,
                 Cholesterol = round(stats::rnorm(n, 205 - 6 * dose, 32)),
                 Smoker = sample(c("No", "Yes"), n, TRUE, prob = c(0.7, 0.3)),
                 Diabetes = ifelse(stats::runif(n) < p, "Yes", "No"), check.names = FALSE)
    })),
  longitudinal = list(
    title = "Repeated measures (long format: one row per subject and time)",
    desc = "Each subject appears once per time point. Use for paired or repeated-measures tests and mixed models.",
    dict = dict(
      "SubjectID", "text", "Subject identifier, repeated on every row of the same subject.",
      "Group", "categorical", "Between-subject group (Control / Treatment).",
      "Time", "categorical", "Time point label (Week 0, Week 4, Week 8): the within-subject factor.",
      "Week", "numeric", "Time as a number (0, 4, 8), for a linear time trend in mixed models.",
      "Sex", "categorical", "Female / Male.",
      "Score", "numeric", "Outcome measured at every time point.",
      "Biomarker_A", "numeric", "Second outcome (e.g. a lab value).",
      "Biomarker_B", "numeric", "Third outcome.",
      "Biomarker_C", "numeric", "Fourth outcome."),
    make = function() with_seed(22, {
      ns <- 40
      sid <- sprintf("S%02d", seq_len(ns))
      grp <- rep(c("Control", "Treatment"), each = ns / 2)
      wk <- c(0, 4, 8)
      d <- expand.grid(Week = wk, i = seq_len(ns))
      u <- stats::rnorm(ns, 0, 4)[d$i]
      trt <- grp[d$i] == "Treatment"
      data.frame(SubjectID = sid[d$i], Group = grp[d$i], Time = paste("Week", d$Week),
                 Week = d$Week, Sex = rep(sample(c("Female", "Male"), ns, TRUE), each = 3),
                 Score = round(50 + u - 0.3 * d$Week - 0.9 * d$Week * trt + stats::rnorm(nrow(d), 0, 3), 1),
                 Biomarker_A = round(exp(stats::rnorm(nrow(d), 2 + 0.02 * d$Week * trt, 0.2)), 2),
                 Biomarker_B = round(stats::rnorm(nrow(d), 10 + u / 4, 1.5), 2),
                 Biomarker_C = round(stats::rnorm(nrow(d), 5 - 0.1 * d$Week * trt, 1), 2),
                 check.names = FALSE)
    })),
  dyadic = list(
    title = "Dyads (one row per person; two people per dyad)",
    desc = "Couples, patient-caregiver or mother-child pairs: both members of a dyad share the dyad ID.",
    dict = dict(
      "Couple", "text", "Dyad identifier, shared by the two members.",
      "Partner", "categorical", "Role within the dyad (Woman / Man): makes the dyads distinguishable. Optional.",
      "Satisfaction", "numeric", "Predictor measured on each person (1-10).",
      "Stress", "numeric", "Second predictor.",
      "Argued", "numeric", "Binary outcome (0 = no, 1 = yes) for a logistic APIM.",
      "Arguments", "numeric", "Count outcome (arguments last month) for a Poisson / negative binomial APIM."),
    make = function() with_seed(33, {
      n <- 60
      d <- data.frame(Couple = sprintf("C%02d", rep(seq_len(n), each = 2)),
                      Partner = rep(c("Woman", "Man"), n),
                      Satisfaction = round(pmin(pmax(stats::rnorm(2 * n, 6, 1.6), 1), 10), 1),
                      Stress = round(stats::rnorm(2 * n, 5, 1.5), 1), check.names = FALSE)
      partner <- stats::ave(d$Satisfaction, d$Couple, FUN = rev)
      d$Argued <- stats::rbinom(2 * n, 1, stats::plogis(0.2 - 0.45 * (d$Satisfaction - 6) - 0.3 * (partner - 6)))
      d$Arguments <- stats::rnbinom(2 * n, size = 1.5, mu = exp(1 - 0.15 * (d$Satisfaction - 6) - 0.1 * (partner - 6) + 0.1 * (d$Stress - 5)))
      d
    })),
  experiment = list(
    title = "Blocked experiment (one row per experimental unit)",
    desc = "Units (arenas, cages, plots) within blocks (colonies, litters, fields), one treatment each: counts out of a known number, and the time until an event.",
    dict = dict(
      "Arena", "text", "Experimental unit.",
      "Colony", "categorical", "Block: units of the same colony share it (random effect or strata).",
      "Condition", "categorical", "Treatment (Untreated / Blank / Product / Positive).",
      "Released", "numeric", "Number of individuals per unit (the trials of a binomial count).",
      "Inside", "numeric", "Count of individuals inside the protected zone, out of Released.",
      "Immobile", "numeric", "Second count outcome, out of Released.",
      "Latency", "numeric", "Minutes until the first individual crossed; 120 when none crossed (censored).",
      "Crossed", "numeric", "1 = crossed (event), 0 = never crossed in 120 minutes (censored)."),
    make = function() assay_data()),
  experiment_time = list(
    title = "Blocked experiment over time (long format: one row per unit and time)",
    desc = "The same units counted at several times: each unit appears once per time point.",
    dict = dict(
      "Arena", "text", "Experimental unit, repeated on every row of the same unit.",
      "Colony", "categorical", "Block (adjusted for as a covariate).",
      "Condition", "categorical", "Treatment (Untreated / Blank / Product / Positive).",
      "Minutes", "numeric", "Time of the count.",
      "Released", "numeric", "Number of individuals per unit (the trials of a binomial count).",
      "Inside", "numeric", "Count of individuals inside the protected zone, out of Released."),
    make = function() assay_data(c(30, 60, 120))),
  omics = list(
    title = "Metabolomics / DIMS (one row per injection; features as columns)",
    desc = "Sample information first, then one column per feature with raw intensities. QC injections are labelled QC in Group. Ready for DIMS preprocessing.",
    dict = dict(
      "Sample", "text", "Unique sample (injection) name.",
      "Group", "categorical", "Sample group; quality-control injections are labelled QC.",
      "Batch", "numeric", "Analytical batch (needed for drift/batch correction).",
      "InjectionSequence", "numeric", "Injection order, unique numbers (needed for drift correction).",
      "SubjectID", "text", "Biological subject; technical replicates share it. Empty for QC.",
      "mz_...", "numeric", "One column per feature (e.g. m/z), raw intensities; empty or 0 = not detected."),
    make = function() with_seed(44, {
      n <- 60; p <- 50
      grp <- rep(c("QC", "Control", "Treatment", "Control", "Treatment"), length.out = n)
      batch <- rep(1:2, each = n / 2)
      inj <- seq_len(n)
      base <- exp(stats::runif(p, 8, 13))
      eff <- rep(1, p); eff[1:6] <- 1.8; eff[7:12] <- 0.55
      subj <- cumsum(grp != "QC")
      bio <- matrix(exp(stats::rnorm(max(subj) * p, 0, 0.25)), max(subj), p)
      x <- t(vapply(seq_len(n), function(i) {
        v <- base * (if (grp[i] == "Treatment") eff else 1)
        v <- v * (if (grp[i] == "QC") exp(stats::rnorm(p, 0, 0.05)) else bio[subj[i], ])
        v * (1 + 0.004 * (inj[i] - 30 * (batch[i] - 1))) * (if (batch[i] == 2) 1.15 else 1)
      }, numeric(p)))
      x[sample(length(x), 0.03 * length(x))] <- NA
      x <- round(x, 1)
      colnames(x) <- sprintf("mz_%.4f", sort(stats::runif(p, 70, 600)))
      data.frame(Sample = sprintf("S%02d", seq_len(n)), Group = grp, Batch = batch,
                 InjectionSequence = inj,
                 SubjectID = ifelse(grp == "QC", NA, sprintf("BIO%02d", subj)),
                 x, check.names = FALSE)
    })),
  microbiome = list(
    title = "Microbiome / abundance (one row per sample; taxa as columns)",
    desc = "Read counts or relative abundances per taxon, with sample information first.",
    dict = dict(
      "SampleID", "text", "Unique sample name.",
      "Group", "categorical", "Sample group (Healthy / Disease).",
      "Site", "categorical", "A second factor (e.g. sampling site), optional.",
      "Bacteroides ... Dialister", "numeric", "One column per taxon: counts (or relative abundance)."),
    make = function() with_seed(55, {
      n <- 40
      taxa <- c("Bacteroides", "Prevotella", "Faecalibacterium", "Ruminococcus", "Bifidobacterium",
                "Lactobacillus", "Escherichia", "Streptococcus", "Akkermansia", "Roseburia",
                "Blautia", "Clostridium", "Veillonella", "Alistipes", "Dialister")
      grp <- rep(c("Healthy", "Disease"), each = n / 2)
      mu <- c(3000, 1500, 1200, 800, 600, 300, 250, 200, 180, 150, 120, 100, 80, 60, 40)
      x <- t(vapply(grp, function(g) {
        m <- mu
        if (g == "Disease") m[c(3, 9, 10)] <- m[c(3, 9, 10)] * 0.35
        if (g == "Disease") m[c(7, 8, 13)] <- m[c(7, 8, 13)] * 3
        stats::rnbinom(length(m), size = 2, mu = m)
      }, numeric(length(taxa))))
      colnames(x) <- taxa
      data.frame(SampleID = sprintf("M%02d", seq_len(n)), Group = grp,
                 Site = rep(c("Site A", "Site B"), length.out = n), x, check.names = FALSE)
    })),
  cvi = list(
    title = "Expert ratings of relevance (rows = experts, columns = items)",
    desc = "Content validity: each expert rates each item, typically 1 = not relevant to 4 = highly relevant.",
    dict = dict(
      "Expert", "text", "Expert identifier (not used in the calculation).",
      "Item1 ... Item12", "numeric", "Rating of each item, 1 to 4."),
    make = function() with_seed(66, {
      m <- matrix(sample(1:4, 8 * 12, TRUE, prob = c(0.05, 0.1, 0.35, 0.5)), 8, 12,
                  dimnames = list(NULL, paste0("Item", 1:12)))
      m[, 5] <- sample(1:4, 8, TRUE, prob = c(0.3, 0.35, 0.2, 0.15))
      data.frame(Expert = paste0("E", 1:8), m, check.names = FALSE)
    })),
  cvr = list(
    title = "Expert judgements of necessity (rows = experts, columns = items)",
    desc = "Lawshe's content validity ratio: 1 = essential, 2 = useful but not essential, 3 = not necessary.",
    dict = dict(
      "Expert", "text", "Expert identifier (not used in the calculation).",
      "Item1 ... Item10", "numeric", "1 = essential, 2 = useful but not essential, 3 = not necessary."),
    make = function() with_seed(77, {
      m <- matrix(sample(1:3, 10 * 10, TRUE, prob = c(0.75, 0.15, 0.1)), 10, 10,
                  dimnames = list(NULL, paste0("Item", 1:10)))
      m[, 4] <- sample(1:3, 10, TRUE, prob = c(0.4, 0.4, 0.2))
      data.frame(Expert = paste0("E", 1:10), m, check.names = FALSE)
    })),
  anthro = list(
    title = "Child anthropometry (one row per child)",
    desc = "Sex, age, weight and height (and optionally head and arm circumference, oedema) for WHO growth z-scores.",
    dict = dict(
      "ChildID", "text", "Child identifier.",
      "Sex", "categorical", "Male / Female (codes such as 1/2 or M/F also work; set them in the options).",
      "AgeMonths", "numeric", "Age in completed months (0-59 for children under 5).",
      "Weight", "numeric", "Weight in kg.",
      "Height", "numeric", "Length or height in cm.",
      "HeadCirc", "numeric", "Head circumference in cm (optional).",
      "MUAC", "numeric", "Mid-upper arm circumference in cm (optional).",
      "Oedema", "categorical", "Bilateral pitting oedema: n / y (optional)."),
    make = function() with_seed(88, {
      n <- 120
      age <- sample(1:59, n, TRUE)
      sex <- sample(c("Male", "Female"), n, TRUE)
      ht <- round(52 + 25 * log1p(age / 6) + stats::rnorm(n, 0, 3), 1)
      data.frame(ChildID = sprintf("K%03d", seq_len(n)), Sex = sex, AgeMonths = age,
                 Weight = round(3.5 + 0.21 * age - 0.0011 * age^2 + stats::rnorm(n, 0, 1), 1),
                 Height = ht, HeadCirc = round(35 + 11 * log1p(age / 8) + stats::rnorm(n, 0, 1), 1),
                 MUAC = round(stats::rnorm(n, 14.5, 1.2), 1),
                 Oedema = sample(c("n", "y"), n, TRUE, prob = c(0.97, 0.03)), check.names = FALSE)
    }))
)

template_file <- function(id) paste0("pondeR_template_", id)

# Write a template as CSV and read it back with read_data(), so loading a
# template gives exactly what reading the downloaded file gives
template_csv <- function(id, path = tempfile(fileext = ".csv")) {
  utils::write.csv(TEMPLATES[[id]]$make(), path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  path
}

template_xlsx <- function(id, path) {
  tp <- TEMPLATES[[id]]
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Data")
  openxlsx::writeData(wb, "Data", tp$make(), headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::addWorksheet(wb, "Dictionary")
  openxlsx::writeData(wb, "Dictionary", tp$dict, headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::setColWidths(wb, "Dictionary", 1:3, c(20, 12, 90))
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  tidy_xlsx(path)
  path
}

# ---- R code generation ------------------------------------------------------------

fun_object <- function(fun) {
  tryCatch(if (grepl("::", fun, fixed = TRUE)) eval(parse(text = fun)) else get(fun, mode = "function"),
           error = function(e) NULL)
}

# TRUE when `val` equals the default of a formal argument. A character vector
# default is a list of choices (the first one is used) only when the function
# passes the argument to match.arg(): `choices`. Otherwise the whole vector is
# the default, e.g. qc_types = c("QC", "SQC", "EQC") means all three labels.
# Defaults that need other arguments never match.
is_default <- function(val, def, choices = FALSE) {
  dv <- tryCatch(eval(def, baseenv()), error = function(e) structure(list(), class = "no_default"))
  if (inherits(dv, "no_default")) return(FALSE)
  if (is.character(dv) && length(dv) > 1 && is.character(val) && length(val) == 1) return(choices && identical(val, dv[1]))
  if (is.numeric(dv) && is.numeric(val))
    return(length(dv) == length(val) && isTRUE(all.equal(as.numeric(dv), as.numeric(val))))
  identical(val, dv)
}

# The body of a function as text (cached), to see which arguments go to match.arg()
fun_src <- local({
  cache <- new.env(parent = emptyenv())
  function(fun) {
    if (is.null(cache[[fun]]))
      cache[[fun]] <- paste(deparse(body(fun_object(fun) %||% function() NULL)), collapse = " ")
    cache[[fun]]
  }
})
uses_match_arg <- function(fun, arg) {
  grepl(paste0("(match\\.arg|arg_match)\\(\\s*(arg\\s*=\\s*)?", gsub(".", "\\.", arg, fixed = TRUE), "\\b"), fun_src(fun))
}

#' Build a call to `fun`, leaving out NULL arguments and arguments equal to
#' their default, so the logged code shows only what was chosen.
mk <- function(fun, ...) {
  args <- list(...)
  args <- args[!vapply(args, is.null, logical(1))]
  fm <- formals(fun_object(fun) %||% function() NULL)
  nm <- names(args) %||% rep("", length(args))
  keep <- vapply(seq_along(args), function(i) {
    !(nzchar(nm[i]) && nm[i] %in% names(fm) &&
        is_default(args[[i]], fm[[nm[i]]], choices = uses_match_arg(fun, nm[i])))
  }, logical(1))
  as.call(c(list(str2lang(fun)), args[keep]))
}

# data[, c("a", "b"), drop = FALSE]
cols_of <- function(obj, cols) as.call(list(as.name("["), obj, quote(expr = ), cols, drop = FALSE))
col_of <- function(obj, col) call("[[", obj, col)

deparse1w <- function(x, width = 70L) {
  d <- deparse(x, width.cutoff = width)
  # deparse() can leave a closing bracket alone on a line: join it to the line above
  lone <- which(grepl("^\\s*[])}]+,?\\s*$", d))
  for (k in rev(lone[lone > 1])) {
    d[k - 1] <- paste0(sub("\\s+$", "", d[k - 1]), trimws(d[k]))
    d <- d[-k]
  }
  paste(d, collapse = "\n    ")
}

# One argument per line when the call is long
fmt_call <- function(cl, target = "") {
  lhs <- if (nzchar(target)) paste0(target, " <- ") else ""
  one <- paste(deparse(cl, width.cutoff = 500L), collapse = " ")
  if (!is.call(cl) || nchar(lhs) + nchar(one) <= 80) return(paste0(lhs, one))
  fn <- paste(deparse(cl[[1]]), collapse = "")
  # Operators and accessors (<-, $, [[, +, ...) keep deparse()'s own layout
  plain <- (is.name(cl[[1]]) && make.names(fn) == fn) ||
    (is.call(cl[[1]]) && as.character(cl[[1]][[1]]) %in% c("::", ":::"))
  if (!plain) return(paste0(lhs, deparse1w(cl)))
  args <- as.list(cl)[-1]
  nms <- names(args) %||% rep("", length(args))
  parts <- vapply(seq_along(args), function(i) {
    a <- args[[i]]
    val <- if (identical(a, quote(expr = ))) "" else deparse1w(a)
    if (nzchar(nms[i])) paste(nms[i], "=", val) else val
  }, "")
  paste0(lhs, fn, "(\n  ", paste(parts, collapse = ",\n  "), "\n)")
}

fmt_steps <- function(steps) {
  vapply(seq_along(steps), function(i) fmt_call(steps[[i]], names(steps)[i] %||% ""), "")
}

# ---- Running code ------------------------------------------------------------------

#' Evaluate a named list of calls in `env` (each result assigned to its name;
#' unnamed calls run for their side effect), collecting messages, warnings
#' and printed output. Errors propagate to the caller.
run_steps <- function(steps, env) {
  out <- list(messages = character(), warnings = character(), console = character())
  grDevices::pdf(NULL)
  dev <- grDevices::dev.cur()
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  nms <- names(steps) %||% rep("", length(steps))
  console <- utils::capture.output(withCallingHandlers({
    for (i in seq_along(steps)) {
      val <- eval(steps[[i]], env)
      if (nzchar(nms[i])) assign(nms[i], val, envir = env)
    }
  }, warning = function(w) {
    out$warnings <<- c(out$warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    out$messages <<- c(out$messages, sub("\n+$", "", conditionMessage(m)))
    invokeRestart("muffleMessage")
  }))
  out$console <- console
  out$messages <- unique(out$messages[nzchar(trimws(out$messages))])
  out$warnings <- unique(out$warnings)
  out
}

# ---- Results as plain tables ---------------------------------------------------------

table_notes <- function(x) {
  n <- c(attr(x, "df_footnote", exact = TRUE), attr(x, "pvalue_legend", exact = TRUE),
         attr(x, "footnote", exact = TRUE))
  n <- unlist(n, use.names = FALSE)
  if (length(n)) clean_text(as.character(n)) else NULL
}

#' Turn a result element into a plain data frame (or NULL). Meaningful row
#' names become the first column, named `rn`.
as_df <- function(x, rn = "Name") {
  if (is.null(x)) return(NULL)
  notes <- table_notes(x)
  if (inherits(x, "htest")) return(htest_df(x))
  if (is.table(x)) x <- as.data.frame.matrix(unclass(x))
  if (is.matrix(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (is.atomic(x) && !is.null(names(x)))
    return(data.frame(Measure = names(x), Value = unname(x), stringsAsFactors = FALSE))
  if (!is.data.frame(x)) return(NULL)
  df <- x
  class(df) <- "data.frame"
  keep_rn <- .row_names_info(df) > 0 && !identical(rownames(df), as.character(seq_len(nrow(df))))
  for (j in seq_along(df)) {
    if (is.list(df[[j]])) df[[j]] <- vapply(df[[j]], function(v) paste(format(v), collapse = ", "), "")
    else if (is.factor(df[[j]])) df[[j]] <- as.character(df[[j]])
    attributes(df[[j]]) <- attributes(df[[j]])[intersect(names(attributes(df[[j]])), c("class", "levels", "tzone"))]
  }
  if (keep_rn) df <- cbind(stats::setNames(data.frame(rownames(df), stringsAsFactors = FALSE), rn), df)
  rownames(df) <- NULL
  attributes(df) <- attributes(df)[c("names", "row.names", "class")]
  if (length(notes)) attr(df, "notes") <- notes
  df
}

htest_df <- function(h) {
  data.frame(Test = h$method %||% "",
             Statistic = if (length(h$statistic)) unname(h$statistic[1]) else NA_real_,
             df = if (length(h$parameter)) paste(signif(unname(h$parameter), 4), collapse = ", ") else NA_character_,
             `p-value` = h$p.value %||% NA_real_, check.names = FALSE, stringsAsFactors = FALSE)
}

SUP <- c("0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074",
         "5" = "\u2075", "6" = "\u2076", "7" = "\u2077", "8" = "\u2078", "9" = "\u2079",
         a = "\u1d43", b = "\u1d47", c = "\u1d9c", d = "\u1d48", e = "\u1d49", f = "\u1da0",
         g = "\u1d4d", h = "\u02b0", i = "\u2071", j = "\u02b2", k = "\u1d4f", l = "\u02e1",
         m = "\u1d50", n = "\u207f", o = "\u1d52", p = "\u1d56", r = "\u02b3", s = "\u02e2",
         t = "\u1d57", u = "\u1d58", v = "\u1d5b", w = "\u02b7", x = "\u02e3", y = "\u02b8",
         z = "\u1dbb", "+" = "\u207a", "-" = "\u207b")

to_sup <- function(s) {
  ch <- strsplit(s, "")[[1]]
  paste(ifelse(ch %in% names(SUP), SUP[ch], ch), collapse = "")
}

# HTML / markdown from gt tables -> plain text (superscripts kept as Unicode)
clean_text <- function(x) {
  x <- as.character(x)
  x <- gsub("<br ?/?>", "; ", x, ignore.case = TRUE)
  m <- gregexpr("<sup>(.*?)</sup>", x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(s) vapply(gsub("</?sup>", "", s), to_sup, ""))
  x <- gsub("<[^>]+>", "", x)
  x <- gsub("\\*\\*|__", "", x)
  ent <- c("&amp;" = "&", "&lt;" = "<", "&gt;" = ">", "&nbsp;" = " ", "&quot;" = "\"", "&#39;" = "'")
  for (e in names(ent)) x <- gsub(e, ent[[e]], x, fixed = TRUE)
  m <- gregexpr("&#([0-9]+);", x)
  regmatches(x, m) <- lapply(regmatches(x, m), function(s) vapply(as.integer(gsub("\\D", "", s)), intToUtf8, ""))
  trimws(gsub("[ \t]+", " ", gsub("\\s*\n\\s*", " ", x)))
}

#' A gt table (e.g. from run_summarytable) as a plain data frame with its
#' title and notes
gt_df <- function(g) {
  body <- tryCatch(as.data.frame(gt::extract_body(g)), error = function(e) as.data.frame(g[["_data"]]))
  bx <- g[["_boxhead"]]
  vis <- bx$var[bx$type %in% c("default", "stub", "row_group")]
  body <- body[, intersect(vis, names(body)), drop = FALSE]
  labs <- vapply(names(body), function(v) {
    l <- paste(as.character(bx$column_label[[match(v, bx$var)]]), collapse = " ")
    clean_text(gsub(" {2,}\n", ", ", l))
  }, "")
  for (j in seq_along(body)) {
    body[[j]] <- clean_text(ifelse(is.na(body[[j]]), "", body[[j]]))
    body[[j]] <- gsub("^[;[:space:]]+|[;[:space:]]+$", "", body[[j]])
  }
  # indent the levels of categorical variables, as in the displayed table
  rt <- g[["_data"]]$row_type
  if (length(rt) == nrow(body) && ncol(body))
    body[[1]] <- ifelse(rt %in% c("level", "missing"), paste0("    ", body[[1]]), body[[1]])
  names(body) <- make.unique(ifelse(nzchar(labs), labs, names(body)))
  notes <- c(vapply(g[["_footnotes"]]$footnotes %||% list(), function(f) clean_text(paste(f, collapse = " ")), ""),
             vapply(g[["_source_notes"]] %||% list(), function(f) clean_text(paste(f, collapse = " ")), ""))
  attr(body, "notes") <- unique(notes[nzchar(notes)])
  body
}

# ---- Plots ---------------------------------------------------------------------------

is_drawable <- function(p) inherits(p, c("gg", "ggplot", "patchwork", "grob", "gtable", "gTree"))

draw_plot <- function(p) {
  if (inherits(p, c("gg", "ggplot", "patchwork"))) print(p)
  else { grid::grid.newpage(); grid::grid.draw(p) }
  invisible(NULL)
}

FIG_FORMATS <- c("PNG" = "png", "TIFF" = "tiff", "PDF" = "pdf", "SVG" = "svg", "JPEG" = "jpeg")

save_plot <- function(p, file, format = "png", width = 7, height = 5, dpi = 600) {
  cairo <- isTRUE(capabilities("cairo"))
  bitmap <- function(dev, ...) dev(file, width = width, height = height, units = "in", res = dpi,
                                   type = if (cairo) "cairo" else getOption("bitmapType"), ...)
  switch(format,
    png = bitmap(grDevices::png),
    tiff = bitmap(grDevices::tiff, compression = "lzw"),
    jpeg = bitmap(grDevices::jpeg, quality = 95),
    pdf = if (cairo) grDevices::cairo_pdf(file, width, height) else grDevices::pdf(file, width, height),
    svg = grDevices::svg(file, width, height),
    stop("Unknown figure format: ", format, call. = FALSE))
  on.exit(grDevices::dev.off())
  draw_plot(p)
  file
}

# Size of a plot in inches: set by the user for this plot, else the size
# chosen for all figures, else the plot's own size
plot_size <- function(p, width = NULL, height = NULL) {
  attr(p, "user_size") %||% (if (length(width) && length(height) && !is.na(width) && !is.na(height)) c(width, height)) %||%
    attr(p, "size") %||% c(7, 5)
}

file_safe <- function(x) gsub("_+", "_", gsub("[^A-Za-z0-9._-]+", "_", x))

#' Saves plots (a list of list(file name without extension, plot)) into a zip file
zip_plots <- function(items, zipfile, format = "png", width = NULL, height = NULL, dpi = 600) {
  dir <- tempfile("plots_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- paste0(make.unique(file_safe(vapply(items, `[[`, "", "name")), sep = "_"), ".", format)
  for (k in seq_along(items)) {
    sz <- plot_size(items[[k]]$plot, width, height)
    save_plot(items[[k]]$plot, file.path(dir, files[k]), format, sz[1], sz[2], dpi)
  }
  zip::zip(zipfile, files = files, root = dir, mode = "mirror")
  zipfile
}

# ---- Plot options: the arguments of the plot functions --------------------------------

# Arguments that choose the data or the analysis, not the look of the plot
PLOT_SKIP <- c("x", "y", "z", "res", "pca_result", "data", "metadata", "group", "outcome", "subgroup", "features",
               "sample_id", "label_points", "model", "term", "pairs", "plot_what", "verbose", "seed", "...",
               "arrange_levels", "arrange_x", "arrange_group", "order", "sort", "group_brackets", "annotate",
               "annotate2", "label_features", "show_groups", "minmax", "cluster_labels", "leaf_labels", "sig_vars",
               "col_injection", "col_batch", "col_group", "col_qc_label", "col_sample", "global_p_x",
               # the analysis behind the plot: set by the analysis options, so tables and plots agree
               "test_type", "p_adjust_method", "paired", "test_alpha",
               # old names of x_angle and y_angle
               "clab_angle", "leaf_label_angle", "angle")
# Analyses that draw their plots themselves: only their styling arguments are plot options
STYLED_FUNS <- "run_auc"
STYLE_RX <- "theme|base_size|font|colou?r|title|subtitle|caption|lab$|legend|_size$|linewidth|ncol|nrow"
COMMON_OPTS <- c("theme", "base_size", "font_family", "x_angle", "y_angle")
OPT_LABELS <- c(theme = "Theme", base_size = "Base font size", font_family = "Font family", title = "Title",
                x_angle = "X-axis label angle (degrees)", y_angle = "Y-axis label angle (degrees)",
                plot_title = "Title", subtitle = "Subtitle", plot_subtitle = "Subtitle", caption = "Caption",
                xlab = "X-axis label", x_label = "X-axis label", x_axis_label = "X-axis label",
                ylab = "Y-axis label", y_label = "Y-axis label", y_axis_label = "Y-axis label",
                title_size = "Title size", subtitle_size = "Subtitle size", caption_size = "Caption size",
                xlab_size = "X-axis label size", ylab_size = "Y-axis label size", axis_text_size = "Axis text size",
                legend_size = "Legend text size", label_size = "Label size", legend_position = "Legend position",
                legend_title = "Legend title", colors = "Colours", color = "Colours", point_size = "Point size",
                point_alpha = "Point opacity", alpha = "Opacity", linewidth = "Line width", line_width = "Line width",
                pvalue_size = "P-value size", plot_legend = "Legend title", plot_type = "Plot type",
                hide_ns = "Hide non-significant comparisons", show_p_numeric = "Show p-values as numbers",
                show_global_p = "Show the overall p-value", global_p_position = "Overall p-value position",
                global_p_label = "Overall p-value label", gate_posthoc = "Pairs only after a significant overall test",
                format_p_numeric = "P-value format", show_mean = "Show the mean", show_agg_val = "Show group values",
                horizontal = "Horizontal", bracket_spacing = "Bracket spacing", show_values = "Show values",
                show_coef = "Show coefficients", legend_nrow = "Legend rows", legend_ncol = "Legend columns",
                flip = "Flip axes", ellipse = "Ellipses", show_outliers = "Show outliers")
opt_label <- function(a) {
  if (!is.na(OPT_LABELS[a])) return(OPT_LABELS[[a]])
  s <- gsub("_", " ", a)
  paste0(toupper(substr(s, 1, 1)), substring(s, 2))
}

# plot_score() dispatches on the result; its PCA method has the full set of
# arguments (the PLS and PCoA methods pass them on)
plot_formals <- function(fun) {
  if (identical(fun, "plot_score")) return(formals(utils::getS3method("plot_score", "run_pca", envir = asNamespace("pondeR"))))
  formals(fun_object(fun) %||% function() NULL)
}

# The \arguments of a function's help page, as plain text: the tooltips
rd_args <- local({
  cache <- new.env(parent = emptyenv())
  tag <- function(x) attr(x, "Rd_tag") %||% ""
  flat <- function(x) trimws(gsub("\\s+", " ", paste(unlist(x), collapse = "")))
  function(fun) {
    if (!is.null(cache[[fun]])) return(cache[[fun]])
    pkg <- if (grepl("::", fun, fixed = TRUE)) sub("::.*", "", fun) else "pondeR"
    name <- sub(".*::", "", fun)
    out <- tryCatch({
      key <- paste0(".db_", pkg)
      if (is.null(cache[[key]])) {
        man <- system.file("man", package = pkg)   # the source package under devtools::load_all()
        assign(key, if (nzchar(man)) lapply(list.files(man, "[.]Rd$", full.names = TRUE), tools::parse_Rd)
                    else tools::Rd_db(pkg), cache)
      }
      rd <- Find(function(r) name %in% vapply(r[vapply(r, tag, "") == "\\alias"], flat, ""), cache[[key]])
      res <- list()
      for (it in Filter(function(e) tag(e) == "\\item", rd[[which(vapply(rd, tag, "") == "\\arguments")]]))
        for (n in trimws(strsplit(flat(it[[1]]), ",")[[1]])) res[[n]] <- flat(it[[2]])
      res
    }, error = function(e) list())
    assign(fun, out, cache)
    out
  }
})

#' The plot options of a function: one descriptor per argument that changes
#' the look of the plot (type of widget, default, label, help text)
plot_options <- local({
  cache <- new.env(parent = emptyenv())
  function(fun) {
    if (!is.null(cache[[fun]])) return(cache[[fun]])
    fm <- plot_formals(fun)
    styled_only <- fun %in% STYLED_FUNS
    docs <- rd_args(fun)
    out <- list()
    for (a in setdiff(names(fm), PLOT_SKIP)) {
      if (styled_only && !grepl(STYLE_RX, a)) next
      if (is.symbol(fm[[a]]) && !nzchar(as.character(fm[[a]]))) next   # no default: a required argument
      val <- tryCatch(eval(fm[[a]], baseenv()), error = function(e) structure(list(), class = "no_default"))
      numeric_name <- grepl("size|width|height|angle|alpha|nrow|ncol|spacing|margin|digits|^n_|_n$|level|threshold", a)
      colour_name <- grepl("colou?rs?$|fill$", a)
      type <- if (inherits(val, "no_default")) { if (numeric_name) "num" }
        else if (is.null(val)) { if (colour_name) "strs" else if (numeric_name) "num" else "txt" }
        else if (is.logical(val) && length(val) == 1) "chk"
        else if (is.numeric(val)) { if (length(val) == 1) "num" else "nums" }
        else if (is.character(val) && a == "theme") "theme"
        else if (is.character(val) && length(val) > 1 && uses_match_arg(fun, a)) "sel"
        else if (is.character(val) && (length(val) > 1 || colour_name)) "strs"
        else if (is.character(val)) "txt"
      if (is.null(type)) next
      if (inherits(val, "no_default")) val <- NULL
      tip <- c(docs[[a]], if (type %in% c("strs", "nums")) "Several values: separate them with commas.",
               if (is.null(val) && type != "chk") "Empty = automatic.")
      out[[a]] <- list(arg = a, type = type, label = opt_label(a), default = if (type == "sel") val[1] else val,
                       choices = if (type == "sel") val, tip = if (length(tip)) paste(tip, collapse = " "))
    }
    assign(fun, out, cache)
    out
  }
})

#' The plot functions a build() (or di_plots()) calls through mk(), with the
#' arguments it already sets from the analysis' own inputs
plot_calls_of <- function(fn) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("mk")) && length(e) > 1 && is.character(e[[2]]) &&
        (grepl("(^|::)plot_", e[[2]]) || e[[2]] %in% STYLED_FUNS))
      out[[e[[2]]]] <<- union(out[[e[[2]]]], as.character(setdiff(names(e)[-(1:2)], "")))
    for (k in seq_along(e)[-1]) if (is.call(e[[k]])) walk(e[[k]])
  }
  walk(body(fn))
  out
}

# The plot functions an analysis calls (the DIMS page's come from di_plots())
spec_plot_calls <- function(sp) plot_calls_of(if (identical(sp$id, "dims")) di_plots else sp$build)

#' The options offered in an analysis' sidebar: ".all" (theme, font size and
#' family, label angles, for every plot) and, per plot function, its remaining options
plot_opt_specs <- function(calls) {
  per <- lapply(names(calls), function(f) {
    o <- plot_options(f)
    o[!names(o) %in% c(calls[[f]], COMMON_OPTS)]
  })
  all <- list()
  for (f in names(calls)) for (a in setdiff(COMMON_OPTS, calls[[f]])) {
    o <- plot_options(f)[[a]]
    if (is.null(o)) next
    if (is.null(all[[a]])) all[[a]] <- o
    else if (!identical(all[[a]]$default, o$default)) {
      # the plots start from different values: empty keeps each plot's own
      all[[a]]$default <- NULL
      all[[a]]$tip <- paste0(if (grepl("angle", a)) "Angle of the tick labels in degrees, e.g. 0, 45 or 90. ",
                             "Empty: each plot keeps its own.")
    }
  }
  out <- c(list(.all = all), stats::setNames(per, names(calls)))
  out[lengths(out) > 0]
}
opt_key <- function(f) if (identical(f, ".all")) "all" else gsub("[^A-Za-z0-9]", "_", f)
opt_id <- function(f, a) paste0("po__", opt_key(f), "__", a)

# A widget value as an R value for the call
opt_parse <- function(o, x) {
  split <- function(s) trimws(strsplit(paste(s, collapse = ","), ",")[[1]])
  switch(o$type,
    chk = isTRUE(x),
    num = if (length(x) && !is.na(suppressWarnings(as.numeric(x)))) as.numeric(x),
    nums = { v <- suppressWarnings(as.numeric(split(x))); if (any(!is.na(v))) v[!is.na(v)] },
    strs = { v <- split(x); if (any(nzchar(v))) v[nzchar(v)] },
    txt = if (length(x) && nzchar(x)) x else if (!is.null(o$default)) "",   # emptied: no text
    if (length(x) && nzchar(x)) x)
}
opt_same <- function(x, y) {
  if (is.numeric(x) && is.numeric(y)) length(x) == length(y) && isTRUE(all.equal(as.numeric(x), as.numeric(y)))
  else identical(x, y)
}

#' The options changed from their defaults, as list(.all = list(theme = ...),
#' plot_diff = list(colors = ...)). get(id) returns a widget's value.
plot_opt_values <- function(specs, get) {
  out <- lapply(names(specs), function(f) {
    vals <- list()
    for (o in specs[[f]]) {
      raw <- get(opt_id(f, o$arg))
      if (is.null(raw)) next   # not drawn yet: unchanged
      x <- opt_parse(o, raw)
      if (!opt_same(x, o$default)) vals[o$arg] <- list(x)
    }
    vals
  })
  names(out) <- names(specs)
  out[lengths(out) > 0]
}

# The function a step calls ("plot_diff"), looking inside `call$element`
step_fun <- function(cl) {
  if (!is.call(cl)) return(NA_character_)
  if (identical(cl[[1]], as.name("$"))) return(step_fun(cl[[2]]))
  paste(deparse(cl[[1]]), collapse = "")
}
# Sets arguments of a step's call; NULL removes one
set_args <- function(cl, args) {
  if (identical(cl[[1]], as.name("$"))) { cl[[2]] <- set_args(cl[[2]], args); return(cl) }
  for (a in names(args)) cl[[a]] <- args[[a]]
  cl
}
# The constant arguments of a step's call, as values
call_values <- function(cl) {
  if (identical(cl[[1]], as.name("$"))) return(call_values(cl[[2]]))
  args <- as.list(cl)[-1]
  args <- args[nzchar(names(args) %||% rep("", length(args)))]
  vals <- lapply(args, function(e) if (is.atomic(e)) e else if (is.call(e) && identical(e[[1]], as.name("c")))
    tryCatch(eval(e, baseenv()), error = function(err) NULL))
  vals[!vapply(vals, is.null, TRUE)]
}

#' Adds the chosen plot options to the plot calls among `steps`
apply_plot_opts <- function(steps, opts) {
  if (!length(opts)) return(steps)
  lapply(steps, function(cl) {
    f <- step_fun(cl)
    if (is.na(f) || !(f %in% names(opts) || length(opts$.all))) return(cl)
    have <- names(plot_formals(f))
    if (!length(have) || !(grepl("(^|::)plot_", f) || f %in% STYLED_FUNS)) return(cl)
    set_args(cl, c(opts$.all[intersect(names(opts$.all), have)], opts[[f]]))
  })
}

#' Where each shown plot sits among the results: list(obj = object name,
#' path = list of element names or positions), or NULL when not found
plot_paths <- function(plots, objs) {
  strip <- function(p) { attr(p, "size") <- NULL; attr(p, "user_size") <- NULL; p }
  find <- function(o, target, depth) {
    if (identical(strip(o), target)) return(list())
    if (depth == 0 || !is.list(o) || is_drawable(o)) return(NULL)
    for (k in seq_along(o)) {
      r <- find(o[[k]], target, depth - 1)
      if (!is.null(r)) return(c(list(if (nzchar(names(o)[k] %||% "")) names(o)[k] else k), r))
    }
    NULL
  }
  lapply(plots, function(p) {
    t <- strip(p)
    for (nm in names(objs)) { r <- find(objs[[nm]], t, 3); if (!is.null(r)) return(list(obj = nm, path = r)) }
    NULL
  })
}
get_in <- function(o, path) { for (k in path) o <- o[[k]]; o }

# Numbers rounded to 4 significant digits for display (the Excel file keeps all)
disp_df <- function(df) {
  for (j in seq_along(df)) {
    x <- df[[j]]
    if (is.numeric(x) && any(abs(x - round(x)) > 0, na.rm = TRUE)) df[[j]] <- signif(x, 4)
    else if (is.logical(x)) df[[j]] <- ifelse(x, "TRUE", "FALSE")  # as in R and Excel, not true/false
  }
  df
}

# ---- HTML report -------------------------------------------------------------------------

#' Every result on one self-contained web page: settings, notes, warnings,
#' tables (the first `max_rows` rows), plots (embedded PNG at `dpi`) and the
#' R code; then the R script. Opens in any browser and prints to PDF.
write_report <- function(file, results, about, script = NULL, title = "pondeR report",
                         width = NULL, height = NULL, dpi = 150, max_rows = 200) {
  h <- htmltools::tags
  tbl <- function(df) {
    n <- nrow(df)
    notes <- attr(df, "notes")
    df <- utils::head(disp_df(as.data.frame(df)), max_rows)
    htmltools::tagList(
      h$table(h$thead(h$tr(lapply(names(df), h$th))),
              h$tbody(lapply(seq_len(nrow(df)), function(r) h$tr(lapply(df[r, , drop = TRUE], function(x)
                h$td(if (length(x) != 1 || is.na(x)) "" else format(x))))))),
      if (n > max_rows) h$p(class = "note", sprintf("First %d of %d rows; the Excel workbook has them all.", max_rows, n)),
      lapply(notes, h$p, class = "note"))
  }
  img <- function(p, alt) {
    f <- tempfile(fileext = ".png")
    on.exit(unlink(f))
    sz <- plot_size(p, width, height)
    ok <- tryCatch({ save_plot(p, f, "png", sz[1], sz[2], dpi); TRUE }, error = function(e) conditionMessage(e))
    if (!isTRUE(ok)) return(h$p(class = "note", "This plot could not be drawn: ", ok))
    h$img(src = paste0("data:image/png;base64,", base64enc::base64encode(f)), alt = alt)
  }
  anchor <- function(r) paste0("r-", r$id)
  body <- lapply(results, function(r) h$section(id = anchor(r),
    h$h2(paste0(r$id, " - ", r$title)), h$p(class = "meta", paste(r$data_label %||% "", r$time %||% "", r$funs %||% "", sep = " | ")),
    if (length(r$notes)) h$div(class = "box", lapply(r$notes, h$p)),
    if (length(r$warnings)) h$div(class = "box warn", h$strong("Warnings"), h$ul(lapply(r$warnings, h$li))),
    lapply(names(r$tables), function(nm) htmltools::tagList(h$h3(nm), tbl(r$tables[[nm]]))),
    lapply(names(r$plots), function(nm) h$figure(img(r$plots[[nm]], nm), h$figcaption(nm))),
    if (!is.null(r$settings) && nrow(r$settings)) htmltools::tagList(h$h3("Settings"), tbl(r$settings)),
    h$h3("R code"), h$pre(paste(r$code, collapse = "\n"))))
  css <- paste(
    "body{font-family:system-ui,-apple-system,'Segoe UI',Roboto,Arial,sans-serif;max-width:1000px;margin:2rem auto;padding:0 1rem;color:#212529;line-height:1.45}",
    "h1{font-size:1.6rem}h2{font-size:1.25rem;border-bottom:2px solid #2C6E91;padding-bottom:.2rem;margin-top:2.5rem}h3{font-size:1rem;margin-top:1.4rem}",
    "table{border-collapse:collapse;font-size:.85rem;margin:.4rem 0;display:block;overflow-x:auto;max-width:100%}",
    "th,td{border:1px solid #dee2e6;padding:.2rem .45rem;text-align:left;white-space:nowrap}th{background:#f1f3f5}",
    "img{max-width:100%;height:auto}figure{margin:1rem 0}figcaption{font-size:.85rem;color:#555}",
    "pre{background:#f6f8fa;padding:.7rem;overflow-x:auto;font-size:.8rem;border-radius:.3rem}",
    ".meta,.note{color:#666;font-size:.85rem}.box{border-left:4px solid #2C6E91;background:#f1f6f9;padding:.4rem .8rem}",
    ".warn{border-color:#C97A26;background:#fff4e5}nav li{margin:.1rem 0}",
    "@media print{h2{break-before:page}pre{white-space:pre-wrap}table{display:table}}")
  page <- h$html(lang = "en",
    h$head(h$meta(charset = "utf-8"), h$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
           h$title(title), h$style(htmltools::HTML(css))),
    h$body(h$h1(title), tbl(about),
           h$nav(h$h3("Contents"), h$ol(lapply(results, function(r) h$li(h$a(href = paste0("#", anchor(r)), paste0(r$id, " - ", r$title)))))),
           body,
           if (length(script)) htmltools::tagList(h$h2("R script"), h$pre(paste(script, collapse = "\n")))))
  writeLines(c("<!DOCTYPE html>", enc2utf8(as.character(page))), file, useBytes = TRUE)
  invisible(file)
}

# ---- Excel workbook --------------------------------------------------------------------

sheet_name <- function(x, used) {
  x <- substr(trimws(gsub("[\\[\\]:*?/\\\\]", " ", x, perl = TRUE)), 1, 31)
  base <- x
  i <- 1
  while (tolower(x) %in% tolower(used)) {
    i <- i + 1
    x <- paste0(substr(base, 1, 31 - nchar(i) - 1), "~", i)
  }
  x
}

xl_styles <- function() list(
  title = openxlsx::createStyle(fontSize = 14, textDecoration = "bold", fontColour = "#1F3864"),
  sub = openxlsx::createStyle(fontSize = 12, textDecoration = "bold", fontColour = "#1F3864"),
  head = openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "Bottom",
                               wrapText = TRUE, valign = "top"),
  note = openxlsx::createStyle(fontColour = "#595959", textDecoration = "italic"),
  code = openxlsx::createStyle(fontName = "Consolas", fontColour = "#203864"),
  key = openxlsx::createStyle(textDecoration = "bold"))

# Writes a table with a bold title and its notes; returns the next free row
xl_table <- function(wb, sh, df, row, title = NULL, st = xl_styles()) {
  if (!is.null(title)) {
    openxlsx::writeData(wb, sh, title, startRow = row)
    openxlsx::addStyle(wb, sh, st$sub, rows = row, cols = 1)
    row <- row + 1
  }
  notes <- attr(df, "notes")
  attr(df, "notes") <- NULL
  if (nrow(df)) {
    openxlsx::writeData(wb, sh, df, startRow = row, headerStyle = st$head, keepNA = FALSE)
    row <- row + nrow(df) + 1
  } else {
    openxlsx::writeData(wb, sh, "(no rows)", startRow = row)
    row <- row + 1
  }
  for (n in notes) {
    openxlsx::writeData(wb, sh, n, startRow = row)
    openxlsx::addStyle(wb, sh, st$note, rows = row, cols = 1)
    row <- row + 1
  }
  row + 1
}

xl_widths <- function(wb, sh, tables) {
  if (!length(tables)) return(invisible())
  nc <- max(vapply(tables, ncol, 0L), 1L)
  w <- vapply(seq_len(nc), function(j) {
    vals <- unlist(lapply(tables, function(t) if (ncol(t) >= j) c(names(t)[j], format(utils::head(t[[j]], 200))) else NULL))
    min(max(nchar(vals, type = "width"), 8, na.rm = TRUE) + 2, 60)
  }, numeric(1))
  openxlsx::setColWidths(wb, sh, cols = seq_len(nc), widths = w)
}

xl_code <- function(wb, sh, code, row, st = xl_styles()) {
  lines <- unlist(strsplit(paste(code, collapse = "\n"), "\n", fixed = TRUE))
  openxlsx::writeData(wb, sh, data.frame(x = lines), startRow = row, colNames = FALSE)
  openxlsx::addStyle(wb, sh, st$code, rows = row + seq_along(lines) - 1, cols = 1)
  row + length(lines) + 1
}

#' Write every analysis of the session into one workbook: Contents, one sheet
#' per analysis (settings, tables, plots, R code), Data check, Data (optional),
#' R script and Log.
write_workbook <- function(file, results, script, log, check = NULL, overview = NULL,
                           data = NULL, about = NULL, dpi = 600, width = NULL, height = NULL) {
  st <- xl_styles()
  wb <- openxlsx::createWorkbook(creator = "pondeR app")
  used <- "Contents"
  openxlsx::addWorksheet(wb, "Contents")
  sheets <- character()
  for (r in results) {
    sh <- sheet_name(paste(r$id, r$title), used)
    used <- c(used, sh)
    sheets <- c(sheets, sh)
    openxlsx::addWorksheet(wb, sh)
    openxlsx::writeData(wb, sh, paste(r$id, "-", r$title), startRow = 1)
    openxlsx::addStyle(wb, sh, st$title, rows = 1, cols = 1)
    info <- data.frame(Item = c("Function(s)", "Data", "Run at", "Source"),
                       Value = c(r$funs, r$data_label, r$time, r$source), stringsAsFactors = FALSE)
    openxlsx::writeData(wb, sh, info, startRow = 2, colNames = FALSE)
    openxlsx::addStyle(wb, sh, st$key, rows = 2:5, cols = 1)
    row <- 7
    if (length(r$settings) && nrow(r$settings)) row <- xl_table(wb, sh, r$settings, row, "Settings", st)
    for (nm in names(r$tables)) row <- xl_table(wb, sh, r$tables[[nm]], row, nm, st)
    msgs <- c(r$notes, r$warnings, r$messages)
    if (length(msgs)) row <- xl_table(wb, sh, data.frame(Message = msgs), row, "Messages and warnings", st)
    for (nm in names(r$plots)) {
      p <- r$plots[[nm]]
      sz <- plot_size(p, width, height)
      f <- save_plot(p, tempfile(fileext = ".png"), "png", sz[1], sz[2], dpi)
      openxlsx::writeData(wb, sh, nm, startRow = row)
      openxlsx::addStyle(wb, sh, st$sub, rows = row, cols = 1)
      openxlsx::insertImage(wb, sh, f, startRow = row + 1, startCol = 1,
                            width = sz[1], height = sz[2], units = "in", dpi = dpi)
      row <- row + ceiling(sz[2] * 96 / 20) + 3
    }
    openxlsx::writeData(wb, sh, "R code", startRow = row)
    openxlsx::addStyle(wb, sh, st$sub, rows = row, cols = 1)
    xl_code(wb, sh, r$code, row + 1, st)
    xl_widths(wb, sh, Filter(Negate(is.null), c(list(info, r$settings), r$tables)))
  }
  # Contents
  openxlsx::writeData(wb, "Contents", "pondeR analysis results", startRow = 1)
  openxlsx::addStyle(wb, "Contents", st$title, rows = 1, cols = 1)
  row <- 3
  if (!is.null(about)) row <- xl_table(wb, "Contents", about, row, "About this file", st)
  toc <- data.frame(Sheet = sheets,
                    Analysis = vapply(results, function(r) r$title, ""),
                    `Function(s)` = vapply(results, function(r) r$funs, ""),
                    Data = vapply(results, function(r) r$data_label, ""),
                    `Run at` = vapply(results, function(r) r$time, ""),
                    Tables = vapply(results, function(r) length(r$tables), 0L),
                    Plots = vapply(results, function(r) length(r$plots), 0L),
                    check.names = FALSE, stringsAsFactors = FALSE)
  other <- data.frame(Sheet = c("Data check", if (!is.null(data)) "Data", "R script", "Log"),
                      Contents = c("Column-by-column summary of the data and its fingerprint",
                                   if (!is.null(data)) "The data used for the analyses",
                                   "R code that reproduces every analysis", "Time-stamped activity log"))
  if (length(results)) {
    row <- xl_table(wb, "Contents", toc, row, "Analyses", st)
    # title row, header row, then one row per analysis: link each sheet name
    for (i in seq_along(sheets))
      openxlsx::writeFormula(wb, "Contents", startRow = row - nrow(toc) - 2 + i, startCol = 1,
                             x = openxlsx::makeHyperlinkString(sheet = sheets[i], text = sheets[i]))
  }
  row <- xl_table(wb, "Contents", other, row, "Other sheets", st)
  xl_widths(wb, "Contents", c(list(toc, other), if (!is.null(about)) list(about)))
  # Data check
  openxlsx::addWorksheet(wb, "Data check")
  row <- 1
  if (!is.null(overview)) row <- xl_table(wb, "Data check", overview, row, "Overview", st)
  if (!is.null(check)) row <- xl_table(wb, "Data check", check, row, "Columns", st)
  xl_widths(wb, "Data check", Filter(Negate(is.null), list(overview, check)))
  if (!is.null(data)) {
    openxlsx::addWorksheet(wb, "Data")
    openxlsx::writeData(wb, "Data", data, headerStyle = st$head, keepNA = FALSE)
    openxlsx::freezePane(wb, "Data", firstRow = TRUE)
  }
  openxlsx::addWorksheet(wb, "R script")
  xl_code(wb, "R script", script, 1, st)
  openxlsx::setColWidths(wb, "R script", 1, 120)
  openxlsx::addWorksheet(wb, "Log")
  if (!is.null(log) && nrow(log)) {
    openxlsx::writeData(wb, "Log", log, headerStyle = st$head)
    xl_widths(wb, "Log", list(log))
  }
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  tidy_xlsx(file)
  invisible(file)
}

# "xl/worksheets" + "../drawings/d1.xml" -> "xl/drawings/d1.xml"
part_path <- function(base, target) {
  if (startsWith(target, "/")) return(substring(target, 2))
  parts <- strsplit(paste(c(if (!base %in% c("", ".")) base, target), collapse = "/"), "/", fixed = TRUE)[[1]]
  out <- character()
  for (p in parts) {
    if (p == "..") out <- utils::head(out, -1)
    else if (nzchar(p) && p != ".") out <- c(out, p)
  }
  paste(out, collapse = "/")
}

#' openxlsx links every sheet to drawing and comment files that it writes only
#' when the sheet has pictures or comments. Excel ignores these dangling links,
#' but stricter readers (Python's openpyxl and pandas) refuse the whole file.
#' Remove links and content types that point to files missing from the
#' package. If anything goes wrong the file is left exactly as saved.
tidy_xlsx <- function(path) {
  tmp <- tempfile("xlsx_")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  read_raw <- function(f) readChar(f, file.size(f), useBytes = TRUE)
  drop_items <- function(f, pattern, gone) {
    x <- read_raw(f)
    items <- regmatches(x, gregexpr(pattern, x, useBytes = TRUE))[[1]]
    bad <- items[vapply(items, gone, logical(1))]
    for (b in bad) x <- sub(b, "", x, fixed = TRUE, useBytes = TRUE)
    if (length(bad)) writeChar(x, f, eos = NULL, useBytes = TRUE)
    length(bad)
  }
  attr_of <- function(el, a) sub(paste0('.*\\b', a, '="([^"]*)".*'), "\\1", el, useBytes = TRUE)
  done <- tryCatch({
    zip::unzip(path, exdir = tmp)
    files <- list.files(tmp, recursive = TRUE, all.files = TRUE)
    n <- 0
    for (rf in grep("(^|/)_rels/[^/]+\\.rels$", files, value = TRUE)) {
      base <- dirname(dirname(rf))
      n <- n + drop_items(file.path(tmp, rf), "<Relationship [^>]*/>", function(el) {
        !grepl('TargetMode="External"', el, fixed = TRUE) &&
          !part_path(base, utils::URLdecode(attr_of(el, "Target"))) %in% files
      })
    }
    ct <- "[Content_Types].xml"
    if (ct %in% files)
      n <- n + drop_items(file.path(tmp, ct), "<Override [^>]*/>", function(el) {
        !part_path("", attr_of(el, "PartName")) %in% files
      })
    if (n > 0) {
      out <- tempfile(fileext = ".xlsx")
      on.exit(unlink(out), add = TRUE)
      zip::zip(out, files = c(intersect(ct, files), setdiff(files, ct)), root = tmp,
               mode = "mirror", include_directories = FALSE)
      stopifnot(nrow(zip::zip_list(out)) == length(files))
      file.copy(out, path, overwrite = TRUE)
    }
    TRUE
  }, error = function(e) FALSE)
  invisible(done)
}

# ---- Running an analysis spec (used by the app and the tests) ----------------------------

when_ok <- function(w, v) {
  all(vapply(names(w), function(k) {
    x <- v[[k]]
    !is.null(x) && length(x) == 1 && as.character(x) %in% as.character(w[[k]])
  }, logical(1)))
}

clean_val <- function(x) {
  if (is.null(x) || !length(x)) return(NULL)
  if (!is.character(x) && all(is.na(x))) return(NULL)
  if (is.character(x)) {
    x <- x[!is.na(x) & nzchar(trimws(x))]
    if (!length(x)) return(NULL)
  }
  x
}

#' Input values as build() sees them: empty values and inputs hidden by their
#' `when` condition become NULL; v$.used holds the single columns picked for
#' other roles (left out of "all numeric columns")
resolve_values <- function(spec, v) {
  v <- lapply(v, clean_val)
  for (i in spec$inputs) {
    if (!is.null(i$when) && !when_ok(i$when, v)) v[i$id] <- list(NULL)
    if (!i$id %in% names(v)) v[i$id] <- list(NULL)
  }
  cols <- Filter(function(i) i$type == "col" && i$id != "feat", spec$inputs)
  v$.used <- unique(unlist(lapply(cols, function(i) v[[i$id]])))
  v
}

choice_label <- function(choices, val) {
  if (is.null(names(choices))) return(val)
  lab <- names(choices)[match(val, choices)]
  ifelse(is.na(lab) | !nzchar(lab), val, lab)
}

settings_table <- function(spec, v) {
  rows <- lapply(spec$inputs, function(i) {
    x <- v[[i$id]]
    if (is.null(x)) return(NULL)
    val <- switch(i$type, chk = if (isTRUE(x)) "Yes" else "No",
                  sel = paste(choice_label(i$choices, x), collapse = ", "),
                  paste(x, collapse = ", "))
    data.frame(Setting = i$label, Value = val, stringsAsFactors = FALSE)
  })
  src <- if (isTRUE(spec$di)) data.frame(Setting = "Analyse",
                                          Value = if (identical(v$src, "di")) "DIMS preprocessing result" else "Data table")
  seed <- if (isTRUE(spec$seed) && !is.null(v$seed)) data.frame(Setting = "Random seed", Value = as.character(v$seed))
  po <- unlist(lapply(names(v$plot_opts), function(f) lapply(names(v$plot_opts[[f]]), function(a) {
    x <- v$plot_opts[[f]][[a]]
    data.frame(Setting = sprintf("Plot option%s: %s", if (f == ".all") "" else paste0(" (", f, ")"), opt_label(a)),
               Value = if (is.null(x)) "(automatic)" else paste(x, collapse = ", "))
  })), recursive = FALSE)
  do.call(rbind, c(list(src), rows, list(seed), po))
}

#' Build, rename and run the calls of a spec; returns the code and what to show.
#' `n` numbers the objects (diff_3, diff_3_plt) so analyses never overwrite
#' each other in the replication script.
run_analysis <- function(spec, v, ctx, n = 1) {
  po <- v$plot_opts
  v <- resolve_values(spec, v[names(v) != "plot_opts"])
  v$plot_opts <- po
  if (!isTRUE(spec$di) || is.null(v$src)) v$src <- "data"
  if (identical(v$src, "di") && is.null(ctx$di)) stop("There is no DIMS preprocessing result yet.", call. = FALSE)
  if (identical(v$src, "data") && is.null(ctx$data)) stop("Load data first (Data page).", call. = FALSE)
  for (i in spec$inputs)
    if (isTRUE(i$required) && is.null(v[[i$id]]) && (is.null(i$when) || when_ok(i$when, v)))
      stop("Please choose: ", i$label, call. = FALSE)
  miss <- spec$needs[!vapply(spec$needs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("This analysis needs the package(s) ", paste(miss, collapse = ", "),
                         ": install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))", call. = FALSE)
  steps <- apply_plot_opts(spec$build(v, ctx), v$plot_opts)
  roles <- names(steps)
  prefix <- paste0(spec$id, "_", n)
  new <- ifelse(roles == "res", prefix, paste0(prefix, "_", roles))
  map <- stats::setNames(lapply(new, as.name), roles)
  steps <- lapply(steps, function(cl) do.call(substitute, list(cl, map)))
  names(steps) <- new
  if (isTRUE(spec$seed)) steps <- c(list(call("set.seed", as.integer(v$seed %||% 123L))), steps)
  env <- new.env(parent = globalenv())
  env$data <- ctx$data
  env$di <- ctx$di
  out <- run_steps(steps, env)
  objs <- mget(new, envir = env)
  shown <- spec$show(stats::setNames(objs, roles), v)
  plots <- Filter(is_drawable, shown$plots %||% list())
  # steps, env and plot_src let a single plot be re-made with other options (replot())
  list(code = fmt_steps(steps), tables = shown$tables %||% list(), plots = plots,
       gt = shown$gt, notes = shown$notes, messages = out$messages, warnings = out$warnings,
       settings = settings_table(spec, v), objects = stats::setNames(new, roles), values = v,
       steps = steps, env = env, plot_src = plot_paths(plots, objs), code_head = character())
}

# Values offered by a level picker; with a dimsprepr result the QC labels are
# left out (pondeR leaves QC samples out by itself)
col_levels <- function(df, col, drop = NULL) {
  if (length(col) != 1 || !col %in% names(df)) return(character())
  x <- df[[col]]
  lv <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(stats::na.omit(x))))
  setdiff(lv, drop)
}

# The value a column or level picker starts with, given its choices `ch`:
# its defaults found in the data, else the first choice when one is needed
default_for <- function(i, ch) {
  d <- intersect(i$default, ch)
  if (length(d)) return(if (isTRUE(i$multiple)) d else d[1])
  if ((isTRUE(i$required) || isTRUE(i$first)) && length(ch)) ch[1]
}

# The tables the pickers list: the data, or the sample information and the
# features of a dimsprepr result
pick_frames <- function(src, data, di) {
  if (identical(src, "di")) {
    if (is.null(di)) return(list(meta = NULL, feat = NULL))
    list(meta = di$metadata[setdiff(names(di$metadata), "Group_")], feat = as.data.frame(di$data_nonpls))
  } else list(meta = data, feat = data)
}

#' Values an analysis starts with for a data set (first suitable columns);
#' the app pre-fills its pickers the same way, and the tests use it
input_defaults <- function(spec, ctx, src = "data") {
  fr <- pick_frames(src, ctx$data, ctx$di)
  v <- list(src = src)
  for (i in spec$inputs) {
    v[i$id] <- list(switch(i$type,
      col = default_for(i, unlist(col_choices(fr[[i$from]], i$kind), use.names = FALSE)),
      lvl = default_for(i, col_levels(fr$meta, v[[i$of]], if (src == "di") ctx$qc)),
      num = i$value, sel = i$selected, chk = i$value, txt = i$value))
  }
  if (isTRUE(spec$seed)) v$seed <- 123L
  v
}
