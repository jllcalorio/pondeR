# pondeR apps: developer notes

Two point-and-click apps share this folder's code:

* **pondeR app** (`inst/app`, `run_app()`): load data, choose an analysis,
  and export every result to one Excel workbook and an HTML report, with a
  log and an R script that reproduce the session.
* **DIMS app** (`inst/dimsapp`, `run_dims_app()`): quality checks and
  preprocessing of DIMS metabolomics data with dimsprepr. Its `app.R`
  sources `../app/R/*.R` and serves `../app/www` under `pondeR-www/`, then
  adds its own pages. Its result (`.rds`) opens on the pondeR app's Data page.

```r
pondeR::run_app()                    # installed package
pondeR::run_dims_app()
shiny::runApp("inst/app")            # while developing, after devtools::load_all()
shiny::runApp("inst/dimsapp")
pondeR::run_app(allow_rds = FALSE)   # deployed for others: no opening of .rds files
```

## Pages

| Page | What it does |
|:--|:--|
| Home | Steps, status of the session, a tile for every analysis |
| Data | Upload CSV/Excel, paste a Google Sheets link, load a template, or open a DIMS result (`.rds`, choose a method combination); preview; column checks; change column types; templates (view, CSV, Excel, use) |
| Analyze | One analysis at a time: options on the left, result on the right. Before a run it shows the first rows of the loaded data. Analyses that accept a dimsprepr result have an "Analyse" switch (data table / DIMS preprocessing result) |
| Results | Every run of the session; view, run again with its settings, remove; download one Excel workbook, an HTML report, all plots |
| Log | Activity log (.txt), R script (.R), data check with fingerprint comparison, how to replicate |
| Help & About | Quick start, data layout, choosing an analysis, DIMS, Excel, replication, troubleshooting, issues and contact, citation |

The DIMS app has Home, Data (with a **Sample information** tab: the columns
of sample ID, group, QC and blank labels, batch, injection order, subject),
**Quality checks** (the Analyze page with `DIMS_SPECS`: raw-data checks, and
before/after checks of the preprocessing result), **Preprocess**
(`DI_SPEC`; method combinations; processed data of any stage as CSV or every
stage as Excel; save/open `.rds`), Results, Log and its own Help.

## Files

Shiny sources `R/*.R` automatically, in alphabetical order. Only `helpers.R`
and `specs.R` run code when sourced (constants, templates, `SPECS`); the
others only define functions.

| File | Contents | Needs Shiny |
|:--|:--|:--|
| `app.R` | UI (`page_navbar`) and the pondeR app's own server parts: opening a DIMS result, the Home status | yes |
| `../dimsapp/app.R` | the DIMS app: its pages, the sample information, preprocessing runs, processed data, Home and Help | yes |
| `R/server.R` | server parts both apps share (`core_server()`): data loading and changes, analyses, results, Excel, report, figures, Customize, log, script | yes |
| `R/helpers.R` | reading data (CSV, Excel, Google Sheets), fingerprint (`FINGERPRINT_SRC`), data check, templates (`TEMPLATES`), R code generation (`mk()`, `fmt_call()`), running code (`run_steps()`), result tables, plot options (`plot_options()`, `apply_plot_opts()`), figure files (`save_plot()`, `zip_plots()`), the HTML report (`write_report()`), Excel workbook (`write_workbook()`), `run_analysis()` | no |
| `R/specs.R` | one `spec()` per analysis (`SPECS`); the DIMS app's sample information (`MAP_SPEC`), preprocessing (`DI_SPEC`) and checks (`DIMS_SPECS`) | no |
| `R/workflow.R` | DIMS runs (`run_dims()`, `di_record()`, `di_stage()`), data changes (`prep_call()`), re-making one plot (`replot()`, `customize_args()`), script blocks, `build_script()`, `log_text()` | no |
| `R/widgets.R` | input widgets from a spec, plot option widgets, the analysis module (`spec_options_ui()`, `spec_server()`, `restore_values()`), figure settings, the Customize dialog, the result view (`result_ui()`) | yes |
| `R/pages.R` | page layouts and help text; `strong()`, `code()` and `ext_link()` here keep punctuation next to them | yes |
| `www/app.css`, `www/app.js` | styles; copy-to-clipboard; pickers that cannot share a column |

## How an analysis works

Each analysis is a `spec()` in `R/specs.R`:

* `inputs`: the options, built with `pick()` (columns), `lvls()` (levels of a
  column), `num()`, `sel()`, `chk()`, `txt()`. Options can be `required`, have
  `default`s (column names tried in order), a `tip`, `adv = TRUE` (under "More
  options") and `when = list(other_input = value)` (shown only then).
* `build(v, ctx)`: returns a named list of calls, made with `mk()`. `v` holds
  the chosen values, `ctx` the data (`ctx$data`), the dimsprepr result
  (`ctx$di`) and the QC labels. `mk()` leaves out arguments equal to their
  default, so the code shows only what was chosen. Use `need(ok, message)` for
  checks that should stop with a clear message.
* `show(R, v)`: turns the results (named like the calls) into
  `list(tables, plots, gt, notes)` for the screen and the workbook.
* `excl` (optional): column pickers that cannot share a column; `app.js`
  greys out, in each, the columns the others hold. `swap = c(feat = "conf",
  conf = "feat")` adds a button on each chosen column that moves it to the
  other picker (linear and logistic regression: Predictors and Adjust for).

"Run again with these settings" (Results) sets `rv$restore`; the analysis'
module puts the result's values back into its widgets (`restore_values()`)
and redraws its plot options with them.

`run_analysis()` names the objects `<id>_<n>` and `<id>_<n>_<role>`, so
analyses never overwrite each other in the script, runs the calls, and keeps
the code, tables, plots, messages, warnings and a settings table.

### Adding an analysis

1. Add a `spec()` to `SPECS` (copy a similar one). `di = TRUE` if the function
   accepts a dimsprepr result; `seed = TRUE` if it is random (a seed option
   is added and `set.seed()` goes into the code); `needs` lists Suggests
   packages it uses; `template` names the template that suits it.
2. If no template fits, add one to `TEMPLATES` in `helpers.R` (a dictionary
   and a `make()` function with a fixed seed).
3. Run `devtools::test(filter = "app")`: every spec is run on its template and
   its code must parse.

## Plots

* **Plot options** come from the plot functions themselves (every pondeR
  plot function has `theme`, `base_size`, `font_family`, `x_angle` and
  `y_angle`, offered under "All plots"; when the plots of an analysis start
  from different values, the "All plots" field starts empty): `plot_calls_of()`
  finds the plot functions a `build()` calls through `mk()` (and the
  arguments it already sets), and `plot_options()` turns each remaining
  argument into a widget (type from its default, label from `OPT_LABELS`,
  tooltip from the help page). Arguments about the data or the analysis are
  in `PLOT_SKIP`; for analyses that draw their own plots (`STYLED_FUNS`, e.g.
  `run_auc()`) only styling arguments are offered. Changed options are added
  to the plot calls by `apply_plot_opts()`, so they are in the R code.
  A new plot function in a spec gets its options automatically.
* **Customize**: `run_analysis()` keeps the calls (`steps`), their objects
  (`env`) and where each shown plot comes from (`plot_src`, found by
  `plot_paths()`). `replot()` re-runs the call that made a plot with new
  arguments (from the seed for random analyses) and updates the plots, the
  code and the settings. Analyses rewrite their script block; a customized
  DIMS plot adds a block, because later steps may use the preprocessing as
  it was.
* **Figures**: `save_plot()` writes PNG, TIFF, JPEG, PDF or SVG; a plot's size
  is its Customize size, else the size set for all figures, else its own
  (`plot_size()`). The figure settings exist twice (Analyze and Results) and
  the server keeps them in step.
* **Layout**: pages with a sidebar fill the window (`page_navbar(fillable =)`),
  so the sidebar and the main area scroll separately; on phones the page
  scrolls as usual.

## Replication

Everything that changes the data or makes a result adds a block to the
script: data loaded (`D1`), data changes (`C1`), DIMS preprocessing, analyses
(`A01`, ...). Removing a result from Results leaves its block out of the
script; data and preprocessing blocks always stay, because later steps use
them.

`check_data()` (the source is `FINGERPRINT_SRC`, written into every script)
gives an MD5 of the data as R sees them: column names and order, column types
(integer and double count as the same), factor levels and values. The script
calls it after reading and after each change, so anyone who runs it learns at
once whether they have the same data.

The workbook (`write_workbook()`) has a Contents sheet with links, one sheet
per analysis (settings, tables, notes, plots, R code), Data check, Data
(optional), R script and Log. `tidy_xlsx()` removes the links to missing
drawing files that openxlsx writes for every sheet; Excel ignores them, but
Python's openpyxl and pandas refuse such files.

## Tests

`tests/testthat/test-app.R` (about 40 s; skipped on CRAN):

* templates read back the same from CSV and Excel; separator guessing;
  fingerprint behaviour; data checks;
* code generation (defaults left out, valid R, line breaks);
* every analysis on its template, with valid R code;
* DIMS preprocessing, one and several method combinations, analyses on the
  result; every DIMS check on the raw data and on the result; processed data;
* plot options left untouched change nothing (both apps), the "All plots"
  angles, the declared exclusive pickers;
* the script replicates the session (data checks pass, same tables), the
  workbook (sheets, pictures, no broken links) and the log;
* the report (one image per plot, removed results left out);
* the servers, with `shiny::testServer()`: load a template, change a column
  type, run an analysis, run it again (pondeR app); load data, set the
  sample information, run a check and the preprocessing (DIMS app).

In Positron or RStudio: `devtools::test(filter = "app")` (or
`devtools::test()` for the whole package).

## Known limitations and ideas

* Google Sheets links are turned into CSV export links
  (`data_url()`); this was not tried against a live sheet. The sheet must be
  shared as "Anyone with the link".
* OPLS-DA: with "Orthogonal components" left empty, ropls chooses the number
  and builds no model when the first orthogonal component is not
  significant; the app then says so. Setting 1 forces one component.
* Mixed models need repeated measures (a subject on several rows); the DIMS
  example data have none, so the app explains instead of fitting.
* Plot options are text boxes for arguments whose default is a fixed value
  (e.g. `plot_type = "boxplot"`): the tooltip gives the allowed values.
* Not in the app yet: `plot_multi_y()`, `run_reduce()`, `run_relabel()`,
  `run_randomize()`, `run_subset()`, `render_metabolomics()`.
* dimsprepr: the DIMS app follows dimsprepr 1.0.0.9000 (conditioning QCs
  and ComBat batch alignment need it; everything else also runs on 1.0.0).
  If `run_DIpreprocess()` arguments or result fields change, update
  `DI_SPEC` (`specs.R`) and `di_tables()` / `di_plots()` (`workflow.R`).
  `plot_qc_metrics()` (retention time, peak width, m/z error) is not offered:
  it needs per-injection tables that DIMS data do not have.
* The checks after preprocessing list the raw data's features in their
  feature pickers; features the preprocessing removed are skipped by
  dimsprepr with a warning.
* The greyed-out pickers rely on selectize's disabled options (Shiny's
  selectize 0.15); the server does not re-check, but `run_linreg()` and
  `run_logreg()` keep a column given twice as a predictor only.
