# R/guide.R -- the Guide tab: what OMICohort is, what ARACNe -> VIPER buys, and how to read
# what comes back. Added 2026-08-30 (step 109).
#
# WHY THIS FILE EXISTS RATHER THAN A BLOCK OF HTML IN app.R. Two reasons, and the second is
# the one that will still matter in a year.
#
#   1. app.R has no test harness. The house rule is already written at R/plots.R's
#      KIND_INFO: "Each explanation is declared BESIDE the text it explains, never in app.R
#      -- an explanation that drifts from the sentence it annotates is exactly the failure a
#      reader cannot see." A whole page of explanation deserves the rule more, not less.
#
#   2. EVERY FIGURE ON THE PAGE IS DERIVED, NONE IS TYPED. The four markdown documents have
#      tests/test_doc_integrity.R holding them to the files; a Shiny tab is invisible to it.
#      A hand-written landing page would therefore be the one document in this project with
#      no staleness guard on it at all -- and it would be the first thing a new reader sees.
#      So guide_facts() reads the registry and the scans the app has already loaded, and
#      guide_html() may only interpolate what guide_facts() returned. Nothing here is
#      allowed to state a number the files do not currently say.
#
# The prose is the exception to that and is deliberately so: sentences about what a hazard
# ratio MEANS cannot be derived, they can only be written and read. What is guarded is that
# no sentence carries a stale count beside it.
#
# Returns character HTML, not shiny tags, for the reason R/plots.R gives at .html_escape():
# R/ is a plain function library and a web dependency has no business in it. app.R wraps the
# result in HTML() exactly once.


# ---- 1. the facts -------------------------------------------------------------------

# Pick the scan whose estimand the app actually reports for (tissue, endpoint). When a
# tissue declares a stratifier the ADJUSTED scan is that estimand -- breast reports the
# PAM50-adjusted scan, lgg the IDH-adjusted one -- and the marginal sibling is kept only for
# comparison. Derived from the names on disk rather than listed, so a tissue that gains or
# loses an adjusted arm moves this page with it.
.guide_scan_name <- function(ep, scans) {
  base <- paste0("mr_scan_", tolower(ep))
  cand <- grep(paste0("^", base), names(scans), value = TRUE)
  if (!length(cand)) return(NULL)
  adj <- setdiff(cand, base)
  if (length(adj)) adj[[1]] else base
}

# Same, for the discovery -> validation table, with one hard exclusion: `_inverted` is a
# SENSITIVITY arm (the split run the other way round) and is circular by construction, so it
# must never be read as a result. Naming it here rather than filtering it downstream keeps
# the exclusion where a reader of this file will see it.
.guide_discval_name <- function(ep, scans) {
  cand <- grep(paste0("^mr_discval_", tolower(ep)), names(scans), value = TRUE)
  cand <- cand[!grepl("_inverted$", cand)]
  if (length(cand)) cand[[1]] else NULL
}

# The FDR threshold, declared ONCE. It is both counted with (n_fdr) and printed in the
# caption under the table; two copies of it is how a page ends up counting at one threshold
# and claiming another.
GUIDE_FDR <- 0.05

.guide_col <- function(d, nm) if (!is.null(d) && nm %in% names(d)) d[[nm]] else NULL

# The endpoints a tissue was actually SCANNED at, read off the scan names -- not
# endpoints_of(), which returns every endpoint the registry declares. Those are not the same
# set and the difference is exactly the thing a reader would be misled by: breast and lgg
# both register DSS at k=1, below POOL_MIN_K, so it is declared and never scanned. Listing
# "OS, DFS, DSS" against every tissue would promise seven analyses that do not exist.
.guide_scanned_eps <- function(scans, primary) {
  ep <- sub("^mr_scan_([a-z]+).*$", "\\1", grep("^mr_scan_", names(scans), value = TRUE))
  ep <- toupper(unique(ep))
  c(intersect(primary, ep), sort(setdiff(ep, primary)))    # primary first, then the rest
}

# One row of the data table. Every field is NULL-safe: a tissue staged but not yet scanned
# must render as a tissue with no scan, never as an error and never as a silent absence.
.guide_tissue <- function(ct, scans, registry) {
  co   <- cohorts_for(ct, registry = registry)
  eps  <- endpoints_of(ct, registry = registry)
  prim <- primary_endpoint_of(ct)

  strat <- unique(unlist(lapply(co, function(x) stratifiers_of(x, registry = registry))))
  strat <- setdiff(strat, c("none", NA, ""))

  sn <- .guide_scan_name(prim, scans)
  s  <- if (!is.null(sn)) scans[[sn]] else NULL
  q  <- .guide_col(s, "q")
  k  <- .guide_col(s, "k"); n <- .guide_col(s, "n"); ev <- .guide_col(s, "events")

  dn <- .guide_discval_name(prim, scans)
  d  <- if (!is.null(dn)) scans[[dn]] else NULL

  list(ct = ct, label = cancer_label_of(ct), n_cohorts = length(co),
       # n_cohorts counts what the REGISTRY holds; n_cohorts_ep counts what can actually
       # enter the primary pooled estimate, which is fewer wherever a cohort records a
       # different endpoint. They differ in five of the seven tissues, and printing the
       # first beside a patient total derived from the second is what made the landing
       # page's lead sentence count its two halves over different sets (step 178).
       n_cohorts_ep = length(cohorts_for(ct, prim, registry = registry)),
       endpoints = eps, scanned_eps = .guide_scanned_eps(scans, prim),
       primary = prim, strata = strat,
       # horizon_for() returns NULL for a tissue that declares no tau (breast runs full
       # follow-up). is.na(NULL) is logical(0) and `if (logical(0))` is an ERROR rather than
       # FALSE, so it is normalised HERE, once, instead of at each place that reads it.
       horizon = { h <- tryCatch(horizon_for(ct, prim), error = function(e) NULL)
                   if (!length(h)) NA_real_ else as.numeric(h[[1]]) },
       scan = sn, n_tf = if (is.null(s)) NA_integer_ else nrow(s),
       k = if (is.null(k)) NA_integer_ else stats::median(k, na.rm = TRUE),
       n = if (is.null(n)) NA_integer_ else max(n, na.rm = TRUE),
       events = if (is.null(ev)) NA_integer_ else max(ev, na.rm = TRUE),
       n_fdr = if (is.null(q)) NA_integer_ else sum(q < GUIDE_FDR, na.rm = TRUE),
       discovered = if (is.null(d)) NA_integer_ else sum(d$discovered, na.rm = TRUE),
       replicated = if (is.null(d)) NA_integer_ else sum(d$replicated, na.rm = TRUE))
}

# scans_by_ct  -- app.R's SCANS_BY_CT (already read at startup; this adds no I/O)
# features_by_ct -- app.R's FEATURES_BY_CT, for the TF vocabulary the selectors offer
guide_facts <- function(scans_by_ct, features_by_ct = NULL, registry = COHORTS) {
  cts <- sort(unique(registry$cancer_type))
  ti  <- lapply(cts, function(ct)
    .guide_tissue(ct, if (is.null(scans_by_ct[[ct]])) list() else scans_by_ct[[ct]], registry))
  names(ti) <- cts

  # Networks IN USE, resolved through the registry rather than by listing networks/: the
  # directory also holds gse9891, the second ovarian network that was evaluated and
  # deliberately NOT committed. Counting the directory would put it on the page as though
  # the tool queried it.
  # FAIL LOUD IF A DECLARED NETWORK IS NOT ON DISK. Two things used to conspire here, and
  # the result was a false sentence rendered with no error (found 2026-08-31, step 119, and
  # confirmed by moving one file aside: the page went from 8 to 7 in silence):
  #
  #   - regulon_paths_for() ends in `p[file.exists(p)]`, so a missing regulon is DROPPED, not
  #     reported. That is right for its other caller -- batch_regulators() needs the ones that
  #     are there -- and wrong here, where the length IS the claim.
  #   - this line then wrapped it in tryCatch(..., error = character(0)), which turns "I could
  #     not tell" into "zero" and hands it to .g_int() as a fact.
  #
  # A deployment that ships code and data but not networks/ (50 MB of regulons that the app
  # never reads -- VIPER scores are precomputed into viper_*.h5) would have published a landing
  # page reading "0 tissue-specific ARACNe networks covering 1,598 transcription factors".
  # The registry is passed through as well: guide_facts() takes a `registry` argument and this
  # call ignored it, so the count answered to the global COHORTS whatever it was given.
  want <- unique(registry$network_dir[nzchar(registry$network_dir)])
  nets <- unique(unlist(lapply(cts, regulon_paths_for, registry = registry)))
  if (length(nets) < length(want)) {
    have <- basename(dirname(nets))
    stop(sprintf(paste0(
      "the registry declares %d ARACNe network(s) but only %d regulon file(s) are on disk; ",
      "missing: %s.\nThe Guide states this count as fact, so it must not be quietly short. ",
      "Expected at networks/<dir>/regulon_<dir>.rds under %s.\nIf this is a deployment that ",
      "deliberately omits networks/, ship the regulons (about 50 MB) -- the count and the ",
      "candidate-regulator range on the landing page both come from that directory."),
      length(want), length(nets),
      paste(setdiff(want, have), collapse = ", "), ROOT))
  }

  tf <- if (is.null(features_by_ct)) NA_integer_ else
    length(unique(unlist(lapply(features_by_ct, function(f) f[["viper"]]))))

  # The candidate-regulator list each ARACNe run was seeded with, read off the network
  # directories the registry actually points at -- NOT by listing networks/, for the same
  # reason `nets` is not: gse9891 has one too and is deliberately not in use.
  # Every network the registry points at keeps the list it was offered as tf_list_<dir>.txt,
  # since 0.1.8 breast too (networks/tcga_brca, review item G31; the March network in
  # networks/tcga kept its list under the run's own name, tf_list.txt, and is no longer used).
  # So this range is read from every network in use, which a figure on a page must be able to prove.
  tfl <- lapply(unlist(lapply(unique(dirname(nets)), list.files,
                              pattern = "^tf_list_.*[.]txt$", full.names = TRUE)),
                function(f) readLines(f, warn = FALSE))
  reg <- if (length(tfl)) range(lengths(tfl)) else c(NA_integer_, NA_integer_)

  # Tissues whose VIPER scores come from more than one network, for the regulon section's text
  # (step 324). A list, so the figure checks do not take its counts for page figures: the
  # page prints them as words.
  multi_net <- as.list(Filter(function(n) n > 1L, vapply(cts, function(ct)
    length(regulon_networks_for(ct, registry = registry)), integer(1))))

  list(n_cohorts = nrow(registry), n_types = length(cts), tissues = ti,
       # The cohorts the seven primary scans are actually built from. `patients` and `events`
       # below are summed over exactly these, so the page can say how many cohorts the
       # patients come from instead of implying that all registered ones contribute.
       n_cohorts_pooled = sum(vapply(ti, function(t) t$n_cohorts_ep, integer(1))),
       n_networks = length(nets), n_tf = tf, multi_net = multi_net,
       n_reg_min = reg[[1]], n_reg_max = reg[[2]],
       patients = sum(vapply(ti, function(t) if (is.na(t$n)) 0L else as.integer(t$n), integer(1))),
       events = sum(vapply(ti, function(t) if (is.na(t$events)) 0L else as.integer(t$events), integer(1))))
}


# ---- 2. the page --------------------------------------------------------------------

.g_int <- function(x) if (is.na(x)) "n/a" else formatC(as.integer(x), format = "d", big.mark = ",")
.g_esc <- function(x) .html_escape(x)
.g_join <- function(x) paste(.g_esc(x), collapse = ", ")
# A small count as a word ("three times", "the ten strongest"), for the rules the 0.1.11 text
# states (step 324). Stops outside one to ten rather than printing a digit in a sentence
# written for a word.
.g_word <- function(n) {
  w <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
  if (length(n) != 1L || !is.numeric(n) || is.na(n) || n != round(n) || n < 1 || n > length(w))
    stop(".g_word(): no word for ", paste(n, collapse = ", "))
  w[[n]]
}
# "a, b or c"
.g_or <- function(x) if (length(x) < 2L) x else paste(paste(x[-length(x)], collapse = ", "), "or", x[length(x)])
# The drawer's sentence about tissues scored by more than one network (step 324). It says
# "two buttons", so it refuses any tissue with other than two: that sentence would be false.
.guide_multi_net <- function(m) {
  if (!length(m)) return("In the Multiple query, each tissue&rsquo;s panel has its own.")
  if (any(unlist(m) != 2L))
    stop("the Guide says 'two buttons switch between them', but these tissues have other than two ",
         "networks: ", paste(names(m)[unlist(m) != 2L], collapse = ", "))
  paste0(.g_or(sprintf("%s scores combine %s networks", .g_esc(tools::toTitleCase(names(m))),
                       vapply(m, .g_word, ""))),
         "; two buttons switch between them. In the Multiple query, each tissue&rsquo;s panel has its own.")
}

# A link to ANOTHER TAB of this app (step 249). The Guide and About each send the reader to
# the other, and until this step only in words: the Guide has no visible nav item (the brand
# is the way in), so "on the Guide tab" named something a reader could not see to click.
# Deliberately NO href. It is not a URL, and tests/test_about_derived.R holds the About page's
# href set to exactly ABOUT_PEOPLE$links, the external links a reader acts on unchecked.
# app.R's click handler reads data-goto and switches tabs; tests/test_guide_derived.R holds
# every data-goto to a real tab title and the handler to its observer.
.tab_link <- function(tab, text)
  sprintf('<a class="guide-tablink" role="button" tabindex="0" data-goto="%s">%s</a>',
          .g_esc(tab), .g_esc(text))

# THE ENDPOINT COLUMN CARRIES THE PRIMARY MARK, rather than a column of its own. Until step
# 142 this table had nine columns and two of them were about endpoints: one listing what was
# scanned and one naming which is primary. The primary endpoint is always one of the scanned
# ones, so the second column repeated a value already on the row and cost a ninth of the width
# to do it. Bolding it inside the list says the same thing in one column.
#
# tests/test_guide_derived.R section 3 reads this row for the presence of each SCANNED endpoint
# and the absence of each declared-but-unscanned one, with fixed = TRUE. Wrapping the primary
# in <b> does not disturb that: the substring is still there. Do not switch the join to
# something that puts markup BETWEEN the letters of an endpoint name.
.guide_eps <- function(t) {
  if (!length(t$scanned_eps)) return("none")
  paste(vapply(t$scanned_eps, function(e)
    if (identical(e, t$primary)) paste0("<b>", .g_esc(e), "</b>") else .g_esc(e),
    character(1)), collapse = ", ")
}

# ---- the page's building blocks (step 373) ------------------------------------------------
# THE GUIDE IS SHORT ON PURPOSE (the author, 2026-12-29): the main idea is visible, about 700
# words, and the technical detail is in folds. Before adding a visible sentence, ask whether it
# belongs in a fold, or beside the figure in FIGURE_HELP (R/plots.R). The long version it replaced
# is in backups/2026-12-29_step373_guide_in_app/. Every number comes from guide_facts() or from a
# constant; tests/test_guide_derived.R holds the page to both.
.fold <- function(title, ...) paste0('<details class="fig-help guide-fold"><summary>', title,
                                     '</summary>', ..., '</details>')
.li <- function(...) paste0('<li>', c(...), '</li>', collapse = "")
.ul <- function(...) paste0('<ul class="guide-list">', .li(...), '</ul>')
.tbl <- function(head, rows) paste0('<div class="guide-wrap"><table class="guide-tbl"><thead><tr>',
  paste0('<th>', head, '</th>', collapse = ""), '</tr></thead><tbody>',
  paste0('<tr>', rows, '</tr>', collapse = ""), '</tbody></table></div>')
.td <- function(...) paste0('<td>', c(...), '</td>', collapse = "")

# The cancer types as a sentence, from the registry's own labels.
.guide_types <- function(f) {
  x <- vapply(f$tissues, function(t) .g_esc(sub('^(.)', '\\L\\1', t$label, perl = TRUE)), "")
  paste0(paste(x[-length(x)], collapse = ', '), ' and ', x[length(x)])
}

# Which cancer types, how many cohorts, patients and events.
.guide_table <- function(f) .tbl(
  c("Cancer type", "Cohorts", "Endpoints", "Patients", "Events"),
  vapply(f$tissues, function(t) .td(paste0("<b>", .g_esc(t$label), "</b>"), .g_int(t$n_cohorts),
                                    .guide_eps(t), .g_int(t$n), .g_int(t$events)), ""))

# The folded one: the genome-wide scans and their settings.
.guide_scan_table <- function(f) .tbl(
  c("Cancer type", "Cohorts combined", "Follow-up horizon", "Stratified by",
    paste0("TFs with q &lt; ", format(GUIDE_FDR)), "Replicated"),
  vapply(f$tissues, function(t) .td(
    paste0("<b>", .g_esc(t$label), "</b>"), .g_int(t$k),
    if (is.na(t$horizon)) "full" else paste(.g_int(t$horizon), "months"),
    if (length(t$strata)) .g_esc(c(pam50 = "PAM50 subtype", idh = "IDH status")[[t$strata]]) else "none",
    .g_int(t$n_fdr), if (is.na(t$replicated)) "n/a" else
      sprintf("%s of %s", .g_int(t$replicated), .g_int(t$discovered))), ""))

guide_html <- function(f) paste0(
'<div class="guide">',
'<div class="guide-hero">',
'<h2 class="guide-h1"><img src="logo_full.png" class="guide-logo" alt="OMICohort"></h2>',
'<p class="guide-lead"><b>See how a gene relates to patient survival.</b> OMICohort shows whether patients ',
'with a higher score for a gene had better or worse outcomes, in <b>', .g_int(f$n_cohorts),
' patient cohorts</b> from <b>', .g_int(f$n_types), ' cancer types</b>.</p>',
'</div>',

'<p>Choose a cancer type and a gene to get:</p>',
.ul('a forest plot with the result of each cohort and the combined result',
    'survival curves for each cohort',
    'a table of the numbers'),
'<p>You can download the figures and the table.</p>',
'<p>Two scores are available. <b>mRNA expression</b> can be queried for any gene in the data. ',
'<b>TF activity</b> can be queried for transcription factors (TFs), and is estimated from the expression ',
'of the TF&rsquo;s target genes.</p>',
'<p>Each cohort is analysed on its own before the results are combined. The main analyses cover ',
.g_int(f$patients), ' patients and ', .g_int(f$events), ' recorded events in ', .g_int(f$n_cohorts_pooled),
' of the cohorts.</p>',

'<h3 class="guide-h2">Tabs overview</h3>',
.ul('<b>Single query</b>: one gene in one cancer type.',
    paste0('<b>Multiple query</b>: one gene in all ', .g_int(f$n_types), ' cancer types, side by side.'),
    '<b>Multiple genes</b>: up to 10 genes in one cancer type.',
    '<b>Protein (RPPA)</b>: protein levels measured in TCGA tumours.'),

'<h3 class="guide-h2">What TF activity means</h3>',
'<p>A TF works as a protein, so its mRNA level can say little about how active it is. OMICohort looks at ',
'the TF&rsquo;s target genes instead. When the genes it activates are high in a tumour and the genes it ',
'represses are low, the TF gets a high activity score for that patient. The targets are inferred ',
'separately for each tissue. Activity and mRNA can point in opposite directions, and you can query both.</p>',
.fold('How the activity score is computed',
  .ul(paste0('<b>ARACNe</b> infers the target genes of each TF from how their expression varies together across ',
             'the tumours of one tissue. Each target has a direction (activated or repressed) and a weight. ',
             'The targets of a TF are called its regulon.'),
      paste0('<b>VIPER</b> checks in each patient whether the targets move in the expected direction, and gives ',
             'a normalized enrichment score (NES). The survival model uses this score.')),
  '<p>There are ', .g_int(f$n_networks), ' networks: one for each cancer type, and a second one for breast. ',
  'The two breast networks come from TCGA and SCAN-B, and both are used to score every breast tumour. ',
  'Together the networks cover ', .g_int(f$n_tf), ' TFs from the ',
  '<a href="https://humantfs.ccbr.utoronto.ca/" target="_blank" rel="noopener">Human Transcription Factors</a> ',
  'database (v1.01; Lambert <i>et al.</i>, <i>Cell</i> 2018), with ', .g_int(f$n_reg_min), ' to ',
  .g_int(f$n_reg_max), ' in each network.</p>'),

'<h3 class="guide-h2">Reading the results</h3>',
'<p><b>Hazard ratio (HR).</b> The HR says how the risk of the event changes when the score is one standard ',
'deviation (SD) higher. An HR of 1.25 means a 25% higher risk at any given time. Above 1, a higher score goes ',
'with a worse outcome; below 1, with a better one. If the 95% confidence interval includes 1, there may be ',
'no effect at all.</p>',
'<p><b>Forest plot.</b> Each row is one cohort. The square is its HR and the line is the confidence interval. ',
'The diamond at the bottom is the combined result, and the sentence under the plot puts it in words. Look first ',
'at whether the cohorts point the same way.</p>',
'<p><b>Survival curves.</b> The patients of one cohort are split at the median score, and each curve shows how ',
'many in that half have not had the event yet. The curves are for looking at the data. The HR uses the exact ',
'score of every patient, so if the two disagree, go by the HR.</p>',
'<p>Click the &ldquo;?&rdquo; beside a heading in the app to see how to read that figure or table.</p>',

.fold('How the cohorts are combined',
  .ul(paste0('<b>Model.</b> Each cohort has its own Cox model, with the score standardized within that cohort. ',
             'The results are combined by random-effects meta-analysis (REML), because the cohorts differ in ',
             'platform, treatment and patients. The combined interval and p use the modified ',
             'Hartung-Knapp-Sidik-Jonkman method, which allows for how few cohorts there are.'),
      paste0('<b>I&sup2;</b> shows how much the cohorts disagree. Near 0% means no disagreement was detected; with ',
             'few cohorts that is weak evidence that they agree. When it is high, the combined result may not ',
             'describe any single cohort well.'),
      paste0('<b>Follow-up horizon.</b> Each cancer type and endpoint has one horizon, the latest month at which ',
             'every cohort still has patients under follow-up. Later events are not counted, so all cohorts ',
             'cover the same period.'),
      paste0('<b>Stratification.</b> Breast models are stratified by PAM50 subtype and lower-grade glioma models by ',
             'IDH status. Each group has its own baseline risk, and the score is assumed to have the same effect in ',
             'all groups.'),
      paste0('<b>A &ldquo;!&rdquo; mark</b> means that the HR changed during follow-up, by the proportional hazards test. ',
             'The HR is then an average over time.'),
      paste0('<b>The axis</b> of the forest is logarithmic: HR 0.5 and HR 2 are equally far from the line at 1, ',
             'labelled &ldquo;', .g_esc(FOREST_NULL_LABEL), '&rdquo;.'),
      paste0('<b>An arrowhead</b> on the diamond means that it is cut to fit the plot. This happens when the combined ',
             'interval is more than ', .g_word(FOREST_EXTREME_RATIO), ' times as wide as the cohorts&rsquo; intervals ',
             'together. The full interval is in the right column.'))),

.fold('The results table and its CSV file',
  '<p>One row per cohort, and a last row, POOLED, for the combined result (k is the number of cohorts).</p>',
  .ul('<b>cohort</b>, <b>n</b> and <b>events</b>: the cohort, its patients, and how many had the event before the horizon.',
      '<b>HR</b>, <b>95% CI</b> and <b>p</b>: the hazard ratio per SD, its interval, and the test against 1.',
      '<b>log-rank p</b>: the test of the two survival curves.',
      paste0('<b>PH p</b>: the proportional hazards test. A <b>!</b> marks p &lt; ', format(PH_ALPHA),
             ': the HR changed during follow-up.'),
      '<b>stratified</b>: whether the model was stratified. The last row counts the cohorts that were.'),
  '<p>A cohort that could not be estimated keeps its row, without estimates. In Multiple query the table is behind ',
  'the &ldquo;', .g_esc(MQ_DETAIL_SHOW), '&rdquo; link.</p>',
  '<p>In Multiple genes, each row is a <b>gene</b>. <b>cohorts</b> is the number of cohorts with an estimate, and ',
  '<b>PH</b> is the number of cohorts with a &ldquo;!&rdquo;. The arrow opens the details of the gene. The genes ',
  'stay in the order you typed.</p>',
  '<p>The CSV file has more columns:</p>',
  .ul('<code>feature</code>, <code>endpoint</code>, <code>max_fu</code>: the query and its horizon in months',
      '<code>ci_lb</code>, <code>ci_ub</code>: the interval',
      '<code>logrank_p</code>, <code>ph_p</code>, <code>ph_violated</code>, <code>strata_adj</code>: the tests, the &ldquo;!&rdquo; and the stratification',
      '<code>pool_strata_k</code>: how many of the combined cohorts were stratified',
      paste0('<code>pool_ci_identified</code>: FALSE when fewer than ', format(POOL_MIN_K), ' cohorts were combined, ',
             'too few to estimate how much they differ'),
      '<code>HR_fe</code>, <code>p_fe</code>: the fixed-effect result on the same cohorts, for comparison')),

.fold('The regulon of a TF',
  '<p>For a TF, the section &ldquo;Regulon of&rdquo; under the forest has three columns: the targets it activates, ',
  'the targets it represses, and the TFs that target it. Each column shows the ',
  .g_word(as.integer(formals(regulon_of)$top)), ' strongest, and the bar shows how strong the link is.</p>',
  '<p>The CSV file has every target and the numbers behind the bars:</p>',
  .ul('<code>tfmode</code> (from -1 to 1) is the direction and strength of the co-expression with the TF.',
      '<code>likelihood</code> is the mutual information between them. It is not a 0 to 1 score.',
      '<code>score</code>, the number beside the bar, is the size of <code>tfmode</code> times <code>likelihood</code>.'),
  '<p>', .guide_multi_net(f$multi_net), '</p>'),

.fold('Tumour vs normal tissue',
  '<p>This panel shows whether the score is higher in the tumour than in normal tissue of the same patient. It is ',
  'background on the gene and says nothing about survival. Only some TCGA cohorts have such pairs.</p>',
  .ul('The number to read is the median difference within patients, with a Wilcoxon signed-rank p.',
      'One unit is one SD of the cohort&rsquo;s tumours. For mRNA the panel also gives a fold change, computed from TPM.',
      'Blood samples are not used as normal tissue.')),

.fold('The notes above the forest plot',
  '<p>There are up to four short annotations from outside the survival cohorts. They do not change the hazard ratio. ',
  'All except the DepMap annotation are <b>breast only</b>.</p>',
  .ul('<b>DepMap.</b> Says when a gene is &ldquo;common essential&rdquo;: nearly every cancer cell line stops growing without it, which makes it a poor selective drug target.',
      '<b>CPTAC protein detection.</b> In how many breast tumours of a separate cohort mass spectrometry detected the protein. A low count means the protein is hard to measure.',
      '<b>CPTAC protein agreement.</b> For a TF, how well the score follows the measured protein in those tumours (Spearman correlation). Activity can change without the amount of protein changing, so a weak correlation does not count against the score.',
      paste0('<b>Copy number</b> (TF activity only). The HR before and after adjusting for the gene&rsquo;s own copy number. ',
             'A verdict is given only when the pooled association before adjusting has p &lt; ', format(MEDIATION_ALPHA),
             '. Only TCGA_BRCA and METABRIC have copy-number data, and with two cohorts no TF passes, so the note ',
             'says that they are too few to judge. These models are fitted without PAM50 stratification, so their HRs ',
             'can differ from the forest&rsquo;s.'))),

.fold('When a cohort or a curve is missing',
  '<p>The app always says what is missing and why:</p>',
  .ul('The cohort did not record the endpoint, or did not measure the gene.',
      'It has too few events, or its model could not be estimated.',
      'The curve cannot be drawn because half or more of the patients share the lowest score, often a gene that is not detected in most tumours. The HR is still shown.')),

'<h3 class="guide-h2">The cohorts</h3>',
'<p>All cohorts are public and have clinical follow-up. They come from TCGA, METABRIC, SCAN-B, CGGA and published ',
'series, most of them from GEO, and cover these cancer types: ', .guide_types(f), '.</p>',
'<p><b>Read overall survival (OS) with caution in breast cancer and lower-grade glioma.</b> The TCGA Pan-Cancer ',
'Clinical Data Resource advises this, because the TCGA patients need longer follow-up.</p>',

.fold('Cohorts, patients and events in each cancer type',
  .guide_table(f),
  '<p>The main endpoint of each cancer type is in bold, and patients and events are counted for it. OS is overall ',
  'survival. DFS covers the return or progression of the disease.</p>'),

.fold('What DFS means, and how the main endpoint was chosen',
  '<p><b>DFS</b> is the progression-free interval for TCGA, relapse-free survival for METABRIC, and each GEO ',
  'series&rsquo; own disease-free, relapse, recurrence, distant-metastasis or progression field. They all count the ',
  'disease returning or advancing, in some cohorts also death, but their definitions are not identical.</p>',
  '<p>If only one endpoint is recorded in at least ', .g_word(POOL_MIN_K), ' cohorts, it is the main endpoint. ',
  'Otherwise it is the one with more events in the TCGA cohort, leaving out endpoints that the TCGA Clinical Data ',
  'Resource advises caution for. This is why breast has DFS. Lower-grade glioma keeps OS because no other endpoint is recorded in ',
  .g_word(POOL_MIN_K), ' of its cohorts.</p>'),

.fold('Results for all TFs in each cancer type',
  '<p>In every cancer type, all TFs in the network were tested for the main endpoint. For a TF, the line under the ',
  'forest gives its rank in this list.</p>',
  .guide_scan_table(f),
  .ul(paste0('<b>q</b> is the p value adjusted for testing all TFs. Of the TFs with q &lt; ', format(GUIDE_FDR), ', at most about ',
             format(100 * GUIDE_FDR), ' in 100 are expected to be there by chance. TFs scored in one cohort only have no q.'),
      paste0('<b>Replicated.</b> The cohorts were split into two groups in advance. TFs found in the first group were ',
             'tested again in the second. The column shows how many held up, of how many were found. 0 of 0 means that ',
             'none was found in the first group, which has fewer patients than the full analysis.'),
      'Many TF scores are correlated, so these are not counts of independent findings.')),

'<h3 class="guide-h2">What a result does not show</h3>',
.ul('An association with survival does not show that the gene causes the outcome, or that a treatment will work.',
    paste0('If you try many genes, some will look significant by chance. For a TF, use the q value in the line under ',
           'the forest, which allows for all TFs tested.'),
    'TF targets are inferred from expression data. They are not proof that the TF binds those genes.',
    'OMICohort is for research, not for clinical decisions.'),

'<p class="guide-fine">Data sources, licence and citation are on the ', .tab_link("About", "About tab"), '.</p>',
'</div>')


# ---- 3. the page's own styling ------------------------------------------------------
# Kept here rather than in app.R's PAGE_CSS so the guide is one file -- prose, figures and
# presentation together. Every class is prefixed `guide-`, which is what keeps it clear of
# the `.note*` set that tests/test_note_classes.R pins by name.
GUIDE_CSS <- local({
  # local(), not a top-level loop: tests/test_source_side_effects.R requires every top-level
  # expression in R/ to be an assignment or a load, so that source()ing a file cannot RUN
  # anything -- the rule that came out of step 18, where sourcing drivers overwrote 26
  # artifacts. An assignment whose right-hand side does the work satisfies it honestly rather
  # than by hiding the work somewhere the check does not look.
  css <- "
/* No max-width since step 112: the Guide and About pages now run to the same edges as the
   four query tabs, which is what .narrow-page (1400px, 5% inset) already sets for all six.
   The 62rem cap was there for MEASURE -- prose at this width is a long line to track back
   from -- and that cost is real and accepted: matching the other tabs was the ask, and a
   landing page that is visibly narrower than every other tab reads as a different site. */
.guide { max-width: none; margin: 0 auto; padding: 0.5rem 0 3rem 0; line-height: 1.62; }
.guide-logo { height: 165px; width: auto; display: block; margin-left: -6px; }
/* Hero: lockup on the left, the lead paragraph beside it rather than under it (step 113).
   Under it, the logo left a wide empty band to its right on a page that is now full width,
   and the first sentence started 190px down. Scoped to `.guide-hero` so the base .guide-h1
   and .guide-lead margins keep working for the About page, which has no hero. It wraps on a
   narrow window because the row is flex-wrap, not because a breakpoint was written for it. */
.guide-hero { display: flex; flex-wrap: wrap; align-items: center; gap: 0.4rem 2rem;
              margin: 0.4rem 0 1.8rem 0; }
.guide-hero .guide-h1 { margin: 0; flex: 0 0 auto; }
.guide-hero .guide-lead { margin: 0; flex: 1 1 26rem; }
.guide p, .guide li { font-size: 108%; }
.guide-h1 { margin: 0.6rem 0 0.2rem 0; font-weight: 700; }
.guide-lead { font-size: 123% !important; color: #333; margin-bottom: 1.6rem; }
.guide-h2 { margin: 2.1rem 0 0.6rem 0; padding-bottom: 0.3rem; font-weight: 700;
            border-bottom: 2px solid #e6e6e6; }
/* MEASURED IN THE BROWSER, not reasoned about. Every percentage in this block resolves
   against the same 13px inherited base, so `.guide p` at 108% is 14.04px -- and `.guide-h3`
   at its original 104% was 13.52px, a sub-heading rendering SMALLER than the paragraph
   beneath it. That was true on the Guide from step 110 and nothing could see it: these
   percentages LOOK as though they were relative to the body text, and are not. It surfaced
   only when step 118 added a fourth level, which landed at 13px -- underneath the third as
   well. The ladder now reads as one: h2 23 / h3 15.86 / h4 14.56 / body 14.04 / fine 12.61,
   read off the live page rather than derived from the percentages, since the base is the
   thing that was wrong. Anything changed here has to be looked at in a browser again; no
   test in this suite can compute a font-size. */
.guide-h3 { margin: 1.4rem 0 0.35rem 0; font-weight: 700; font-size: 122%; }
/* A fourth level, added in step 118 for the About page: its source families sit inside
   `Licence and data terms` under an h4 of their own, and at .guide-h3 a single source name
   would carry the same weight as the heading introducing the whole list of them. Defined
   here and not in an About stylesheet because R/about.R deliberately declares none -- two
   stylesheets for two pages of the same document is how they start to look like different
   sites. tests/test_guide_derived.R's both-directions class check therefore reads BOTH
   rendered pages; until step 118 it read only the Guide, which was safe exactly as long as
   About used no class the Guide did not. */
.guide-h4 { margin: 1.1rem 0 0.3rem 0; font-weight: 700; font-size: 112%; color: #444; }
/* The institutional marks on About. Their aspect ratios differ by roughly a factor of five,
   the lab mark is square, the university's is a wide lockup, so the HEIGHT is declared per
   image in ABOUT_LOGOS and only the row is styled here; one shared height would render one of
   them at several times the visual weight of another. align-items:center puts a square and a
   wide lockup on a shared optical centre rather than a shared top edge. */
.guide-marks { display: flex; flex-wrap: wrap; align-items: center; gap: 0.6rem 2.2rem;
               margin: 1.2rem 0 0.4rem 0; }
.guide-mark { width: auto; display: block; }
.guide-list { margin: 0.4rem 0 0.9rem 0; }
.guide-list li { margin-bottom: 0.42rem; }
.guide-fine { font-size: 97% !important; color: #666; margin-top: 0.7rem; }
/* .tab_link(): an <a> with no href, so the browser gives it neither the pointer nor the
   underline a reader looks for; the colour already comes from the page-wide `a` rule. */
.guide-tablink { cursor: pointer; text-decoration: underline; }
/* A fold: .fig-help (app.R) gives the triangle; here it takes the page's own text size. */
.guide .guide-fold { margin: 8px 0; font-size: 1em; color: inherit; }
.guide .guide-fold > summary { color: __BRAND_PURPLE__; font-weight: 600; font-size: 108%; }
.guide .guide-fold[open] { border-left: 3px solid #d9cfe3; padding-left: 14px; margin-bottom: 16px; }
.guide .guide-fold[open] > summary { margin-left: -14px; padding-left: 11px; }
.guide .guide-fold ul { max-width: none; }
.guide-tbl { width: 100%; border-collapse: collapse; margin: 0.8rem 0; font-size: 99%; }
.guide-tbl th { text-align: left; border-bottom: 2px solid #ccc; padding: 0.4rem 0.55rem;
                white-space: nowrap; }
.guide-tbl td { border-bottom: 1px solid #eee; padding: 0.36rem 0.55rem; }
.guide-tbl tr:hover td { background: #fafafa; }
.guide-wrap { overflow-x: auto; }
"
  # Same substitution pass app.R runs over PAGE_CSS, and for the same reason: the colours are
  # stated once, in R/brand.R, and every stylesheet takes them from there. R/brand.R is sourced
  # BEFORE this file (see app.R) so the constants exist; the check below turns a missed one
  # into an error here rather than a declaration the browser drops in silence.
  for (k in list(c("__BRAND_PURPLE__", BRAND_PURPLE), c("__BRAND_ORANGE__", BRAND_ORANGE),
                 c("__BRAND_WARM__",   brand_tint(BRAND_ORANGE, 0.94))))
    css <- gsub(k[[1]], k[[2]], css, fixed = TRUE)
  if (grepl("__BRAND_", css, fixed = TRUE))
    stop("GUIDE_CSS still carries a __BRAND_*__ placeholder after substitution.")
  css
})
