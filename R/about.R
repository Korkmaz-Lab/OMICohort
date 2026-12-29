# R/about.R -- the About tab: where the data came from and on whose terms, how to cite the
# tool, what licence it carries, and who made it. Added 2026-08-30 (step 110).
#
# It is a SEPARATE tab from the Guide, deliberately. The Guide explains how to read a result
# and changes when the analysis changes; this page records provenance and people and changes
# when the project's circumstances do. Merging them would tie two different clocks together.
#
# That line is what step 118 moved content ALONG. "How it was built" -- ARACNe, VIPER, Cox,
# pooling -- was on this page and is now the Guide's closing section, because it answers "how
# are these numbers produced", which is the Guide's clock, not this one's. What stayed is
# everything that is a CONDITION or an IDENTITY: the citation, the people, the licence and the
# sources' terms. The test asserts the section is on exactly one of the two pages, since the
# failure of a move is not a missing section but a duplicated one that then diverges.
#
# The same rule as R/guide.R applies and for the same reason: the figures are DERIVED. The
# cohort lists under each data source are read out of config/cohorts.tsv, so a cohort added
# to the registry appears in its source's attribution automatically -- an attribution list
# that has to be updated by hand is one that will eventually credit the wrong set.
#
# WHAT IS DELIBERATELY NOT DERIVED, AND MUST NOT BE INVENTED. Accession numbers beyond those
# the registry already carries, formal citations, contact addresses and people's names exist
# nowhere in this repository. A page that made them up would be worse than one that says
# nothing: it would be wrong in the one section a reader is most likely to act on. So each
# is either derived, or declared once in ABOUT_PEOPLE / ABOUT_CITATION below and rendered
# only when non-empty. The GEO series are the happy case -- their accession IS their cohort
# id in the registry, so the whole list is derivable and exact.


# ---- 1. where each cohort came from --------------------------------------------------

# Source families, resolved from the cohort id and the tissue. Prefix rules rather than a
# hand-kept table, so a new cohort lands in a family by construction; the test asserts the
# families PARTITION the registry, which is the invariant that matters -- no cohort may ship
# unattributed, and none may be attributed twice.
#
# The ovarian rule is the one that needs stating: those GSE/EMTAB/PMID series reached this
# project through the curatedOvarianData Bioconductor package rather than one at a time from
# GEO, so they are attributed to it. Every other GSE was taken as an individual series.
.about_family <- function(cohort, cancer_type) {
  if (grepl("^TCGA_", cohort))            return("TCGA")
  if (grepl("^CGGA_", cohort))            return("CGGA")
  if (identical(cohort, "METABRIC"))      return("METABRIC")
  if (identical(cohort, "SCANB"))         return("SCAN-B")
  if (identical(cancer_type, "ovarian"))  return("curatedOvarianData")
  "GEO series"
}

# Order is presentation, not data: the large programmatic sources first, the individually
# collected series last, because that is the order a reader needs them in.
ABOUT_FAMILY_ORDER <- c("TCGA", "METABRIC", "SCAN-B", "CGGA", "curatedOvarianData", "GEO series")

# What each source requires of anyone using it. AUTHORED, and CONSTRAINED.
#
# THE AUDIENCE IS THE VISITOR, and that is the rule these were rewritten against on
# 2026-09-01 (step 121). Everything on this page is read by a researcher who has opened the
# site, not by whoever maintains it. They cannot see this repository: a sentence naming
# `scripts/download_cohorts.sh` or `config/cohorts.tsv` tells them nothing and quietly says
# the page was not written for them. Nor do they need the REASONING behind a decision -- why
# GPL-3 was chosen belongs in this file and in SUMMARY.md, not in front of someone who wants
# to know what they may do with a hazard ratio. Each entry below should answer one question
# the visitor actually has: where did this cohort come from, and what do I owe the people who
# produced it. Provenance that only the maintainer can verify goes in a comment like this one.
#
# THE CONSTRAINT, added 2026-08-31 (step 120), because this block was wrong for weeks in the
# section a reader is most likely to act on. METABRIC's entry asserted controlled access, a
# data access committee and an approved copy -- while scripts/download_cohorts.sh fetched it
# with a bare unauthenticated curl. A terms string is not free prose: the half of it that
# describes HOW THE DATA WAS OBTAINED is a claim about this repository, and this repository
# holds the evidence. tests/test_about_derived.R section 7 now refuses any claim that a
# reader cannot obtain a source that scripts/ downloads without credentials. If a source has
# a genuinely restricted tier, say which tier and say that it is unused -- do not open the
# entry with the restriction, because the entry is read as being about the data served here.
# NOTE: these strings are rendered through .g_esc(), which escapes `&`. An HTML entity written
# here would reach the page as the literal text "&mdash;", so anything typographic in this list
# has to be a real character. Since step 133 the question is settled a third way: em dashes, en
# dashes and double hyphens are not used in anything a reader sees, in either half of this file,
# so use a colon, a comma or a new sentence. tests/test_about_derived.R checks the RENDERED page
# rather than this source, which catches the entity form and the literal form at once.
# THREE QUESTIONS, in this order, for every entry. Added 2026-09-04 (step 141). Until then
# only METABRIC's entry answered all three, and only because it had been wrong once and was
# rewritten under scrutiny in step 120; the other five said what a source was and who to cite
# and stopped there. A visitor deciding whether they can build on a cohort needs:
#
#   1. what it is,
#   2. HOW THEY CAN GET IT THEMSELVES -- not how this repository got it. Section 8 of
#      tests/test_about_derived.R exists because step 120's corrected text told visitors
#      which shell script fetched the file, which is true, maintainer-facing, and useless to
#      a researcher with a browser. "Anyone can download it from X without an account" is the
#      same fact told to the person actually reading,
#   3. WHAT THE LICENCE LETS THEM DO. This is the half that was missing everywhere. A page
#      that says "cite this" answers an obligation and leaves the permission unstated, and a
#      reader who wants to reuse a cohort then has to go and find out what we already knew.
#
# SAY IT POSITIVELY, always. Section 7 reads these strings for phrases asserting the reader
# cannot obtain a source, and section 7b reads the RENDERED PAGE for the same claim in prose.
# Both exist because this block once told every visitor that METABRIC needed a data access
# committee while a plain unauthenticated fetch was pulling it. A correction phrased as a
# denial contains the very words those guards look for, so state what is true rather than
# what is not: "anyone can download it" rather than "no approval is needed".
#
# ONLY WHAT IS VERIFIED. The Artistic-2.0 below is read off the installed package, the ODbL
# off the distributor's own statement, and the GDC open tier off NCI's published access
# policy. GEO is described by what its submitters ask for and NOT by a licence, because GEO
# does not put one on a series and inventing one here would be worse than saying less.
ABOUT_TERMS <- list(
  "TCGA" = paste(
    "The Cancer Genome Atlas, from the open tier of the NCI Genomic Data Commons. The data may",
    "be reused and passed on freely. If you publish a result from a TCGA cohort, acknowledge the",
    "TCGA Research Network and cite Weinstein et al., Nature Genetics 2013. The survival data are",
    "from the TCGA Pan-Cancer Clinical Data Resource (Liu et al., Cell 2018)."),
  "METABRIC" = paste(
    "The public release of the Molecular Taxonomy of Breast Cancer International Consortium,",
    "distributed by cBioPortal under the Open Database License (ODbL). You may reuse it if you",
    "credit the source and share any dataset you derive from it under the same licence. Cite",
    "Curtis et al., Nature 2012, Pereira et al., Nature Communications 2016 and Rueda et al.,",
    "Nature 2019, the source of the relapse-free survival used here."),
  "SCAN-B" = paste(
    "The Sweden Cancerome Analysis Network: Breast, a population-based Swedish cohort from the Gene",
    "Expression Omnibus (GEO). Cite Saal et al., Genome Medicine 2015 and Brueffer et al., JCO",
    "Precision Oncology 2018, with the accession GSE96058."),
  "CGGA" = paste(
    "The Chinese Glioma Genome Atlas, from the CGGA portal. CGGA released three batches, two",
    "sequenced and one on arrays; they are kept separate here and split by tumour type. Cite",
    "Zhao et al., Genomics, Proteomics & Bioinformatics 2021."),
  "curatedOvarianData" = paste(
    "Published ovarian cancer series, from the Bioconductor package curatedOvarianData",
    "(Artistic-2.0 licence). Each series keeps its own terms and citation, so cite the series you",
    "used as well as the package (Ganzfried et al., Database 2013)."),
  "GEO series" = paste(
    "Individual series from the Gene Expression Omnibus (GEO; Edgar et al., Nucleic Acids Research",
    "2002). Cite the accession of each series you used."))


# ---- 2. the people, the citation, the licence ----------------------------------------

# DECLARED, never derived -- there is nothing in this repository to derive them from, and a
# fabricated name on a published tool is a fault of a different kind from a stale number.
# The lab name is the exception and is not invented: it ships in the brand image already
# (www/logo.png reads "OMICohort / KORKMAZ LAB"; see scripts/make_logo.py).
#
# TO ADD PEOPLE: append to `members`, one entry per person, each a list(name=, role=) with
# an optional `link=`. Anything left empty simply does not render -- the page never shows a
# blank slot or a placeholder, because a visible placeholder on a live site is worse than an
# absent section.
#
# SPELLING IS AS SUPPLIED for the PEOPLE, and that is a rule and not an oversight. Whatever
# the names below carry, they carry it because that is how they were supplied, not because
# this file applied it or withheld it. It applies nothing either way. The rule is about direction,
# not about which characters end up on the page: a spelling arrives from the person it belongs
# to and is set exactly, and is never regularized, never transliterated and never guessed at,
# in the one section where inventing is worst. Changing one is a one-line edit here and the
# page follows.
#
# CORRECTED 2026-09-23 (step 206). This comment previously said these names were supplied in
# plain ASCII and that the file declined to add diacritics to them. The data twelve lines below
# had read Gözde Korkmaz and Arda Burak Karagöz from bea98af, the first commit in the
# repository, until step 212 changed the first of the two, and the ASCII forms had never
# appeared here at all. The rule was right and the
# description of the file was wrong, which is worse than it sounds: the note was read as
# evidence about the data during this step and produced a false report until the data itself
# was checked.
#
# CHANGED 2026-09-24 (step 212). The PI's given name now reads Gozde without the diaeresis,
# which is what the author wrote and confirmed on that date. This REVERSES the request of
# 2026-09-23 recorded directly above, and the reversal is the rule working rather than an
# exception to it: the spelling is the person's to set and it was set again. Note that the two
# names below now differ, Gozde without diacritics beside Karagöz with one. That is not an
# inconsistency to tidy up. Tidying it would be exactly the regularizing this rule forbids.
#
# The INSTITUTION is no longer in that category, and stopped being on 2026-08-30 (step 118).
# Its own wordmark now ships in this repository -- www/logo-renkli.png reads "KOC UNIVERSITESI"
# with the diacritics -- so "Koc University" here would have put text on the page contradicting
# the image beside it about the name of a real institution. This is DERIVED from the supplied
# mark, not a guess applied by pattern to every Turkish name on the page; the two personal
# names above have no such second source and are untouched.
ABOUT_PEOPLE <- list(
  lab         = "Korkmaz Lab",
  # THE LAB'S FORMAL NAME (step 249, the author's request on 2026-10-20). "Korkmaz Lab" is the
  # name on the wordmark and stays as `lab`, checked against scripts/make_logo.py; the formal
  # name is how the lab is written in the authors' affiliations (ABOUT_AFFILIATIONS[4]), and the
  # page prints both as "Functional Genomics Lab (Korkmaz Lab)". tests/test_about_derived.R
  # requires this to open one of ABOUT_AFFILIATIONS, so the two cannot name the lab differently.
  lab_formal  = "Functional Genomics Lab",
  # THE RESEARCH CENTRE, added 2026-09-03 at the user's request. Its own field rather than
  # being folded into `institution`, for the reason the mark below gives: each of the three
  # identities on this page has its own mark, and each is checked against its own mark. Fold
  # two names into one string and the check on the pair becomes a check on a sentence.
  #
  # WRITTEN OUT IN THE PROSE since step 249. Until then it was not, on the grounds that
  # www/kuttam-1.png prints the full name under the wordmark a few lines down; the author
  # reversed that on 2026-10-20, because the acronym alone tells a reader nothing and the mark
  # is an image. `center_name` is the full name; tests/test_about_derived.R requires it to
  # appear as "<center_name> (<center>)" in ABOUT_AFFILIATIONS and in the mark's `alt`.
  center      = "KUTTAM",
  center_name = "Koç University Research Center for Translational Medicine",
  institution = "Koç University",
  # Supplied by the user on 2026-08-30. NAMED vector: the name is the visible link text and
  # the value is the href, and tests/test_about_derived.R asserts the page renders exactly
  # these and no other -- an href on this page is the one thing a reader will act on without
  # checking, so a URL nobody declared must not be able to appear.
  links       = c(
    "Lab website"  = "https://research.ku.edu.tr/korkmazlab/functional-genomics-laboratory/",
    "Lab on GitHub" = "https://github.com/Korkmaz-Lab"),
  contact     = "",                # e.g. "someone@university.edu"
  # `affil` INDEXES ABOUT_AFFILIATIONS below, it does not repeat it. Each author carries a
  # DIFFERENT set: Karagöz 1, 2 and 4, Korkmaz 2, 3 and 4 (review decision G04, 2026-10-20;
  # until then 1 and 2, and 2 and 3). A string per member would put the two shared entries in
  # the file twice, which is how one of two copies gets corrected. The order within a member
  # follows the list's numbering.
  members     = list(
    # The order is the author's (step 377), and the same as in CITATION.cff.
    list(name = "Arda Burak Karagöz",             role = "Development & Analysis",
         affil = c(1L, 2L, 4L)),
    list(name = "Assist. Prof. Gozde Korkmaz", role = "Principal Investigator",
         affil = c(2L, 3L, 4L))
  )
)

# THE AUTHORS' AFFILIATIONS, in their numbered order. Added at step 226 as the three the
# manuscripts then carried; four since review decision G04 (2026-10-20, step 247), which added
# the Functional Genomics Lab as 4 and wrote the country as "Türkiye".
#
# Board item (y) opened at step 213 and sat open because it was a question rather than a
# defect: `about_affiliation()` described the LAB that built the software, the manuscripts
# describe where their AUTHORS work, and the two are not obliged to agree. The author settled
# it on 2026-10-06 in the manuscripts' favour. The reason it is the right call is not that one
# string was wrong: it is that a reader who finds this tool through the preprint and then
# cites it from `CITATION.cff` would have been handed a different affiliation by each, with
# nothing on either surface admitting the other exists.
#
# THE LAB LINE IS A DIFFERENT STATEMENT and survives beside the author list: "Built in the
# Functional Genomics Lab (Korkmaz Lab) at the Koç University Research Center for
# Translational Medicine (KUTTAM)" is about where the tool was made, not where each author
# works. It is the no-argument form below. Since step 249 the page ALSO lists each author's
# affiliations, numbered as here, so the page and CITATION.cff say the same thing.
#
# KUTTAM IS EXPANDED HERE and is not expanded on the page. Those are different surfaces with
# different readers: the page prints the mark with the full name under it twelve lines later,
# so expanding it in the prose would say it twice on one screen, while a citation record has
# no mark beside it and an unexpanded acronym in an affiliation field is not resolvable.
# "Research Center FOR Translational Medicine" is the institution's own name: its mark prints
# "KOÇ UNIVERSITY RESEARCH CENTER FOR TRANSLATIONAL MEDICINE" (www/kuttam-1.png), this file's
# `alt` text says the same, and tests/test_reader_text_spelling.R lists it as the proper name.
# It matters most here because of what this list feeds: CITATION.cff and the Zenodo creator
# records, which are permanent, machine-read, and the places a misnamed institution would be
# copied onward from.
#
# This file does not edit the manuscripts. Their front matter is maintained separately, by
# hand, and the review that set this list governs both; if the two ever disagree, the
# manuscripts are corrected there, not by a change here. No postal codes, by decision.
ABOUT_AFFILIATIONS <- c(
  "Graduate School of Health Sciences, Koç University, Istanbul, Türkiye",
  "Koç University Research Center for Translational Medicine (KUTTAM), Istanbul, Türkiye",
  "School of Medicine, Koç University, Istanbul, Türkiye",
  "Functional Genomics Lab, Koç University, School of Medicine, Istanbul, Türkiye")

# TWO QUESTIONS, ONE FUNCTION, because they are the same question asked of different subjects:
# where does this work come from. Called with no argument it answers for the ORGANISATION, lab
# inside centre inside university, which is the identity the About page introduces the tool
# with. Called with a member it answers for that AUTHOR, from ABOUT_AFFILIATIONS, which is what
# the manuscripts print beside their names and what a citation record has to agree with.
#
# ONE BUILDER FOR THE ORGANISATION LINE since step 249. Until then `.about_people()` rebuilt the
# sentence from the same fields on its own, two code paths that a test kept in agreement
# (recorded at step 226). Both now call .about_org(), the page with escaping and the lab name in
# bold. Section 4 of tests/test_release_files.R still asserts the page shows what this returns
# and the CFF carries each author's form.
about_affiliation <- function(m = NULL, p = ABOUT_PEOPLE, a = ABOUT_AFFILIATIONS) {
  if (!is.null(m)) {
    if (is.null(m$affil) || !length(m$affil))
      stop("ABOUT_PEOPLE member '", m$name, "' declares no affiliation. Every author on the ",
           "manuscripts carries at least one, and a creator record with an empty affiliation ",
           "field is published, not caught.")
    if (any(m$affil < 1L | m$affil > length(a)))
      stop("ABOUT_PEOPLE member '", m$name, "' indexes affiliation ",
           paste(setdiff(m$affil, seq_along(a)), collapse = ", "), " and ABOUT_AFFILIATIONS ",
           "declares ", length(a), ". An out-of-range index yields NA, which would reach ",
           "CITATION.cff as the literal text 'NA'.")
    return(paste(a[m$affil], collapse = "; "))
  }
  .about_org(p)
}

# "Functional Genomics Lab (Korkmaz Lab) at the Koç University Research Center for
# Translational Medicine (KUTTAM)". The institution is appended only when the centre's name
# does not already carry it, which here it does; "..., Koç University" after it would name the
# university twice in one line. Every field is required: a missing one is an error, never a
# shorter sentence that silently drops an organisation.
.about_org <- function(p, esc = function(x) x, lab_wrap = function(x) x) {
  need <- c("lab", "lab_formal", "center", "center_name", "institution")
  miss <- need[!vapply(need, function(k) !is.null(p[[k]]) && nzchar(p[[k]]), logical(1))]
  if (length(miss))
    stop("ABOUT_PEOPLE declares no ", paste(miss, collapse = ", "), "; the organisation line ",
         "names the lab, its formal name, the centre and the university")
  org <- sprintf("%s at the %s (%s)", lab_wrap(esc(sprintf("%s (%s)", p$lab_formal, p$lab))),
                 esc(p$center_name), esc(p$center))
  if (!grepl(p$institution, p$center_name, fixed = TRUE))
    org <- paste0(org, ", ", esc(p$institution))
  org
}

# The institutional marks, supplied by the user on 2026-08-30 and shown in the People section
# beside the lab and university they identify. UNLIKE the three brand images, these are not
# generated: scripts/make_logo.py builds www/logo.png, favicon.png and logo_full.png and the
# brand test can rebuild and re-check them, whereas these two arrived as files and there is
# nothing to regenerate them from. That is exactly why `file` is checked against the disk in
# tests/test_about_derived.R rather than trusted: a src pointing at a name that does not exist
# renders a broken-image icon and NOTHING ERRORS -- the same silence as the favicon that was
# served but never requested (steps 96-111). It is also why the filenames here were read off
# www/ instead of typed: the lab file is `korkmazlab.jpg`, and it was described in the message
# that supplied it as `korkmaz_lab.jpg`. Only one of those two spellings is on the disk.
#
# `height` is per-image on purpose. The three marks have very different aspect ratios: the lab
# mark is square, the university's is a wide lockup roughly 4.7:1, KUTTAM's is 1.75:1. A single
# shared height would render one of them at several times the visual weight of another.
#
# KUTTAM's 104 is the one value that was MEASURED rather than eyeballed, and it had to be. Its
# file is 350x200 but the artwork occupies only 55% of that height, the rest is white margin, so
# the obvious "about half the lab mark" reading of the number renders a mark half the size it
# looks like it should be: at 46 the artwork came out 25px tall against the university's 52 and
# the lab's 92, and the centre's name was unreadable. 104 puts its ink at 57px, between the
# other two, which is what the row was checked against on screen after the number changed.
#
# NOT SETTLED HERE: the Koc University mark is an institutional trademark, and universities
# normally publish rules for it (clear space, which colour variant, whether an external site
# may host it at all). Using it on a tool built in one of its own labs is the ordinary case,
# but that is a question for the institution and not one this file can answer.
#
# `role` IS NOT DECORATION. tests/test_about_derived.R checks that the institution's name in
# the prose and the institution's own mark agree on the spelling, and until step 134 it found
# that mark by looking for "University" in the alt text. Adding a third mark whose alt reads
# "KUTTAM, Koç University Research Center for Translational Medicine" would have matched that
# search twice, and the check is written to run only on a unique match: it would have gone
# SILENT, on the commit that added the logo, with nothing failing. So the marks now say what
# they are and the test selects on that, asserting exactly one of each declared role.
ABOUT_LOGOS <- list(
  list(file = "korkmazlab.jpg",  alt = "Korkmaz Lab", role = "lab",         height = 120L),
  list(file = "kuttam-1.png",
       alt = "KUTTAM, Koç University Research Center for Translational Medicine",
       role = "center", height = 104L),
  list(file = "logo-renkli.png", alt = "Koç Üniversitesi", role = "institution", height = 52L))

# People who helped but did not build it. DECLARED HERE FOR THE SAME REASON ABOUT_PEOPLE is,
# and the reason is stronger rather than weaker: an acknowledgement is prose, and prose is
# exactly where a real person's name gets typed in by hand, spelled from memory, and then
# never checked again. tests/test_about_derived.R section 3e holds the rendered sentence to
# this vector in BOTH directions, so a name on the page that is not here fails, and a name
# here that never reached the page fails too.
#
# SPELLING IS AS SUPPLIED, exactly as for the two members above, and for the same reason: a
# diacritic added or dropped by pattern is a guess about somebody's own name. If a name is
# given in ASCII it stays in ASCII.
#
# WHY THIS IS NOT A `members` ENTRY. ABOUT_PEOPLE$members is who built the tool, renders with
# a role, and is quoted as an author into CITATION.cff and the Zenodo creator records through
# about_affiliation(). Thanks are not authorship: putting a name in `members` would enter it
# into the deposit metadata as a creator, which is a claim nobody made. The two lists exist so
# that credit and authorship cannot be conflated by an edit to a sentence.
#
# EMPTY RENDERS NOTHING. Same rule as `contact` and as `citation$doi`: the block appears when
# there is something to say and is absent otherwise, rather than shipping a heading over an
# apology. Filling `names` in is the whole edit; the page and the test follow from it.
ABOUT_THANKS <- list(
  # Supplied by the user on 2026-09-08, in this order, with these diacritics and this title.
  # Rendered in the order given: it is the order it was given in, and reordering a list of
  # people is a decision nobody made.
  names = c("Dr. Alişan Kayabölen", "Asmar Aydamirli"),
  note  = "for their feedback and their contributions to this tool"
)

# The order the page's own <h3> sections appear in, DECLARED so that it can be asserted. The
# arrangement is a decision -- citation first, then the people, then the terms, with the two
# kinds of obligation under one heading (step 118, at the user's call) -- and a decision about
# ordering is invisible in a diff of the prose it orders. Without this, a later edit that moved
# People back under the licence would read as a formatting change.
ABOUT_SECTIONS <- c("How to cite", "People", "Licence and data terms")

# THE RELEASE VERSION, DECLARED ONCE (step 135). It was written out in five places before
# this: CITATION.cff, pkg/OMICohort/DESCRIPTION, the `docker run` line on the public README,
# and twice in the Dockerfile header. Nothing held them equal, so the first release after a
# text change would have shipped an image tagged one thing while the citation metadata said
# another, and the only way to find out is for somebody to pull the tag the README names and
# get a 404. Section 12 of tests/test_release_files.R now holds every one of them to this
# string.
#
# WHAT IT IS AND IS NOT. This is the version of the SOFTWARE and of the image built from it.
# It is deliberately NOT the version of the data deposit, which has its own line in
# scripts/make_zenodo_bundle.R and its own DOI: that is the whole point of depositing the two
# separately. A wording fix on the About page is a new image and is not a new dataset.
#
# BUMPING IT: patch for text, packaging and fixes that leave every number the app reports
# unchanged; minor when the app gains or loses a capability; and if a released estimate ever
# MOVES, that is not a version bump on its own, it is a BUILD_LOG entry saying which anchors
# moved and why, with the version following from that.
ABOUT_VERSION <- "0.2.0"

# No paper yet (confirmed 2026-08-30). While `doi` is empty the page renders the "not yet
# published" form; filling `doi` in switches it to a formal citation block and nothing else
# has to change.
ABOUT_CITATION <- list(doi = "", note = "")

# THE SOFTWARE DOI, minted 2026-09-04 from the v0.1.2 GitHub release by Zenodo's integration.
# Declared here for the same reason ABOUT_VERSION is: it is written into CITATION.cff and into
# the badge on .github/README.md, neither of which can read R, and section 12b of
# tests/test_release_files.R holds both to this string.
#
# THIS IS THE CONCEPT DOI, and the choice is deliberate. Zenodo mints two: a VERSION doi
# (10.5281/zenodo.22344780) that points at v0.1.2 forever, and this CONCEPT doi that always
# resolves to the newest version. The version doi is the more precise citation and it is the
# wrong one to write down here, because it would have to be edited by hand after every
# release, is unknowable until after the release exists so no test could derive it, and would
# therefore go stale silently the first time somebody forgot. A reader following a citation
# wants the current tool; a reader pinning an exact result can reach the version doi from this
# record in one click.
#
# NOT THE SAME FIELD AS ABOUT_CITATION$doi, and it must never be moved into it. That one means
# "a PAPER exists", the About page's whole "no paper yet" section is keyed on it, and
# tests/test_release_files.R section 3 makes it demand a preferred-citation block in the CFF.
# A software archive is not a paper. The user's decision on 2026-09-04 is that the About page
# names the paper doi when there is one and nothing before that, so this string is repository
# metadata and is deliberately NOT rendered on any page.
ABOUT_SOFTWARE_DOI <- "10.5281/zenodo.22344779"

# GPL-3, chosen 2026-08-30 for a specific reason rather than by habit: `metafor` is
# GPL (>= 2) and it is not an optional extra -- it IS the pooling engine, so every result
# this tool reports passes through it. Licensing the whole under GPL-3 removes the question
# of whether a GPL dependency that central makes the work derivative, at no cost in an
# academic setting where the tool is to be published and university-hosted. The prose and
# figures are CC BY 4.0, which is the norm for content and lets the guide be quoted.
#
# NOT a licence for the DATA, and the page says so: none of the sources above transferred
# any right to relicense their cohorts, and this tool cannot grant what it was not given.
ABOUT_LICENSE <- list(
  code = "GPL-3.0-or-later",
  docs = "CC BY 4.0")

# ---- 2b. the software the results pass through ----------------------------------------
# ADDED 2026-09-04 (step 144). Until this step the page credited every DATA source and no
# SOFTWARE source, which left uncredited the two things the tool exists for: ARACNe-AP built
# the networks, and VIPER turned them into the per-patient activity a transcription factor
# query is actually fitted on. A page that names the cohort a hazard ratio came from but not
# the method that produced the score has credited the material and not the instrument.
#
# THE SAME THREE QUESTIONS as ABOUT_TERMS, adapted: what it is, what it did HERE, and what you
# owe it. The middle one is what a credit list usually drops. "Uses VIPER" tells a reader
# nothing. "Turns a network and one patient's expression into the activity the Cox model is
# fitted on" tells them which of their own results depends on it.
#
# NOTHING HERE IS TYPED FROM MEMORY, and that is the whole constraint on this block. Every
# citation below is the string the package itself returns from citation(), read off the
# installed package; section 10 of tests/test_about_derived.R reads them again and fails if a
# declared one has drifted from what the package says. ARACNe-AP is the exception that shows
# why the rule is needed: it is not an R package, so there is nothing on this machine to check
# it against, and its citation is therefore declared in networks/SOURCE.txt beside the cluster
# logs and submission scripts that are the evidence those runs happened. The DOI rule in
# section 1 of that test accepts a DOI on this page from those two places and nowhere else.
#
# WHY FIVE AND NOT TWENTY. The criterion is the one the Reference data block already uses: a
# thing is listed because it asks to be cited in its own right AND because its output is in a
# number the visitor is looking at. Every package the pipeline ever loaded is not that list.
# The retrieval and annotation packages are named in the closing paragraph without a formal
# citation, because a reader does not cite the library that downloaded a file.
ABOUT_METHODS <- list(
  list(name = "ARACNe-AP", pkg = "",
       role = "inferred the target genes of each transcription factor from the tumours of each tissue.",
       cite = paste("Lachmann A, Giorgi FM, Lopez G, Califano A (2016). ARACNe-AP: gene",
                    "network reverse engineering through adaptive partitioning inference of",
                    "mutual information. Bioinformatics 32(14), 2233-2235.",
                    "doi:10.1093/bioinformatics/btw216")),
  list(name = "VIPER", pkg = "viper",
       role = paste("computed the activity score of each transcription factor in each patient. In breast,",
                    "its metaVIPER method (Ding et al., Nature Communications 2018) combines the two",
                    "networks."),
       cite = paste("Alvarez MJ, Shen Y, Giorgi FM, Lachmann A, Ding BB, Ye BH, Califano A",
                    "(2016). Functional characterization of somatic mutations in cancer using",
                    "network-based inference of protein activity. Nature Genetics 48(8),",
                    "838-847. doi:10.1038/ng.3593")),
  list(name = "DESeq2", pkg = "DESeq2",
       role = "stabilized the variance of the TCGA RNA sequencing counts.",
       cite = paste("Love MI, Huber W, Anders S (2014). Moderated estimation of fold change",
                    "and dispersion for RNA-seq data with DESeq2. Genome Biology 15, 550.",
                    "doi:10.1186/s13059-014-0550-8")),
  list(name = "survival", pkg = "survival",
       role = "fits the Cox model in each cohort and draws the survival curves.",
       cite = paste("Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the",
                    "Cox Model. Springer, New York.")),
  list(name = "metafor", pkg = "metafor",
       role = "combines the results of the cohorts and measures how much they disagree.",
       cite = paste("Viechtbauer W (2010). Conducting meta-analyses in R with the metafor",
                    "package. Journal of Statistical Software 36(3), 1-48.",
                    "doi:10.18637/jss.v036.i03")))

# The packages the SERVED APPLICATION loads, declared here and asserted in section 10 against
# scripts/docker_selfcheck.R, which is what the image build checks for before it will publish.
# Two lists of the running stack are two lists that will disagree; this one is the page's copy
# and the build's is authoritative, so the test compares rather than trusting either.
#
# `viper` is deliberately absent and its absence is a fact about the tool, not an omission
# here: VIPER activity is precomputed into the served matrices, so the running application
# never loads it. It is credited above because its output is what a query is fitted on, which
# is the criterion, not whether the package is installed at the time you look.
#
# VERSIONS AND LICENCES ARE READ AT RENDER TIME from the packages actually installed, so the
# page describes the instance a visitor is looking at rather than the machine it was written
# on. That is also why nothing is typed here but the names.
ABOUT_RUNTIME_PKGS <- c("shiny", "DT", "shinythemes", "rhdf5", "RSQLite", "DBI",
                        "data.table", "metafor", "survival", "ragg")



# ---- 3. the page ----------------------------------------------------------------------
# Uses the Guide's classes throughout rather than declaring its own: two stylesheets for two
# pages of the same document is how they start to look like different sites.

about_facts <- function(registry = COHORTS) {
  fam <- vapply(seq_len(nrow(registry)), function(i)
    .about_family(registry$cohort[[i]], registry$cancer_type[[i]]), character(1))
  by <- split(registry$cohort, factor(fam, levels = ABOUT_FAMILY_ORDER))
  by <- by[vapply(by, length, integer(1)) > 0L]
  list(n_cohorts = nrow(registry), n_types = length(unique(registry$cancer_type)),
       families = lapply(by, sort))
}

.about_sources <- function(f) {
  blocks <- vapply(names(f$families), function(nm) {
    co <- f$families[[nm]]
    paste0('<h5 class="guide-h4">', .g_esc(nm), ' <span class="guide-fine">(',
           .g_int(length(co)), if (length(co) == 1L) ' cohort)' else ' cohorts)', '</span></h5>',
           '<p>', .g_esc(ABOUT_TERMS[[nm]]), '</p>',
           '<p class="guide-fine">', paste(paste0("<code>", .g_esc(co), "</code>"),
                                           collapse = " "), '</p>')
  }, character(1))
  paste(blocks, collapse = "")
}

.about_people <- function(p) {
  if (!length(p$members) && !nzchar(p$contact) && !length(p$links))
    return(paste0('<p>Built in the <b>', .g_esc(p$lab), '</b>. ',
                  'Contributors, affiliations and a contact address are not listed here yet: ',
                  'they are declared in <code>R/about.R</code> and this section fills ',
                  'itself in from that one place.</p>'))
  # Each name carries its affiliations as superscript numbers, front-matter style, and the
  # numbered list follows (step 249). Same numbering as ABOUT_AFFILIATIONS and so as the order
  # CITATION.cff gives them in. about_affiliation(m) is called for its checks: an author with
  # no affiliation, or an index past the list, stops here rather than rendering "NA".
  # The list is NOT <li>: tests/test_about_derived.R counts <li> in this section to prove that
  # every person shown is declared, and four affiliation items would read as four people.
  used <- sort(unique(unlist(lapply(p$members, function(m) { about_affiliation(m, p = p); m$affil }))))
  mem <- if (length(p$members))
    paste0('<ul class="guide-list">', paste(vapply(p$members, function(m)
      paste0('<li><b>', .g_esc(m$name), '</b><sup>', paste(m$affil, collapse = ","), '</sup>',
             if (!is.null(m$role) && nzchar(m$role)) paste0('<b>, </b>', .g_esc(m$role)) else '',
             '</li>'), character(1)), collapse = ""), '</ul>',
           '<p class="guide-fine">', paste(sprintf('<sup>%d</sup> %s', used,
                                                   .g_esc(ABOUT_AFFILIATIONS[used])),
                                           collapse = '<br>'), '</p>') else ""
  lnk <- if (length(p$links))
    paste0('<p>', paste(vapply(seq_along(p$links), function(i)
      paste0('<a href="', .g_esc(p$links[[i]]), '">', .g_esc(names(p$links)[[i]]), '</a>'),
      character(1)), collapse = " &middot; "), '</p>') else ""
  con <- if (nzchar(p$contact))
    paste0('<p>Contact: <code>', .g_esc(p$contact), '</code></p>') else ""
  # Lab, then centre, then (when the centre's name does not carry it) university: the order of
  # the marks below. Built by .about_org(), the same function about_affiliation() returns.
  paste0('<p>Built in the ', .about_org(p, esc = .g_esc, lab_wrap = function(x) paste0('<b>', x, '</b>')),
         '.</p>', mem, lnk, con)
}

# The marks, rendered from ABOUT_LOGOS and from nothing else. Deliberately NOT wrapped in
# links: the href set on this page is asserted to be exactly ABOUT_PEOPLE$links, and quietly
# turning an image into a second route to a URL would make that assertion weaker while still
# passing it. A mark identifies; a link is a claim about where to go, and those are declared
# in one place.
.about_logos <- function(logos = ABOUT_LOGOS) {
  if (!length(logos)) return("")
  paste0('<div class="guide-marks">',
         paste(vapply(logos, function(g)
           sprintf('<img src="%s" class="guide-mark" alt="%s" style="height:%dpx">',
                   .g_esc(g$file), .g_esc(g$alt), as.integer(g$height)), character(1)),
           collapse = ""),
         '</div>')
}

# Thanks, rendered from ABOUT_THANKS and from nothing else, and only when there is a name in
# it. It sits INSIDE the People section, after the marks, as an <h4> rather than an <h3>: the
# page's <h3> set is declared in ABOUT_SECTIONS and asserted in order, so a fourth top-level
# heading is a change to the page's structure and would have to be declared as one. This is
# not that. Acknowledgement belongs with the people, which is where a reader looks for it.
#
# A SENTENCE, NOT A LIST, and that is load-bearing rather than a style choice. The People
# section's <li> count is held to length(ABOUT_PEOPLE$members) by the test, precisely so that
# a name cannot be added to that list except through the declaration. Rendering thanks as
# further list items would either break that check or force it to be loosened, and loosening
# it is how the guard stops guarding. Each name is still wrapped in <b>, so the test can count
# names in this paragraph without parsing English.
.about_thanks <- function(thanks = ABOUT_THANKS) {
  nm <- thanks$names[nzchar(thanks$names)]
  if (!length(nm)) return("")
  b <- vapply(nm, function(x) paste0('<b>', .g_esc(x), '</b>'), character(1))
  # Serial "and" without an Oxford comma, built rather than written, so the sentence stays
  # correct at one, two or five names instead of only at the count it was drafted for.
  joined <- if (length(b) == 1L) b else
    paste(paste(b[-length(b)], collapse = ", "), "and", b[[length(b)]])
  paste0('<h4 class="guide-h3">Acknowledgements</h4>',
         '<p>Thanks to ', joined, ' ', .g_esc(thanks$note), '.</p>')
}

# A package's License field is written for a machine: "MIT + file LICENSE" means MIT, and the
# trailing clause is packaging, not a second licence. Stripped so the page reads as a licence
# name rather than as a DESCRIPTION field printed at a visitor.
.about_lic_short <- function(x) trimws(gsub("[|+] *file LICEN[CS]E", "", as.character(x)))

# FAILS LOUD if a declared runtime package is missing rather than rendering the name alone.
# The alternative is a page that quietly drops a licence, and a licence that silently vanishes
# from a credits list is the exact failure this whole section exists to prevent. It cannot fire
# in a published image: scripts/docker_selfcheck.R refuses to finish the build without all nine.
.about_software <- function(methods = ABOUT_METHODS, runtime = ABOUT_RUNTIME_PKGS) {
  items <- vapply(methods, function(m)
    paste0('<li><b>', .g_esc(m$name), '</b> ', .g_esc(m$role),
           ' <span class="guide-fine">Cite: ', .g_esc(m$cite), '</span></li>'), character(1))
  rt <- vapply(runtime, function(pk) {
    d <- utils::packageDescription(pk)
    if (!is.list(d) || is.null(d$License))
      stop("the About page declares the package ", pk, " as part of the running application, ",
           "but it is not installed here, so its licence cannot be read. The page must not ",
           "guess a licence.")
    paste0('<li><code>', .g_esc(pk), '</code> ', .g_esc(as.character(d$Version)),
           ', ', .g_esc(.about_lic_short(d$License)), '</li>')
  }, character(1))
  paste0(
    .fold('Software and methods',
      '<p>These five produce the numbers you see. Cite the ones behind the results you publish.</p>',
      '<ul class="guide-list">', paste(items, collapse = ""), '</ul>',
      '<p>The app itself runs on <b>R</b> with these packages:</p>',
      '<ul class="guide-list guide-fine">', paste(rt, collapse = ""), '</ul>',
      '<p class="guide-fine">The data were downloaded and prepared mainly with ',
      '<code>TCGAbiolinks</code> (Colaprico <i>et al.</i>, Nucleic Acids Research 2016), ',
      '<code>GEOquery</code> and the Bioconductor annotation packages.</p>'))
}

about_html <- function(f, people = ABOUT_PEOPLE, citation = ABOUT_CITATION,
                       license = ABOUT_LICENSE, logos = ABOUT_LOGOS,
                       thanks = ABOUT_THANKS) {
  cite <- if (nzchar(citation$doi))
    paste0('<p>If you use OMICohort in your work, please cite <code>', .g_esc(citation$doi),
           '</code>, and the cohorts you used.</p>')
  else
    paste0('<p><b>There is no paper yet.</b> For now, please cite OMICohort by name, with the ',
           'lab and the year you used it. Please also cite the cohorts you used; they are listed ',
           'at the end of this page.</p>')

  paste0(
'<div class="guide">',
'<h2 class="guide-h1">About OMICohort</h2>',
'<p class="guide-lead">OMICohort shows how genes relate to patient survival in <b>',
.g_int(f$n_cohorts), ' public cohorts</b> from <b>', .g_int(f$n_types),
' cancer types</b>. The ', .tab_link("Guide", "Guide tab"), ' explains how to use it and how the ',
'numbers are produced.</p>',

'<h3 class="guide-h2">How to cite</h3>', cite,

'<h3 class="guide-h2">People</h3>',
.about_people(people),
.about_logos(logos),
.about_thanks(thanks),

'<h3 class="guide-h2">Licence and data terms</h3>',
'<p><b>OMICohort is for research.</b> Nothing here is a diagnosis, a prognosis for a patient or a ',
'basis for a clinical decision. The results are associations in groups of patients from ',
'observational studies.</p>',
'<ul class="guide-list">',
'<li><b>Code:</b> ', .g_esc(license$code), '. You may use, change and share it, also commercially, ',
'if you share it under the same licence.</li>',
'<li><b>Text and figures of these pages:</b> ', .g_esc(license$docs), '. You may reuse them with ',
'credit.</li>',
'<li><b>Data:</b> the cohorts were produced by other groups, who set their own terms. The licences ',
'above do not cover them.</li>',
'</ul>',
'<p>All cohorts are public and de-identified. OMICohort shows <b>summary statistics only</b>; no ',
'patient records are shown or can be downloaded.</p>',

.fold('The cohorts and their terms',
  .about_sources(f),
  '<p>The normal tissue in the tumour vs normal panel comes from the same patients and the same ',
  'studies as the tumours, under the same terms.</p>',
  '<p>The groups used for stratification were taken from published sources. PAM50 subtypes: Berger ',
  '<i>et al.</i>, Cancer Cell 2018 for TCGA, the GEO record for SCAN-B and the cBioPortal record for ',
  'METABRIC. IDH status: Ceccarelli <i>et al.</i>, Cell 2016 for TCGA, Zhao <i>et al.</i> 2021 for ',
  'CGGA, Erdem-Eraslan <i>et al.</i>, Journal of Clinical Oncology 2013 for GSE43107 and Gao ',
  '<i>et al.</i>, European Journal of Cancer 2018 for GSE107850.</p>'),

.fold('Other data',
  '<p>These are not survival cohorts of the app. Please cite them if you use what they show.</p>',
  '<ul class="guide-list">',
  '<li><b>', .g_esc(DEPMAP_RELEASE), '</b>: the source of the <i>common essential</i> note beside a ',
  'gene. Released under ', .g_esc(DEPMAP_LICENCE), '. Cite: ', .g_esc(DEPMAP_CITATION), '</li>',
  '<li><b>TCGA RPPA, Broad GDAC Firehose run stddata__2016_01_28</b>: the protein measurements of ',
  'the Protein (RPPA) tab. Cite: Broad Institute TCGA Genome Data ',
  'Analysis Center (2016). Analysis-ready standardized TCGA data from Broad GDAC Firehose ',
  'stddata__2016_01_28. Broad Institute of MIT and Harvard. doi:10.7908/C11G0KM9</li>',
  '<li><b>CPTAC breast cancer proteomics</b>: the source of the two CPTAC notes beside a gene. ',
  'Cite: Krug K <i>et al.</i> (2020). Proteogenomic landscape of breast cancer tumorigenesis and ',
  'targeted therapy. Cell 183(5), 1436-1456. doi:10.1016/j.cell.2020.10.036, and Li Y <i>et al.</i> ',
  '(2023). Proteogenomic data and resources for pan-cancer analysis. Cancer Cell 41(8), 1397-1406. ',
  'doi:10.1016/j.ccell.2023.06.009</li>',
  '<li><b>Human Transcription Factors</b>: the list of transcription factors for which networks ',
  'were built. Cite: Lambert <i>et al.</i>, Cell 2018.</li>',
  '</ul>'),

.about_software(),

'</div>')
}
