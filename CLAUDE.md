# Project context

Course materials for NRES 746 (UNR), a graduate course in custom
statistical modeling for ecology and environmental science, in the
middle of a ground-up redesign. Students learn to specify and fit
**custom models** to observational data: probability, likelihood,
Bayesian and ML inference, numerical algorithms, R/Stan, hierarchical
models, and models for non-independent data (GAMs, time series,
spatial).

- **Students:** Calc II is usually the ceiling, plus one intro stats
  course. Materials must be graduate-level and push them, but can't
  presuppose more math than that.
- **Textbook:** Bolker, *Ecological Models and Data in R* (free draft,
  `C:\Users\kshoemaker\Box\NRES 746\bolker_book\emdbook.pdf`; moved
  out of the repo Dec. 13, 2026, so it is no longer served from the
  site, though it remains in the git history). Other readings are in
  `pdf/` (untracked).
- **Schedule:** 15 weeks. Monday and Wednesday 50-min lectures, Tuesday
  2h45m lab. A topic often spans Monday and Wednesday, with the lab in
  between. The schedule of record is `CourseSchedule.csv`.
- **Branch:** work happens on `gh-pages`.
- **R:** `Rscript` isn't on the bash PATH; use
  `"/c/Program Files/R/R-4.5.1/bin/Rscript.exe"`. Pandoc is 3.14 (the
  instructor upgraded it from 1.17 on Dec. 7, 2026). Pages rendered
  before then used 1.17, so a first re-render gives a large HTML diff;
  check tables, footnotes, and header anchors after one.

**Idea bank** (check it when building WODs and labs):
https://docs.google.com/document/d/1ZF8rx3dUwppj6ZV4sJ4vJ53XgG-0V9BNKyDwp-7W4D4/edit

**Bolker PDF:** PDF page = printed page + 8. Check the printed number
on the returned page. When pulling a bestiary formula, check it
against the wider literature if it looks surprising; Bolker's
parameterizations sometimes differ from the common version (his
Holling type IV has $x^2$ in the numerator; the Andrews/Monod-Haldane
version most sources use has $x$). Use his version (it's the reading)
but flag the difference to students.

**About me:** R is home base (some Python, Java, Delphi, Fortran).
Background in ecology and conservation biology; picking up more math
and stats theory as I go.

# Writing style

Applies to all student-facing prose (web pages, handouts, keys,
discussion prompts). Students know AI helped make the materials,
but writing that signals it makes them take exercises less seriously.

- **No em-dashes in text you write**, and no `--` in knitted `.Rmd`
  files (pandoc turns it into a dash). Use a comma, period, or
  parentheses. Dashes the instructor adds by hand stay; don't flag or
  "fix" them.
- **Avoid AI tics:** "it's not just X, it's Y"; rule-of-three lists;
  throat-clearing ("It's worth noting that", "Furthermore"); hedging
  ("arguably", "in many ways"); intensifiers ("exactly", "precisely",
  "genuinely") unless they do real work.
- **Banned phrases:** "pin down" (say "how uncertain," "rule out");
  callbacks framed as "X is [earlier material] applied to Y" (say what
  X does). Plain references ("Monday's pika data") are fine in
  handouts, not on web pages. Also "reveal" ("WOD reveal").
- **Plain headers:** say what the section is ("WOD: bias-variance
  tradeoff", "Big picture"), not a teaser or a cute label. In
  student-facing pages, label in-class prompts "Question:" or
  "Discussion:", not "Pause" (instructor notes and scripts keep `[PAUSE]`).
- **Vary the phrasing.** Don't reuse a sentence frame or label section
  after section (e.g. a "Sticking point:" label on every section); avoid
  catchy antitheses ("penalizes how *many*; these penalize how *big*").
- **Web pages** have extra rules (public audience, no day references):
  see "Weekly web page".
- **Concise:** if a shorter phrasing says the same thing, use it.
- **No specific forward references** ("this comes up in Lab 7"), since
  schedules shift; say "later in the semester" unless you're editing
  that material now.

More AI tics to avoid (instructor, Dec. 13, 2026; same list in the
NRES 470 and NRES 701A CLAUDE.md files):

- **Stop when the content stops.** No closing line that restates the
  paragraph or sounds like a motto.
- **People are the subject, not concepts.** "We fit the model", not
  "the likelihood tells us" or "the prior connects".
- **Don't announce what's coming:** no "This tells you two things:",
  "The answer is to...", "Here's the key:". Give the content.
- **No pointer sentences.** These are short sentences that only promise
  an explanation is coming: "The dot colors show why." "Here's the
  catch." "The figure tells the story." "That's where the prior comes in."
  Delete the sentence and start with the explanation itself. If a
  figure or widget carries the point, tell the reader what to look at
  and what they will see: "The red dots sit low at both ends: those counts are unlikely under that mean." Two checks: the sentence can be deleted
  with nothing lost, or it ends on a bare "why", "how" or "what
  happens".
- **Links to other topics are where the AI sound piles up.** Say
  concretely what the link is, once, or leave it out. Avoid connective
  metaphors: bridge, lens, toolkit, map, language, "builds on".
- **Bold sparingly:** a term where it's defined, not a lead-in phrase
  on every bullet.
- **Read it aloud.** If the instructor wouldn't say it that way in
  class, rewrite it. Plain compound sentences are fine; strings of
  short punchy sentences aren't.

# R style

- Base R by default; tidyverse only when it's clearly simpler for the
  task (`dplyr`/`tidyr` for wrangling and `ggplot2` are fine).
- Comment sparingly; equations over prose. No stacked comment lines,
  except right below a subheading or right above a function definition.
- Subheadings: `# Label ---------------------------------` on one line.
  Use them sparingly, for jumping around in RStudio.
- **"Clean up" a `LECTUREn.Rmd`** means: name every chunk
  descriptively; suppress messages/warnings globally; modernize (`<-`,
  `TRUE`/`FALSE`, `seq_len()`/`seq_along()` in loop headers, snake_case,
  no names that shadow base R like `df`); vectorize unless a loop is
  the point being taught. Not a request to convert to tidyverse.

# Student-facing handouts (WODs, labs)

- **Output:** YAML lists both `pdf_document` and `word_document`, one
  commented out. WODs and labs default to PDF; other student documents
  default to Word.
- **Portable formatting:** no raw LaTeX (`\newpage`, `\vspace`, etc.)
  in handouts; underscore blanks for short answers; natural pagination.
- **Lines vs. space:** ruled lines (`blank_lines()`, see
  `labs/Lab1_Act1.Rmd`) for written answers; plain space
  (`blank_space()`) for math and derivations. Be generous with math
  space; a WOD or Act may run to several pages. Never shrink answer
  space to save pages.
- **Fill-in tables:** use `blank_table()` (see `labs/Lab1_Act2.Rmd`,
  `labs/Lab2_Act3.Rmd`), never a markdown table (rows can't be padded
  portably). `""` for student blanks; plotmath only for single symbols
  in headers, formulas go in the prose above. `kable()` is fine for
  display-only tables.
- **Figures:** `echo = FALSE`; blank axes/grids where students sketch;
  `set.seed()` before any randomness.
- **Data files:** CSV in `data/`; give the URL
  `https://kevintshoemaker.github.io/NRES-746/data/<file>.csv` and a
  `read.csv()` chunk (URL on its own line). Paste-in vectors as a
  fallback for small data. Push to `gh-pages` and check the URL loads
  before the handout goes out (see `labs/Lab6_Act2.Rmd`).

## Laptops and AI

- **Pen and paper by default.** Math weeks are laptop-free; figures and
  tables are pre-rendered. Using `rbinom()`, `dpois()`, `qnorm()` etc.
  is not a reason to open laptops (print the figure or table instead).
- **Coding weeks: closed -> closed -> open -> closed** within an Act.
  Individual work and the group check-in happen on paper, with the
  algorithm finalized; then a bold **"Laptops open now"** banner
  (`?help` and web search allowed); the closing discussion is back on
  paper. See `labs/Lab2_Act1.Rmd`. A WOD can use the same banner for a
  hands-on R section (see `wod/WOD_Week5_Lecture2_WritingTheLikelihood.Rmd`,
  Part 5).
- **Pseudocode = plain English steps**, never an R skeleton with
  blanks. If the task is translating a known formula into R, call it
  "write the R code." A programming WOD without laptops uses
  pseudocode or a fill-in R skeleton, not runnable chunks.
- **AI labels** (see `labs/Lab5_Act2.Rmd`). Every coding question gets
  one, in italics after the number (`**2a.** *(Recommended: no AI.)*`):
  - *Recommended: no AI*: the week's core skill (writing a likelihood,
    calling `optim()`); `?help`, web, and classmates are fine.
  - *AI optional/encouraged*: results matter, the code isn't the point
    (plot formatting, loops over a grid).

  Labs: after each coding question, `AI use (circle one): no AI / AI
  helped (e.g., debugging) / AI wrote the code`, and no closing AI-use
  reflection question (dropped Nov. 3, 2026). WODs (from Nov. 17, 2026):
  labels only, no circle lines; one closing AI-use reflection question
  instead (where AI helped and what you had to fix; or, if none, what
  was hardest), announced in the intro ("The last question asks how you
  used AI"). Explain the labels at the start of the laptop section.
  Don't add "using AI never costs points." Keys treat a
  label/disclosure mismatch as a conversation, not a penalty.
- **Students submit outputs, not code:** filled-in values,
  interpretation, and named figures/tables. Prefer outputs that show
  the student's own choices (e.g. their hand-guessed curve next to the
  fit). Final projects are the exception.
- **Open issue: when to include code in lab answers** (flagged Nov. 14,
  2026, while grading Lab 7 Act 2). The handout didn't say clearly when
  students should write code into their answers, and 2b ("write your
  sampler") had no room for the sampler code, yet its key shows the
  full Metropolis function as the expected answer. Handout, key, and
  answer space disagreed. Interim protocol (approved by the instructor
  Nov. 14): every coding question states whether code is expected on
  the page (and which part, e.g. "the core function, not the plotting
  code"), the answer space fits it, and the key's expected answer
  matches the handout's request (no code in the key where the handout
  asks only for outputs). Keep handwritten code short (a line or a few
  lines). If seeing a student's full code matters, ask for it as an R
  script submitted on Canvas, not written on the handout.

# Lecture periods

Each 50-min lecture has three beats.

1. **WOD (~5-10 min).** Short, ungraded, self-contained. Alone, then
   compare with a neighbor. Rotate types (derivation, probability
   puzzle, R/pseudocode, algorithm trace, notation drill). Format: see
   `wod/WOD_Week1_Lecture1_Diagnostic.Rmd` (self-rating tables only for
   diagnostic/review WODs).
2. **Lecture (~30-35 min).** Open with 2-3 min of big picture (which
   workflow box, what new question we can answer, link to last lecture
   and this week's lab), and return to it at the end. Each sub-topic:
   key idea, minimal formal development, one ecological example, the
   one likely sticking point. Intuition first, notation second.
3. **Discussion (remaining time).** Open-ended prompts that make
   students compare or defend interpretations. Put the numbers the
   question turns on into the prompt. Where it should land goes in the
   instructor notes, not on the page.

Build all three together (with timing) unless told otherwise. The
lecture and discussion live on the week's web page; see "Weekly
materials".

**Calibration: lectures cover about half of what's planned.** Weeks
7-8 each covered 3-4 of 7-8 planned sections; Week 10 Wednesday
dropped its whole planned topic (Bayesian comparison) for an unplanned
sidebar (causal DAGs); Week 11 Wednesday got through the WOD and the
random intercept, 2 of 4 planned sections, though Week 11 Monday
(standard statistics, 4 sections plus discussion) was covered in full.
Week 12 Monday covered the opening recap, AR(1), and why-harder, 2 of 4
sections (random slopes and packages moved to the lab period, Bayesian
hierarchical models to the next week); the ~60-min lab-period lecture
then finished the rest (random slopes, packages, discussion). Week 13
Monday covered all 6 sections (brms briefly) but not the discussion;
Week 13 Wednesday covered the thermal intro, basis functions, the
penalty, and `gam()`, with only a few minutes on GPs and no discussion.
Week 14 Monday covered 5 of 6 sections (problem, variogram, GP by
`optim()`, mesh, packages), not the GAM alternative or the discussion;
the Tuesday lab-period lecture then covered a GP recap, the GAM
alternative, and the whole six-section demo (no discussion).
Week 15 Monday covered the three-model comparison and sections 1-3
(through `RTMB`), 3 of 5 sections; states/forecasts, what goes wrong,
the summary table, and the discussion were left, with sections 4-5
planned as a quick opening to Tuesday's demo.
Plan **3-4 sub-topics**
(counting the big-picture opening) with one example carried through;
about one algorithm plus its example per ~15 min. Put extras in a
marked "Bonus" section. A derivation eats its whole slot, so put
the worked numeric example first. Leave slack, and check whether this
week's lab uses anything lecture hasn't covered yet. Update this
paragraph when the instructor reports how a lecture went.

**WODs run about double their planned time** (5 planned = 10 real).

- About 2/3 short in-class WODs (one or two parts; cut parts rather
  than space), 1/3 take-home. Skipping the WOD is fine when the lecture
  needs the time.
- Anything involved or with real coding is a **take-home**, preferably
  Wednesday (due Monday). Take-homes use the AI labels and no
  neighbor/group comparison. Budget ~5-10 min of the next lecture to
  go over it.

**Later in the course:** occasional paper-discussion Wednesdays (pick a
paper tied to the week's methods; reading guide; questions like "what
are the deterministic function and error distribution?" and "is the
model corroborated or just fit?"; give it a week ahead), and full
end-to-end analysis workflows (messy data to publication figures),
which double as final-project models.

**Naming.** `wod/WOD_Week<N>_Lecture<M>_<Topic>.Rmd`, with header
`**NRES 746, Week <N>, Lecture <M>: <Title>**`. `Lecture1`/`Lecture2`
= Monday/Wednesday slot. If the schedule shifts, rename the file and
its header together.

# Weekly materials

Adopted Oct. 27, 2026 (Week 10). The instructor teaches from a single
web page per week, walking through it in lectures and in the lab's
lecture portion. An ordinary week has:

1. **WOD handout(s) with keys** (see "Lecture periods", "Answer keys").
2. **One web page** for the week (below). Replaces the old PDF NOTES
   as the main lecture resource.
3. **One R script** with the page's code (below).
4. **Lab handout(s) with keys** (see "Labs", "Answer keys").
5. **One short bulleted instructor guide** for the week, covering
   Monday, Tuesday's lab lecture, and Wednesday (below).

**Mine old material first:** legacy root-level `LECTUREn.Rmd` /
`LABn.Rmd` examples were tested in class. Also check the Bolker
section, the idea bank, and this week's WOD/lab so the page calls back
to them rather than repeating or contradicting them. Worked examples
must use different numbers/functions from the lab's graded questions.

## Weekly web page

Root-level `Week<N>_<Topic>.Rmd` (model:
`Week10_ModelComparison.Rmd`), public on the course site.

- **YAML:** `html_document`, `theme: flatly` (the homepage's theme, not
  the legacy `cerulean`), `toc: yes`, `toc_float: yes`, `toc_depth: 3`,
  and `includes: after_body: [footer.html, footer_license.html]` (the
  AI-use footer, weekly pages only, added Nov. 9, then the license
  notice, Dec. 13; a page's own `includes` replaces the site-wide one
  in `_site.yml`, which gives every other page `footer_license.html`,
  so weekly pages must list both), with a `[How this page was made](#ai-use)`
  line just above the companion-script link.
  Render with `rmarkdown::render_site("Week<N>_<Topic>.Rmd")` so it gets
  the site navbar.
- **Navbar:** add the page to the Lectures menu in `_site.yml`, then
  re-render `index.Rmd` too (each page's navbar is baked in at render
  time; other pages pick up the link only when re-rendered).
- **Structure:** a link to the companion script and the relevant Bolker
  section at the top (no other readings; the instructor assigns those
  on Canvas);
  one H1 per class meeting, titled by topic (no day names), each opening
  with a 2-3 sentence summary; numbered H2 sections inside; "Bonus" for
  extras. The lab's lecture portion gets its own H1; lab Act answers and
  anything the Acts ask students to work out stay off the page.
- **Public audience:** no references to particular lectures or days of
  the week ("Monday's creepers", "today's WOD", "in Wednesday's
  lecture"); link the relevant section instead, with explicit `{#id}`
  anchors on referenced headers. Week references are fine, since the
  pages are named by week ("this week", "last week", "the Week 12
  page", corrected by the instructor Nov. 12). Explain course
  jargon on first use (e.g. what a WOD is).
- **Footnotes** (Nov. 15): use them liberally so the main text stays a
  coherent line the instructor can lecture from. Asides, caveats,
  citations, package details, historical notes, and fine-print nuances
  go in pandoc inline footnotes (`^[...]`), written rigorously enough
  to stand on their own; the main text keeps only what the argument
  needs. Model: the Week 13 page (`#what-hierarchical`, `#brms`, `#gam`).
- **Citations** (Nov. 23): link each journal article or book to its DOI
  (`https://doi.org/...`) or journal page, never a PDF. Check every DOI
  against Crossref (`api.crossref.org/works/<doi>`) before adding it.
- **Prompts:** `> **Question:**` blockquotes and a `## Discussion`
  section, with no answers on the page (answers go in the instructor
  notes). No timings or instructor-only text; there is no instructor
  version of the page. **Hidden *Land:* notes** (from Week 14, Nov. 18):
  right under each question, a ```` ```{asis, echo=FALSE} ```` chunk
  holding its *Land:* line, so the instructor sees it in the `.Rmd`;
  it never reaches the HTML (never use `<!-- -->` comments, which do
  end up in the public HTML source). The guide keeps its own copy; the
  instructor asks to sync the guide before each lecture, so when
  revising a page question, update its hidden note and flag the guide.
- **Code:** demo code in visible chunks; figure helpers and
  figure-only code in `echo = FALSE` chunks. Numbers in the prose come
  from inline R.
- **Tables** (Dec. 10): no hand-written pipe tables in any `.Rmd`
  (web pages, handouts, keys, reference notes; the instructor finds
  them hard to read and edit). Write the table as a
  `tibble::tribble()` in an `echo=FALSE` chunk piped to `md_table()`
  (`rcode/md_table.R`, sourced in the setup chunk with a path relative
  to the file: `rcode/`, `../rcode/`, `../../rcode/`). It emits a pipe
  table, so math, code spans, and links in cells still go through
  pandoc. Cells with a backslash are raw strings (`r"($\sigma_e$)"`).
  Short tables go one row per line with aligned columns; long ones one
  cell per line with a blank line between rows. `widths =` gives the
  relative column widths (it sets the number of dashes in the
  separator, which pandoc uses once any row is longer than a text
  line); `align =` is `"l"`, `"c"`, or `"r"`. All 22 tables outside
  the archive folders were converted Dec. 10 and checked cell for
  cell. After rendering, `grep '<table style="width'` in the HTML
  should find nothing below 100%. The `flatly` theme draws tables with no lines;
  the Week 15 page adds row rules with a `<style>` block at the top
  (that page only; site-wide via `styles.css` was offered, not
  requested).
- **Widgets** (interactive sliders, where they help): standalone
  HTML/JS files in `widgets/` (models: `lasso_kink.html`,
  `ridge_prior.html`), included with
  `htmltools::includeHTML(file.path("widgets", file))`. Plain
  JavaScript, no Shiny (no server on GitHub Pages). Scope CSS under a
  class and prefix element ids so several widgets can share a page.
- **Stan chunks:** `cache = TRUE`, and call `$draws()` on each fit
  inside the same chunk (cached fits otherwise point at deleted temp
  CSVs). Hide that line with `echo = -n`; knitr's expression count can
  be off by one or two, so check the HTML.
- **Check before committing:** view it through the local server
  (`.claude/launch.json` config `site`, port 8746; a `file://` URL
  won't load `site_libs`), try each widget and anchor link, and confirm
  every figure in `Week<N>_<Topic>_files/` is tracked (`git add -f`).

## Site menus and schedule links

Students can get every handout from the navbar, as a backup to Canvas.
**Whenever a WOD or lab handout is finalized** (PDF knit and
committed), without being asked:

- Add it to the `WODs` or `Labs` menu in `_site.yml`, in chronological
  order with a short title (`"Week 10: Connect the dots"`,
  `"Lab 8, Act 1: Which pond features matter?"`), linking the PDF.
  Add any new lab data CSV to `Data sets` under "Lab data".
- Add a row to the `links` table in `schedule.Rmd` too (week, column,
  label, file), and re-render it with
  `rmarkdown::render_site("schedule.Rmd")`. Lecture cells link that
  meeting's notes: the week's web page section (`Week10_ModelComparison.html#bayesian`)
  or, for weeks without one yet, the legacy `LECTUREn.html`. Never link
  readings (copyright; they go on Canvas).
- Leave out Acts never handed out (Lab 4 Acts 2-3) and answer keys.
- Re-render `index.Rmd`, then copy its `<ul class="nav navbar-nav">`
  block into the other rendered pages that carry the current navbar
  (no need to re-knit legacy pages). Check every menu link loads
  through the local server, then commit and push with the handout.

## Companion R script

`lecture_notes/CODE_Week<N>_<Topic>.R` (see
`CODE_Week10_ModelComparison.R`), linked from the page and posted to
WebCampus.

- The page's visible code, in page order, with one subheading per page
  section (`# 4. AIC ----`) under a header per H1. One- or two-line
  title block (title, packages).
- Brief comments per major step; equations where they say it better.
  `#  [PAUSE] <question>` after the code a page question depends on,
  never the answer.
- Same seeds as the page; run it end to end and check its numbers match
  the page.

## Instructor guide, one per week

`lecture_notes/NOTES_Week<N>_WebPageGuide.Rmd` (decided Oct. 28: one
per week, not one per meeting), with a part per class meeting
(Monday, the lab's lecture portion plus a pointer to the Act keys,
Wednesday). PDF, `fontsize: 12pt`, raw LaTeX fine. Models:
`NOTES_Week10_WebPageGuide.Rmd`, `NOTES_Week9_WebPageGuide.Rmd`.

- **No "General" section** (instructor, Nov. 28): open straight into
  the first meeting's delivery notes. Leave out the overview of the
  week, data-set and seed lists, package lists, and notation
  summaries; put a fact in the part where it is used, or leave it out.
- **Short and bulleted:** delivery tips that follow the page's
  sections, with time budgets summing to ~30-35 min; what to skip if
  behind.
- **Every page question and discussion prompt**, quoted in full, with a
  one-line *Land:*. Label numbers with what they are ("lasso says 0.07;
  truth 0.3").
- **Widget walkthroughs:** the slider stops to use, in order, the
  values each stop shows, and where to ask students to predict before
  moving it.
- Board work the page doesn't show, and what not to give away before
  lab.
- No "How to prepare" block (prep goes in Canvas announcements, written
  by the instructor). These PDFs sit in `lecture_notes/` and are
  reachable by URL once pushed; nothing links to them.
- **Reference handouts** are separate: `NOTES_Reference_<Topic>.Rmd`,
  student-facing, writing-style rules apply (see
  `NOTES_Reference_AICPenalty.Rmd`).

## After a lecture ("as taught")

When the instructor reports what was covered: (1) add a dated "As
taught" note to that meeting's instructor notes; (2) move uncovered
items into the next meeting's notes (the page usually stays as is,
unless material moves to another week's page); (3) update
`CourseSchedule.csv` and re-render with
`rmarkdown::render_site("schedule.Rmd")`; (4) update the calibration
paragraph above.

## Backlog: web pages for Weeks 1-6

Build a web page (and companion script, if the week lacks one) for
each earlier week, with widgets where they help. Sources: that week's
PDF NOTES (the record of what was planned and taught), CODE scripts,
WODs, and legacy `LECTUREn.Rmd` pages. Week 9 (Oct. 28) is the model
for a week built after the fact: an "As taught" section in the guide,
and the old PDF NOTES moved to `lecture_notes/archive/` (`git mv`) once
the page and guide exist (the instructor has approved this as
standing practice). Archive a legacy `LECTUREn` page (`git mv` the
`.Rmd`, `.html`, `.R`, `.pdf`, `_files`, `_cache` to `archive/`) only
once week pages cover all of its material: drop it from the navbar,
point remaining `href="LECTUREn.html"` links in older pages at the new
page (sed on the HTML), and comment out its line in `index.Rmd`'s
render script. LECTURE7 (Oct. 28) and LECTURE5 (Oct. 28, covered by
the Week 8 and Week 9 pages) were archived this way, as was LECTURE6
(Oct. 29, covered by the Week 7 and Week 8 pages) and LECTURE4 (Oct. 29,
covered by the Week 6 page, with intervals and the LRT on the Week 7
page), and LECTURE3 (Oct. 29, covered by the Week 5 page, with its power
analysis on the Week 6 page), and LECTURE2 (Oct. 30, covered by the
Week 3 page, with its distributions half on the Week 4 page), and
LECTURE1 and INTRO (Nov. 1, covered by the Week 1 page), and LECTURE8
and LECTURE9 (Nov. 10, covered by the Week 10 page and the bonus
performance page), and LECTURE10 (Nov. 10, rebuilt as the random forest
bonus page; `LECTURE10.html` is now a redirect stub to it, kept for past
students' bookmarks). The backlog
is done: every week through 11 has a page. Ask before deleting
anything.

# Modeling workflow framing

Use this workflow (adopted Week 8; earlier lectures used a shorter
loop and don't need retrofitting) whenever material presents the
scientific process:

$$\text{PROBLEM} \to \text{THEORIES} \to \text{MODELS} \to \text{FIT}
  \to \text{COMPARE} \to \text{REVISE} \circlearrowleft$$

- PROBLEM (often a management question, written first); THEORIES
  (multiple working hypotheses); MODELS (process + noise for each);
  FIT (likelihood, optimization, Bayes, MCMC); COMPARE; REVISE (back
  to the problem and theories, not just parameters). Dashed side box:
  MODELS -> DATA -> FIT (study design, e.g. power analysis).
- **COMPARE** = (1) goodness of fit, (2) prediction and comparison
  against rivals including the null, (3) relevance to the problem (a
  judgment, not a statistic). Survivors are **corroborated**, not
  proven; failures are **falsified**. AIC weights and averaging rank
  survivors; they don't make one true. Avoid "prove/confirm."
- Each big-picture opening names its box: bestiary, distributions,
  simulation = MODELS; likelihood, optimization, Bayes, MCMC = FIT;
  LRT, AIC, cross-validation, LOO, predictive checks = COMPARE.
- Draw it with `draw_workflow()` (copy from `Week10_ModelComparison.Rmd`;
  `highlight = "COMPARE"`), in a chunk with `dev = "png", dpi = 250`
  (the pdf device mangles hyphens).
- Bolker's Figure 1.5 puts data collection second, but his p. 26
  footnote calls that a concession to having data in hand, so
  problem-first matches his own ideal.

# Notation

- Likelihood: $\mathcal{L}(\theta)$, never
  $\mathcal{L}(\theta \mid \text{data})$ (the bar reads as a
  probability of the parameter, and clashes with the posterior
  $P(\theta \mid y)$). Mark data size with a subscript,
  $\mathcal{L}_n(\theta)$. Genuine conditional probabilities like
  $P(y \mid \theta)$ keep the bar.
- **Random effects and dependence** (adopted Nov. 14, 2026, Weeks
  11-13 converted; close to Yang et al. 2026, *Nat. Rev. Biodiversity*):
  random intercepts $a_j \sim N(0, \sigma_a^2)$ and slopes $b_j$ with SD
  $\sigma_b$; intercept-slope correlation $\rho_{ab}$; residual SD
  $\sigma_e$ (iid errors $\sigma_e^2 I$); AR(1) coefficient $\phi$
  ($\eta_t = \phi\eta_{t-1} + \varepsilon_t$; `nlme`'s `Phi`); plain
  $\rho$ for a generic correlation; $V = ZGZ^T + \sigma_e^2 R$. No $\tau$
  for an SD (it often means a precision): prior SDs are $\sigma_\beta$
  (ridge), $\sigma_d$ (spline differences). Spatial range and GP
  length-scale are $\ell$. Handed-out Week 11-12 WODs keep the old
  notation. Week 10's ridge-as-prior uses $\sigma_\beta$ (Nov. 15) but
  keeps plain $\sigma$ for the residual SD.

# Labs: two Acts

- **Act 1:** closed-laptop math, concepts, or planning, so every group
  finishes one Act in the room. **Act 2:** coding, closed -> closed ->
  open -> closed, and usable as an individual take-home.
- **Time:** ~25 min of opening remarks leaves **~2h20m** for both Acts.
  A paper cycle is ~15 min individual + ~5 min group discussion and
  revision (~20 min); coding Acts run 40+ min.
- **Estimates run short:** multiply gut estimates by ~1.5 for math and
  2+ for coding. Fit the period by cutting parts or moving them to an
  "**Bonus (optional).**" block (the label for labs and WODs; not "If
  you finish early"), never by shrinking times or space.
- **Calibration:** Lab 5 was about right but only one group finished;
  plan slightly less than Lab 5. Lab 7: most groups got 45+ min on Act
  2 and made good progress; it went home to finish. Update this when
  the instructor reports.
- Weeks with real model-vs-model competition can use a "Model Court"
  debate format instead (not yet used).

**Format** (templates: `labs/Lab5_Act1.Rmd`, `labs/Lab5_Act2.Rmd`):

- YAML: `title: "Lab N, Act X: <Name>"`, a one-line `subtitle` posing
  the driving question, `author: "NRES 746, name: _______________   group: _____________________"`
  (group blank wider: it holds groupmates' names), `date: ""`. Labs 1-4
  use older header forms; don't copy them.
- **Scenario** first: 1-2 paragraphs of ecological framing ending on
  the question; data presented as real measurements with a `kable()`.
- Parts `## Part 1: ...`, items `**1a.**`, each with answer space sized
  to the answer and matched to its kind (lines vs. space).
- **Group discussion and revision** (closing): a one-line prompt to
  compare and revise (optionally naming parts worth comparing), then a
  generic instruction to record changes, insights, and muddiest
  points, and one open `blank_lines(6)` block. No pre-written
  reflection questions.
- **Take-home-capable Act** (usually the last): no group language
  ("Checkpoint" for a check-in, "Reflection" for the discussion), and
  no laptop banners; instead a non-enforced "try this on paper first."
  See `labs/Lab2_Act3.Rmd`.
- Both Acts follow one dataset/narrative, and the last Act's closing
  ties back to Act 1's scenario.

# Answer keys (labs and WODs)

- One per handout, built once the handout is stable:
  `labs/answer_keys/Lab<N>_Act<M>_Key.Rmd`,
  `wod/answer_keys/WOD_Week<N>_Lecture<M>_<Topic>_Key.Rmd` (full topic
  slug). Every WOD gets a key. These differ from `NOTES_Lab` files
  (pre-lab instructor prep).
- **Posted to students** (WOD keys for self-checking; lab keys after
  grading), so the writing-style rules apply. Acts never handed out
  (Lab 4 Act 3) get no posted key.
- **Format:** the handout's full text, order, tables, and figures, with
  answers added where the blanks were (drop the name line and answer
  space). **Answers only**: the answer or a couple of alternatives; a
  one-line sample for open-ended items; no explanations or "watch
  for." Compute every number with executed R code. Exception: a WOD
  ending on a teaser (e.g. the birthday problem) can show the key steps
  of the math, since it's walked through in class.
- **Banner:** `\ans{\textbf{Answer key.} Answers are in magenta
  sans-serif type; longer answers have a bar in the margin.}`
- **Black-and-white safe** (from Oct. 22; no color printer): answers
  are magenta and sans-serif; standalone answers (paragraphs, display
  math, code chunks with `highlight = FALSE`) get a left-margin bar.
  `header-includes`:

  ```
  - \usepackage{xcolor}
  - \usepackage{sansmath}
  - \usepackage{framed}
  - \definecolor{ans}{RGB}{200,0,130}
  - \newcommand{\ans}[1]{\textcolor{ans}{\sffamily\sansmath{}#1}}
  - \newcommand{\ansbegin}{\begin{leftbar}\begingroup\color{ans}\sffamily\sansmath}
  - \newcommand{\ansend}{\endgroup\end{leftbar}}
  ```

  `\ans{}` for inline blanks; `\ansbegin`/`\ansend` on their own lines
  (blank lines around) for everything else. Write `\sansmath{}#1`
  (YAML reads ` #` as a comment), and keep the group inside `leftbar`
  (or the color leaks). In figures and `blank_table()` fills use
  `rgb(200, 0, 130, maxColorValue = 255)` plus a non-color cue (line
  type, symbol, legend label, italic `font = 3` cells). Example:
  `wod/answer_keys/WOD_Week10_Lecture1_ConnectTheDots_Key.Rmd`. Older
  keys are color-only; don't retrofit.

# Difficulty

- Graduate level, but no more math than Calc II and intro stats. Build
  the minimum formal machinery; let ecological intuition carry the
  rest.
- **Minimal scaffolding.** Don't pre-break problems into steps or hint
  at the path; wrong first attempts are fine. Some individual questions
  should stay unresolved until the group phase. When in doubt, cut
  scaffolding.
- Every in-class Act builds in comparing and defending answers, and a
  generic, recorded chance to name muddiest points.

# Before considering a task done

- **Knit** every new `.Rmd` (both formats where feasible) and look at
  the rendered output: page breaks, clipped figures, anticlimactic
  numbers (e.g. a p-value of 0 from too few reps). Exception: during an
  instructor revision pass, edit the `.Rmd` only and knit when asked.
- **Look at figures** before settling on parameter values.
- **Verify numerically** any statistical or mathematical claim that goes
  into student materials.
- **Flag ugly numbers** where students compute by hand; adjust the
  example instead.
- **Plotmath `<=`/`>=`** renders as a stray mark after knitting; put
  inequalities in the prose.
- **"Can't write on file ... .pdf"** is a file lock (Acrobat, or a
  brief indexer lock). Retry; if it persists, render a copy in a scratch
  folder to check content and ask the instructor to close the viewer.
  A failed render can delete the PDF; check it's still there. Delete
  leftover `.log`/`.tex`.
- **LaTeX backslashes:** edit with the Edit tool, not `sed` (it has
  turned `\lambda` into `ambda`).
- **Website HTML:** `.gitignore` excludes `*_files/`, so check every
  figure a new page references is tracked (`git ls-files
  --error-unmatch`); fix with `self_contained: true` or `git add -f`,
  and say which.
- **Renames:** grep the repo for the old filename (`index.Rmd`, this
  file, cross-references between documents).

# Development status (update at the end of each thread)

Snapshot: Sun., Dec. 13, 2026 (semester over; end-of-semester check and table conversion Dec. 10, license added Dec. 13, both pushed Dec. 13; no as-taught reports for Week 15 Tuesday/Wednesday or Week 16. Earlier snapshot, Dec. 7: Weeks 1-14 taught; Week 15 Monday taught Nov. 30 (`#vs-ar1` and sections 1-3; as-taught note in the guide), demo section revised Dec. 1, Tuesday and Wednesday not yet reported; Week 16 built, revised by the instructor Dec. 2 and Dec. 7, pushed, no as-taught report yet; Week 1-9 pages built after the fact).

- **Closed for the semester Dec. 13, 2026. Summer 2027 list (start
  here before Fall 2027):** the repo state as taught is the git tag
  `fall-2026`. Software versions behind the rendered pages are in
  `VERSIONS.md` (regenerate with `rcode/record_versions.R`); the knitr
  caches are untracked and local, so after a package or machine change
  the Stan and `sdmTMB` chunks refit and inline numbers can move:
  compare against the tagged HTML. The Bolker draft and the readings
  (`pdf/`) are backed up in `C:\Users\kshoemaker\Box\NRES 746\`.
  Open items, all waiting on the instructor:
  - **Ask first for what was never reported:** how the Week 15 demo,
    Week 15 Wednesday, and Week 16 went (no as-taught notes), and what
    the instructor wants changed after evaluations. Then update the
    calibration paragraph under "Lecture periods".
  - **Quarto:** the advice given Dec. 10 was to migrate over the
    summer, starting on a branch with the site config and two pages
    (one with Stan, one with widgets). Not decided. It would remove
    the hand-copied navbar and the untracked caches (`freeze`).
  - **Week 15 demo:** move the `sdmTMB` demo to the spatial week and
    build a new state-space demo, or keep it and re-simulate the leks
    from a true spatial Gompertz (see "Where the demo belongs").
  - **Code in lab answers:** the interim protocol under "Laptops and
    AI" still needs a permanent rule.
  - **Smaller:** the NRES 779 course title is unconfirmed; the
    instrumental-variables example on the Week 16 page is weak (swap
    or caveat offered); the Week 15 `occupancy-fit` render failure has
    no known cause; an AI live-coding demo the instructor wanted was
    never built.
  - **Rollover to Fall 2027:** dates in every weekly page's YAML,
    `CourseSchedule.csv`, `schedule.Rmd`, `index.Rmd`, and
    `Syllabus.docx`/`.pdf`; due dates inside take-home WODs; the
    NRES 701A "Spring 2027" plug on the Week 16 page; the Week 16 page
    itself (written for a one-meeting last week).
  - **Housekeeping:** Weeks 2-8, 10, 11, `Bonus_ModelPerformance`, and
    `Bonus_RandomForest` still carry pandoc 1.17 HTML (a re-render
    gives a large diff; check inline numbers for scientific notation,
    as on Week 1). This file is mostly a build log by now and could
    be cut down to the rules plus a short status once the instructor
    says what next year keeps.

- **License added (Dec. 13, 2026), following NRES 470:** CC BY-NC-SA
  4.0 for text, course figures, and widgets; MIT for the R and Stan
  code. `LICENSE.md` at the repo root; `footer_license.html` is the
  notice on every page; `index.Rmd` has a "Reuse of course materials"
  section just before "University Policies". Not covered: third-party
  photos and diagrams, data from
  published studies or R packages, student and guest pages, and answer
  keys, instructor guides, and WebCampus-only materials ("may not be
  shared"). The WOD and lab handouts linked from the site are covered
  by CC BY-NC-SA (instructor, Dec. 13; NRES 470 excludes its handouts). `index`, `schedule`, and Week 16 were
  re-rendered; the notice was inserted by script into the other
  rendered pages (Weeks 1-15, the three bonus pages, Links, FINALPROJ,
  LAB3, LAB4), inside the `toc-content` column where a page has a
  floating TOC (placed after that column it sits under the sidebar).
  Pages with older navbars (LAB1, 2, 5, GIT tutorials, MAIN) have
  no notice. `Syllabus.docx` has the same "Reuse of course materials"
  section as the homepage, before "University Policies" (added with
  `python-docx` by copying the neighboring heading and paragraph;
  `Syllabus.pdf` re-exported through Word, still 10 pages). **Image credits (Dec. 13):**
  the current pages use only three image files not drawn by page
  code, all on Week 1. The lizard photo (Starlingjon, Wikimedia
  Commons, CC BY-SA 3.0) and the salmon illustration (Timothy Knepp,
  USFWS, public domain) now have a `<small>` credit line under the
  image; both sources were confirmed by comparing the Commons
  originals with the repo files. `img/statistics1.png` (the
  population/sample/statistic box diagram) needs no credit: the
  instructor made it (confirmed Dec. 13). Credit any new
  third-party image the same way. Week 1 was re-rendered under
  pandoc 3.14 for this, which exposed inline p-values printing in
  scientific notation (`2.1^{-4}`; pandoc 1.17 had shown
  `2.110^{-4}`): inline numbers that can be very small or large need
  `format(x, scientific = FALSE)`. No other page had the problem.
- **End-of-semester check (Dec. 10):** every local link and anchor
  in the rendered site pages and in the active `.Rmd`, script, and
  `_site.yml` sources resolves (the only faults were three links on
  the homepage with no `https://` or `mailto:`, fixed). Weekly-page
  YAML, footer, companion-script links, keys, PDFs, and tracked
  figures are consistent. Tables were converted to tribbles (see
  "Tables" under "Weekly web page"). Re-rendered under pandoc 3.14:
  `index`, Weeks 9 and 12-16, `Bonus_SmoothsAndCovariance`, and nine
  PDFs (Lab 1 Act 1, the Week 1 diagnostic and Week 8 Newton WODs,
  their keys, and the AIC, delta-method, and likelihood-theory
  reference notes). Compared with the pandoc 1.17 output: header
  anchors, table and footnote counts, and all numbers are unchanged
  (two elapsed-time values differ); pandoc 3.14 gives curly quotes,
  turns `--` into an en dash, and now renders bold that 1.17 left as
  literal asterisks in one Week 13 passage. Weeks 2-8, 10, 11, and the
  other two bonus pages still carry pandoc 1.17 HTML (Week 1 was
  re-rendered Dec. 13). Early WODs
  (Weeks 1-5) keep the older `NRES 746 -- Week N` header form. The
  instructor asked about leaving R Markdown; the advice given was
  Quarto, next summer, not before (nothing decided).

- **Week 16 (Mon., Dec. 7 only), built Nov. 25, revised Dec. 2 and
  Dec. 7, taught Dec. 7 (no as-taught report):** course wrap-up. Tuesday is project presentations, no
  class Wednesday. Page `Week16_WhereToGoNext.Rmd`, no H1 (see the
  Dec. 2 entry below), numbered H2 sections:
  what the course covered `#review` (week-by-box
  table), towards real data analysis `#practice` (explain /
  predict / decide table), math tools `#math`, causal inference
  `#causal` (methods table; plug for NRES 701A, Spring 2027, with Todd
  Steury, https://kevintshoemaker.github.io/Causal-Inference/),
  hierarchical Bayesian models `#bayes` (when worth it, software
  table, plug for NRES 779 with Perry Williams), machine learning
  `#ml` (last, at the instructor's request; methods table),
  `#discussion`, bonus `#other`. No code, script, widget, or new WOD
  (*Filter by Hand* is optional and not collected; go over it only if
  students ask). Guide
  `NOTES_Week16_WebPageGuide.Rmd`. Every DOI checked against Crossref
  and every link loaded (Nov. 25); free books link their free site,
  others their DOI. The Schaub and Kéry IPM book is cited without a
  link (no DOI found). **To confirm with the instructor:** the NRES
  779 title (*Bayesian Hierarchical Modeling*, from a student's
  GitHub repo, not the catalog). Navbar
  entry inserted into the current pages; schedule links the page.
  Committed and pushed Nov. 25 (99ccd2f7). Same day: `Syllabus.docx`
  schedule table synced to `CourseSchedule.csv` (Nov. 9, 23, 30 rows)
  and `Syllabus.pdf` re-exported through Word as the final version
  (its "subject to change" note was removed later, aeeace05).
  - **Added Nov. 25-28:** a paragraph near the top of `#bayes` tying
    hierarchical Bayesian models to Week 15's state-space models
    (footnote: `#identifiability`, Auger-Méthé et al. 2021), and a
    subsection `#ml-python` on knowing some Python (R is capable and
    stronger for statistical modeling; deep learning and pretrained
    models are developed in Python; the goal is reading and modifying
    Python, not switching).
  - **Instructor revision pass, Dec. 2 (9c8662ee), current
    structure:** the instructor rewrote the intro and section 1 in
    his own voice (first person, exclamation points; keep them) and
    removed the H1 `#next`, the workflow figure, and the section 1
    question. Don't add any of them back. The page has no figures,
    so there is no `_files/` folder; the `draw_workflow()` helper is
    gone. The schedule links the page with no anchor. Section 1 now
    names two ideas to carry forward: modeling dependencies among
    observations, and a penalty is a prior. Section 2 was retitled
    "Towards real data analysis". Instructor names were taken off
    the NRES 701A line. Tidying was limited to typos, wrapping, and
    light grammar.
  - **Guide:** no General section (per the Nov. 28 rule); *Filter by
    Hand* is mentioned only as optional; section 1 has no page
    question, with a spoken fallback (which workflow box got the
    least time in your project); budgets 6/6/5/8/8/8 min.
  - **Instructor edits and embedded prompts, Dec. 7 (lecture day):**
    the instructor removed the week-by-box table from `#review`,
    reworded several passages, and left three bracketed "claude"
    prompts in the `.Rmd`, all answered and removed: an adaptive
    management paragraph after the decision paragraph in `#practice`
    (Williams 2011, DOI checked; waterfowl harvest since 1995 from
    memory); a bold-lead passage "Ask where the result applies" on
    internal vs. external validity (external validity is what most
    models are for; it comes mostly from design; Yates et al. 2018,
    DOI checked); and a link to Fan Li's Duke STA 640 causal
    inference course in the `#causal` resources (topics checked
    against the course page). The last discussion prompt was reworded
    by the instructor (technique for your thesis, plan for getting
    started). Guide synced (budgets 5/8/5/8/8/8).
  - **Pandoc upgraded to 3.14 (instructor, Dec. 7):** this page was
    the first rendered with it and came out correctly (tables full
    width, 11 footnotes), with a large HTML diff. Notes in this file
    written for pandoc 1.17 (table widths from separator dashes,
    `{#id}` after code spans) had not been rechecked under 3.14 then.
    Dec. 10: table widths still follow the separator dashes, and
    header anchors came out the same on seven re-rendered pages; the
    `{#id}`-after-code-span note is still unchecked.
  - **Instrumental-variables row** (`#causal` table, "distance to a
    hatchery as a source of variation in stocking"): explained to the
    instructor in chat Dec. 1 as hypothetical (trout stocking and
    native frogs), with a weak exclusion argument (distance is tied
    to elevation and road access). A swap (hunting-permit lotteries)
    or a caveat footnote was offered, not requested.

- **Week 15 (Nov. 30-Dec. 2), built Nov. 23, taught (Monday reported;
  no report for Tuesday or Wednesday):** dynamic
  models, the last content week. Monday lecture, Tuesday demo (no Lab
  10; *Neighbors* due and reviewed; take-home WOD handed out),
  Wednesday partial lecture (~25 min after one group's presentation).
  Page `Week15_DynamicModels.Rmd`. Covariates are in every model at the
  instructor's request (students' own dynamic models will have them).
  - **H1 `#state-space` (Monday):** two kinds of noise `#two-noises`
    (Gompertz on the log scale, $x_t = a + b x_{t-1} + c w_t +
    \varepsilon_t$, $y_t = x_t + \delta_t$), one-noise fits
    `#one-noise` (Bolker 11.4: one-step-ahead `lm()` and trajectory
    matching), the state-space model `#ssm` three ways (`#ssm-mvn`
    `dmvnorm()` with AR(1) $V$ plus $\sigma_o^2 I$; `#kalman`;
    `#ssm-laplace` `RTMB` with `random = "x"`), `#states` (smoothed
    states `#smoothing`, covariate in the state vs. observation
    equation `#covariate-place`, forecasts under precipitation
    scenarios `#forecast`), what goes wrong `#identifiability` (`#bias`,
    `#two-variances`), discussion `#ss-discussion`, bonuses
    `#kalman-derivation`, `#acf-pacf` (trimmed Nov. 23 to what observation
    noise does to the ACF, an ARMA(1,1); AR vs. MA basics are Week 12's
    `#bonus-acf-pacf`, linked both ways), `#ss-counts` (negative binomial in `RTMB`),
    `#other-dynamic`.
  - **H1 `#demo` (Tuesday, `sdmTMB`):** `#demo-problem`, `#demo-models`
    (M0 no fields, M1 spatial, M2 + iid yearly fields, M3 + AR(1), M4 +
    random walk), `#demo-fit`, `#demo-compare` (AIC and one-year-ahead
    forecasts from seven origins), `#demo-forecast` (field maps,
    weather-vs-field decomposition, `extra_time` forecasts),
    `#demo-answer`, `#wod`.
  - **H1 `#occupancy` (Wednesday):** `#occ-model`, `#forward` (forward
    algorithm by hand vs. `unmarked::colext()`), `#occ-discussion`,
    bonus `#hmm`.
  - **Notation:** state $x_t$, log count $y_t$, covariate $w_t$,
    process SD $\sigma_p$, observation SD $\sigma_o$, density dependence
    $b$ (= the AR(1) $\phi$), observation-equation covariate effect
    $d$, Kalman gain $K$, $\hat x_{t|t-1}$ and $P_{t|t-1}$. Demo:
    $\sigma_s$ (`sigma_O`), $\sigma_{st}$ (`sigma_E`), $\rho$
    (`sdmTMB`'s `rho`; its `phi` is the NB size). Occupancy: $\psi$,
    $\gamma$, $\varepsilon_t$, $p$.
  - **Data (all simulated):** `data/SageGrouseTrend.csv` (30 years;
    `rcode/sim_Week15_grouse.R`, seed 18; truth $b$ 0.7, $c$ 0.15,
    $\sigma_p$ 0.15, $\sigma_o$ 0.20), `data/LekCounts.csv` (60 leks x
    15 years; `sim_Week15_leks.R`, seed 1; sagebrush 0.4, precip 0.25,
    $\sigma_s$ 0.5, $\sigma_{st}$ 0.4, $\rho$ 0.7, size 8),
    `data/PikaPatches.csv` (100 patches x 8 years x 3 visits;
    `sim_Week15_pikas.R`, seed 3). Seeds were picked for interior
    variance estimates; the guide says so.
  - **Numbers:** $\hat b$ 0.60 (`lm()`), 0.91 (trajectory), 0.75
    (state-space, 0.35 to 0.94); logLik 0.2045 by `dmvnorm()`, Kalman,
    and `RTMB` alike; equilibrium 289 males; 500 sims: `lm()` $b$
    averages 0.39 (30 yr) and 0.46 (100 yr), state-space 0.64 and 0.68,
    42% of 30-year fits put an SD at zero. Demo: AR(1) best by AIC (rw
    +11.7, iid +50.9), $\hat\rho$ 0.72, forecast MAE 20.1 (M3) vs. 28.2
    (M0), drop since 2019 is 88% precipitation. Occupancy: temperature
    on extinction 0.78, $\hat p$ 0.58, logLik -1116.69 both ways.
  - Widget `state_space.html` (wrapper id `ssw`; $b$, $\sigma_p$,
    $\sigma_o$ sliders, filter toggle; cards show the regression's
    attenuated $b$ and the Kalman gain).
  - Script `CODE_Week15_DynamicModels.R` (run end to end with local
    paths, numbers match), guide `NOTES_Week15_WebPageGuide.Rmd`.
  - Take-home WOD *Filter by Hand* (`WOD_Week15_Lecture1_FilterByHand`,
    handed out Mon., Nov. 30 (planned for Tue., Dec. 1; the schedule
    lists it under Monday); **optional and not collected** as of
    Nov. 28, so students can work on the Dec. 8 presentations; header
    "(optional take-home)", no due date, as with *Curvature by Hand*;
    the name line, the AI labels, and the closing AI-use question
    were removed at the instructor's request, an exception to the WOD
    AI-label rule because nothing is collected)
    + key:
    `data/BighornCounts.csv` (25 years, seed 16,
    `rcode/sim_Week15_bighorn.R`). Paper: one predict/update step
    (4.62, 0.030, $K$ 0.6, 4.50, 0.012). R: `lm()` $\hat b$ 0.28 vs.
    state-space 0.74 using `kalman()`/`nll_ss()` copied from the
    script (check value -3.828); bonus moves the covariate to the
    observation equation.
  - Menus, `schedule.Rmd` links, and `CourseSchedule.csv` (Nov. 30 row:
    demo, no Lab 10) updated; navbar copied into the current pages
    (now including Bonus_SmoothsAndCovariance). Committed and pushed
    Nov. 23 (583d73af; the 17 page figures by `git add -f`). After the
    Pages deploy the four CSVs, the page, widget, script, and WOD PDF
    all loaded from the live site. `pdf/` (readings) and
    `.claude/launch.json` are untracked on purpose.
  - **ACF bonus trimmed Nov. 23** (177476c7), since Week 12 already had
    the AR vs. MA section and widget: `#acf-pacf` is now "what
    observation noise does to the ACF". It links Week 12 for the
    basics, gives $\text{Cor}(y_t, y_{t-k}) = b^k\,\text{Var}(x) /
    (\text{Var}(x) + \sigma_o^2)$, and the grouse values (fraction
    0.63, so lag-1 0.47 rather than 0.75, leaving precipitation aside;
    bounds $\pm 0.36$). The duplicated seed-746 AR(1)/MA(1) simulation
    is gone from the page and script (the script was not re-run after
    the deletion), and its figure file was removed. The guide's bonus
    line matches.
  - **Instructor revision pass, Nov. 28 (done; everything re-rendered,
    re-knit, committed, and pushed that day). The section lists above
    describe the first build; this entry is the current structure:**
    - **Moved to bonus sections for length (Nov. 28):** the
      multivariate Normal fit (`#ssm-mvn`, now the first bonus of the
      first H1, with the `glmmTMB` footnote and the $n$ vs. $n^3$ cost
      paragraph; section 3 is now the conditional/marginal passage, the
      Kalman filter, then `RTMB`, and `start` is defined in the
      `kalman` chunk); the demo's lag-1 residual check
      (`#demo-residuals`) and seven-origin forecast test with its
      M3-vs-M4 question (`#demo-forecast-test`), both after `#wod`;
      the occupancy `colext()` check (`#occ-unmarked`) and trajectory
      figure with equilibrium occupancy (`#occ-trajectory`), before
      `#hmm`. The conditional vs. marginal passage moved from
      `#vs-ar1` to the top of section 3. Section 2's figure now
      follows the two fits. Demo section 4 has a lead-in sentence.
      The script follows the same order. The workflow figures were
      removed from the page by the instructor (overkill this late in
      the course); don't add them back.
    - The week's materials say process **error** and observation
      **error**, not "noise" (page, widget, script, guide, WOD, key,
      generator comments), with a footnote that the two words mean the
      same thing. Anchors `#two-noises` and `#one-noise` are unchanged.
    - New unnumbered section `#vs-ar1` before section 1: regression
      with AR(1) errors vs. a lagged response vs. state-space (three
      equations, a what-is-carried-forward table, a 3 x 3 figure from
      `memory_response()`), then conditional (layered) vs. marginal
      (collapsed) forms. The marginal form is multivariate Normal only
      with Normal errors and linear equations. What separates models 1
      and 3 is the mean (covariate carried forward), not the form of
      the covariance. Guide: 3 min, taken from section 1 (now 7).
    - Section 2: conditional independence statements with likelihoods
      for both single-error fits, a paragraph on `nll_traj()` as a
      custom likelihood given to `optim()` (the course's central
      theme), half-life wording for the two $\hat b$ values, and a
      footnote on the density-dependence debate (Brook & Bradshaw
      2006, Sibly et al. 2005, Clark et al. 2010, Freckleton et al.
      2006, Knape & de Valpine 2012; DOIs checked against Crossref,
      one-line summaries from memory).
    - Section 3: the `glmmTMB` footnote says what it can fit (AR(1)
      errors yes; lagged response yes, same as `lm()`; state-space
      with a carried-forward covariate no); several passages reworded
      at the instructor's request to read less machine-written.
    - Both equilibria (estimated 289 in blue dashes, true 300 in black
      dot-dash) on the states and forecast figures.
    - Widget `state_space.html`: slider relabelled "Carry-over from
      last year, b" with end captions; runs to $b = 1$ (random walk:
      no equilibrium line, starting SD held at its $b = 0.98$ value);
      the y-axis widens when a series leaves 90 to 1000.
    - `tinyVAST` and `dsem` are not installed; the page's one-line
      mention of `tinyVAST` was left as is.
  - **How state-space models differ from the earlier dependent-data
    models, and other Nov. 29 edits (all rendered and pushed, b37a6978
    through 1a3ddb4b).**
    The instructor's emphasis: the states are the target, the
    dependence is in the model from both a first-order (mean) and a
    second-order (covariance) view, and the past-to-present
    relationship is the question being asked.
    - The opening defines a state-space model as a *dynamic* model
      with both errors; a footnote says that without the dynamics, two
      layers of error make an ordinary hierarchical model.
    - `#vs-ar1` ends with the figure's caption paragraph; the closing
      summary sentence was removed by the instructor (unneeded, read as
      machine-written) and its footnote moved onto the caption
      paragraph. Don't add a wrap-up sentence back.
    - Section 3 (`#ssm`), after the conditional/marginal bullets: the
      conditional form is the working one because the states are the
      target, the collapsed form is a mean vector plus $V$ only with
      linear equations and Normal errors, and the recursion is in the
      mean as well as in $V$, with
      $E[y_t] = a/(1-b) + c\,(w_t + b\,w_{t-1} + \dots)$. A footnote
      links `Bonus_SmoothsAndCovariance.html#two-views`.
    - New unnumbered section `#ss-summary` just before
      `#ss-discussion`: a six-row table, earlier models (random
      intercept, AR(1) errors, spatial field) vs. state-space. Not
      linked from the Week 16 `#review` (offered, not requested).
    - Wording to keep: say the model "can't be collapsed into a mean
      vector and $V$", not "can't be marginalized". Fitting by maximum
      likelihood always integrates (or sums) the states out; what
      fails outside the linear-Normal case is the collapsed form.
    - Guide: a bullet under section 3 and a 1-min, skippable entry for
      the summary table.
    - Section 2 (`#one-noise`): the one-step-ahead fit is named as the
      lagged response model (model 2 of `#vs-ar1`), and trajectory
      matching is said not to be one of the three opening models (its
      curve carries a covariate's effect forward but has no memory of
      an unexplained year).
    - Section 1 (`#two-noises`): the $b$ bullet says the slope of the
      growth rate on log density is $b - 1$ (the $N_{t-1}$ in front
      adds 1 on taking logs), so a larger $b$ means weaker density
      dependence.
    - `#ssm-laplace` ends with a paragraph at the instructor's
      request: in ecology, Bayesian software is probably used more
      often than `TMB` for state-space models (Stan, or the BUGS
      language as implemented in JAGS and NIMBLE; the instructor
      treats both as BUGS implementations), a prior can keep a weak
      variance off zero, the posterior gives uncertainty for states
      and forecasts, and `RTMB` is a fast alternative. Its footnote
      (JAGS/NIMBLE sample discrete states, Stan needs them summed
      out; Auger-Méthé et al. 2021 fit the models in `TMB`, JAGS,
      NIMBLE, and Stan) was written from memory, not rechecked
      against the paper.
    - State-space diagram (`draw_state_space()`): covariate boxes are
      solid squares like the counts (they were dashed, which is not a
      standard mark and means "prior (Bayes only)" on the Week 13
      page). Hidden states are still grey circles, the reverse of the
      graphical-model shading rule; left as is.
    - Log axes with original-unit ticks are labelled "Males
      (logarithmic axis)", not "(log scale)", in `state_space.html`
      and the three page figures (the instructor found "log scale"
      confusing next to original-scale tick labels).
    - `#bias` has a paragraph, at the instructor's suggestion, that
      explains the exaggerated density dependence as regression to
      the mean (a count high by chance is usually followed by a lower
      one even if the population didn't change). Its footnote points
      to Freckleton et al. (2006) from memory of the paper's topic,
      not rechecked. The guide's note for that section doesn't mention
      it.
    - Tables: the `#vs-ar1`, `#ss-summary`, and `#demo-models` tables
      were rendering at about 20% of the page width; fixed with longer
      separator lines (now `widths =` in `md_table()`; see "Tables"
      under "Weekly web page"),
      and the page has a `<style>` block giving its tables row rules.
      The same fix went to the `mgcv` formula table in Week 13's
      `#gam-terms` and the `#choosing` table on
      `Bonus_SmoothsAndCovariance` (both re-rendered; only the width
      lines changed in their HTML).
  - **Demo edits, Dec. 1 (rendered and pushed):** `#demo-models`
    gives both field recursions as `sdmTMB` defines them (checked
    against its model-description vignette): AR(1) with the
    $\sqrt{1-\rho^2}$ scaling (stationary, SD $\sigma_{st}$ every
    year), random walk $\epsilon_{s,t} = \epsilon_{s,t-1} +
    \eta_{s,t}$ (variance grows, `sigma_E` is the SD of one year's
    change, not comparable with M3's), plus how the two forecast.
    `#demo-forecast` lists `predict()`'s columns, has a visible
    `field_map()` function, a new map of the fixed spatial field
    $\omega_s$ (figure `demo-omega-plot`), then the four yearly maps
    of `epsilon_st` alone; the two figures have separate color scales
    (a shared one washed out the yearly maps). The map code is visible
    at the instructor's request, an exception to the hidden
    figure-code rule. Comments explain `merge()` (cross join) and
    `transform()` in the forecast chunk. The demo's opening has a
    paragraph (requested Dec. 1) saying it is not the Gompertz: only
    unexplained local departures carry over, a covariate acts on that
    year only, and carrying effects forward needs a spatial
    state-space model (`tinyVAST`, or `RTMB`/Stan by hand). The
    instructor chose this note over changing the demo (lagged
    precipitation or a re-simulated spatial Gompertz were offered).
    A bullet's inline integer at the start of a source line followed
    by a period rendered as a numbered list (`#demo-answer`); keep
    inline numbers off the start of a line. Script and guide match; the
    script's new map code was run on its own, not end to end.
  - **Where the demo belongs (discussed Dec. 1, nothing decided):**
    the instructor asked whether the `sdmTMB` demo fits the spatial
    regression week better than the dynamic week. It is regression
    with spatiotemporally correlated errors (model 1 of `#vs-ar1`):
    the hidden state is the unexplained residual field, not the
    population, though it is technically a state-space model (hidden
    AR(1) field, negative binomial observations, forecasts from the
    field). Two options were given for next year: (1) move it to the
    spatial week as the "same plots in many years" extension and
    build a new demo for the dynamic week's lab period (a fuller
    state-space analysis in `RTMB` or Stan); (2) keep it in the
    dynamic week but re-simulate the leks from a true spatial
    Gompertz (precipitation in the state equation) and show the
    `sdmTMB` fit as the convenient approximation and what it misses.
    Ask the instructor which before rebuilding either week.
  - **Other Dec. 1 notes:** the Monday announcement was reviewed and
    revised in chat only (not folded into the page, which already
    says the same things). No as-taught report yet for Tuesday's
    demo or Wednesday. *Filter by Hand* is under Monday in
    `CourseSchedule.csv` and `schedule.Rmd`.
  - **Build choices (reported to the instructor, no objection so
    far):** `RTMB` is featured as the third
    likelihood route (students need it installed); `MARSS` is a
    footnote only. In the `sdmTMB` demo, precipitation acts on that
    year's count only (regression with AR(1) fields), unlike the state
    equation on the first H1; the page says so. The guide runs 7 pages
    (longer than usual; trim offered, not requested).
  - Found while building: `RTMB` (2.0, installed Nov. 23 with `MARSS`)
    masks `dmvnorm`, so the page calls `mvtnorm::dmvnorm()`; `RTMB`'s
    negative binomial is `dnbinom2(x, mu, var)`. `glmmTMB`'s `ar1()` +
    residual reproduces the no-covariate state-space likelihood, but
    with a covariate in the formula it is regression with AR(1) errors
    (effect not carried forward). `MARSS` estimates $x_0$ by default, so
    its likelihood differs slightly from the stationary-start version
    on the page. `colext()` matches the by-hand forward algorithm only
    when detections enter visit by visit (`dbinom()` adds a binomial
    coefficient). `sdmTMB` with `extra_time` needs the mesh rebuilt
    for the training rows (`make_mesh()` on the subset). A two-year
    hold-out could not separate the spatiotemporal structures; seven
    one-year-ahead origins could. One `render_site()` call failed once
    inside `patch_lik()` when three pages were rendered in one R
    session and could not be reproduced; render pages in separate
    sessions. It recurred Nov. 29 with one page in a fresh session
    (about half of that day's renders failed, once four in a row).
    What was found: in the `occupancy-fit` chunk, partway through
    `optim()`, `c(psi, 1 - psi)` in `patch_lik()` returned an
    *expression* vector holding the right two numbers, so the next
    line failed with "non-numeric argument to binary operator". All
    inputs were plain numerics. `RTMB` and `sdmTMB` were attached
    (`RTMB` masks `plogis`, `sapply`, `matrix`). A hidden chunk
    `detach-rtmb` at the top of the occupancy H1 detaches `RTMB`;
    with it 5 of 6 renders worked, and the sixth failure's error was
    not captured, so the fix is unproven and the root cause unknown.
    If a render fails there, render again. The companion script has
    no such line and has not shown the failure.

- **Week 14 (Nov. 23-24), built and pushed Nov. 15:**
  - **As taught (Mon., Nov. 23, from the announcement):** sections
    1-5; not `#gam-space` or the discussion (the guide's Tuesday part
    gives them ~3 min plus Q1 at Compare). *Neighbors* went out Monday,
    now due **Tue., Dec. 1** (handout, key, schedule updated). The
    announcement's wording went into the page's opening (spatial field
    as a random effect; Bolker Ch. 10 footnote) and the top of
    `#packages` (don't use `optim()` in practice).
  - **Nov. 23 follow-ups:** the guide's Tuesday *Spline by Hand* review
    was dropped (no in-class review); the peer review of rough drafts
    was explained in class Monday. A short log-biomass rationale (positive,
    right-skewed, multiplicative fire effect) went into the page's data
    paragraph, with a footnote on zeros (Tweedie or delta families in
    `sdmTMB`). `gstat` is used only for empirical variograms
    (`variogram()`); no `fit.variogram()` or `krige()`.
  - **As taught (Tue., Nov. 24, from the announcement):** GP recap and
    why it is impractical at large $n$; SPDE and GAM as the practical
    alternatives, with the elevation-SE difference (field penalizes
    broad slopes, `mgcv` defaults only wiggliness; wording folded into
    `#mesh` and `#gam-space`); the whole demo. Monday's discussion and
    the Poisson bonus not mentioned. Rough drafts due Wed., Nov. 25.
    Also Nov. 23-24: the instructor's own edits to the demo text (the
    two workflow figures were dropped), and a `#demo-compare` footnote
    (hidden cached chunk `demo-cv-logscore`) on why `sdmTMB_cv()`'s
    `sum_loglik` penalizes the spatial model under block CV: it scores
    held-out plots with $\hat\sigma_e$ only, the field at its mode (M1
    -358.3 vs. M0 -243.9; with the prediction variance, -240.9 vs.
    -243.3). Not a bug in `sdmTMB` 0.8.1 (TMB's `jnll_obs` at the
    random-effect modes), but undocumented; no issue filed.
  Monday lecture + Tuesday demo (no Lab 10 on
  spatial; Thanksgiving Wed.). Page `Week14_SpatialRegression.Rmd`.
  H1 `#spatial` (Monday): nearby plots are alike `#problem`, the
  variogram `#variogram`, a Gaussian process over the map `#gp-space`
  (exponential $V$ by `optim()` + `dmvnorm()`), meshes/SPDE `#mesh`,
  `glmmTMB` / `sdmTMB` / `R-INLA` `#packages`, the GAM alternative
  `#gam-space` (thin plate and `bs = "gp"` smooths, plus a "which
  approach, when" table; added at the instructor's request to tie in
  Week 13), discussion `#spatial-discussion`, brms bonus. H1 `#demo`
  (Tuesday, `sdmTMB` end to end): candidate models, mesh sensitivity,
  `sanity()` and residual variogram `#demo-check`, AIC and random vs.
  block CV `#demo-compare`, prediction/SE/exceedance maps
  `#demo-predict`, what we tell the district, Poisson bonus
  `#demo-counts`. Kriging code is left off the page (the WOD asks for
  it). New notation: spatial SD $\sigma_s$ (= Week 13's GP amplitude
  $\alpha$), length-scale $\ell$; "range" = distance where correlation
  is about 0.13 ($2\ell$ for the exponential).
  - **Example:** simulated cheatgrass survey, `data/CheatgrassSurvey.csv`
    (200 plots, 40 x 30 km, coordinates in km, 77 burned in three fire
    ellipses, none in a roadless block; also a `seedlings` count) and
    `data/CheatgrassGrid.csv` (0.5-km grid with the true field).
    Generator `rcode/sim_Week14_cheatgrass.R` (seed 18, chosen for a
    clear contrast; say so). Truth: fire 0.5, elevation -2 per km,
    $\sigma_s$ 0.7, exponential $\ell$ 6 km, $\sigma_e$ 0.3. `lm()`:
    fire 0.98 (SE 0.11); spatial by hand = `glmmTMB` `exp()` (logLik
    -169.7104): fire 0.50 (SE 0.14), elevation SE 0.19 -> 0.59,
    $\hat\ell$ 4.1; `sdmTMB` (cutoff 2, 131 vertices) 0.55, range 8.9;
    INLA (PC priors) 0.54. 2000 simulated surveys: `lm()` fire SD 0.23
    vs. reported SE 0.10, coverage 59%. GAM: fire 0.42, elevation SE
    3.9 (unpenalized planes; easting/northing explain 94% of
    elevation). CV RMSE: random folds 0.73 vs. 0.54, 10-km blocks 0.79
    vs. 0.78. Grid RMSE 0.37 vs. 0.64.
  - Widgets `variogram.html` (kernel, $\ell$, $\sigma_s$, nugget;
    simulated landscape + empirical and model variograms) and
    `spatial_mesh.html` (true field vs. mesh version by edge length;
    the wrapper id is `meshw`, since `#mesh` is a section anchor).
  - Script `CODE_Week14_SpatialRegression.R` (reads the CSVs by URL;
    run end to end with local paths, numbers match), guide
    `NOTES_Week14_WebPageGuide.Rmd`.
  - Take-home WOD *Neighbors* (`WOD_Week14_Lecture1_Neighbors`, due
    Mon., Nov. 30) + key: `data/SnowCourses.csv` (60 stations, seed 65,
    generator `rcode/sim_Week14_snow.R`; truth slope 45, $\sigma_s$ 8,
    $\ell$ 10, $\sigma_e$ 3). Paper: Var of the mean of two correlated
    stations (idea bank), reading a variogram. R: `nll_spatial()`
    (check 209.42), `lm()` slope 31.6 vs. spatial 48.0, kriging by hand
    at a new site (43.7 -> 54.7 cm), `glmmTMB` check.
  - Found while building: `sdmTMB_cv()`'s `sum_loglik` scores held-out
    points without the field's uncertainty, so under block CV it made
    the spatial model look far worse (-358 vs. -244); the page uses
    RMSE. `sdmTMB_cv()` needs a mesh even with `spatial = "off"`. In
    `mgcv`, `bs = "gp"` fixes the range in advance. Don't put
    `library()` calls inside `cache = TRUE` chunks (they aren't re-run).
    Scripted edits through the Bash tool collapse `\\` to `\`, so
    `\\nu` became a newline; use the Edit tool for LaTeX. Pandoc 1.17
    attaches `{#id}` to an inline code span that ends a header, so the
    header gets no anchor; put plain text after the code.
  - **Revised Nov. 18:** bonus `#bonus-gls` (`gls()` + `corExp(nugget =
    TRUE)`, ML, matches the by-hand logLik; range CI 2.1 to 8.0 km;
    REML gives $\hat\ell$ 5.3); a `#packages` footnote on `spmodel`
    (installed 0.15.0; `splm()` with `estmethod = "ml"` matches),
    `inlabru` (fire 0.49), and point vs. areal data; `nlme` has no
    Matérn structure. Also Tobler's law in the opening, a semivariance
    footnote, sdmTMB barrier meshes (`sdmTMBextra`), and hidden *Land:*
    notes. Committed Nov. 18.
  - **Revised Nov. 22 (with the instructor's own edits):** agency is a
    BLM district office; Matérn details moved to bonus `#bonus-matern`
    (one sentence left in `#gp-space`); footnotes on what "factor"
    means (Cholesky) and on HSGPs (`brms` `gp(..., k = )`; exact GP
    without `k`), plus a GP-vs-basis-expansion passage in `#mesh`; the
    INLA fit now uses `inlabru` (`bru()`, data as `sf`; same estimates
    as the old `inla.stack()` code to 3 decimals; hyperparameter names
    `Range/Stdev for field`); a footnote that priors in `glmmTMB`/
    `sdmTMB` are penalties giving MAP estimates (`tmbstan` for full
    posteriors). Script and guide match.
  - **WOD *Neighbors* revised Nov. 22** (commit 20585fa6): notation
    section, snow courses defined, new 2b (variogram drop at long
    distances is noise), correlation formula given in 2c, parameter
    symbols in the 3c table (`cairo_pdf` device for $\ell$), AI
    reflection moved to 3e, Part 4 an optional bonus (elevation-only
    prediction 43.7 given; glmmTMB syntax given; prediction-variance
    question dropped); students submit the sheet only, no figures or
    code. The instructor's editor twice saved a stale copy over edits;
    diff against HEAD before knitting.
  - **Syllabus (Nov. 15):** `Syllabus.docx` schedule table edited to
    match `CourseSchedule.csv` (Nov. 9-30 rows) by editing
    `word/document.xml` and repacking; `Syllabus.pdf` re-exported
    through Word (COM, `SaveAs2(..., 17)`).
  - **Schedule (Nov. 15):** `schedule.Rmd` now labels each row with its
    week of the semester, linked to that week's page when
    `Week<N>_*.Rmd` exists (found by `Sys.glob`); the Nov. 30 lab was
    renumbered Lab 10 (dynamic models), and the Nov. 23 reading changed
    from Bolker Ch. 11 to 10.3. **Superseded Nov. 23:** the instructor
    decided there is no Lab 10; the Nov. 30 lab period is for final
    presentation work (`CourseSchedule.csv` and `schedule.Rmd` were
    updated with the Week 15 build).

- **Week 1 page (built Nov. 1, after the week):**
  `Week1_IntroAndAlgorithms.Rmd` (Bolker ch. 1, esp. 1.3.2 p. 9;
  appendix A.1-A.4). H1s: what the course is about `#intro` (Monday:
  workflow as a course map, how the course runs `#course` (WODs, Acts,
  pitches, AI policy, Stats Chats; absorbs INTRO), the diagnostic WOD
  worked `#wod-diagnostic`, two discussion prompts); math tools for
  Lab 1 `#lab1` (from `NOTES_Lab1_MathRefresher`: logs with a
  power-law example `#logs`, power/product/chain rules on $x^2e^{-x}$
  `#derivatives`, Riemann sums and the FTC on a 0-to-4 ramp
  `#integration`; none of Act 2's numbers or the $ae^{-bx}$
  linearization); algorithms for inference `#algorithms` (Wednesday:
  permutation WOD `#wod-permutation`, salmon z-test analytical vs.
  100,000-sample loop `#ztest` (p 0.00016 vs. 0.00021, seed 746),
  lizard permutation test `#permutation` (p 0.37; t-test 0.36), a fixed
  `permutation_test()`, bonus trees $R^2$ bootstrap `#bootstrap`).
  Widgets `growing_rectangle.html`, `accumulation.html`,
  `resampling.html`. Script `CODE_Week1_IntroAndAlgorithms.R`, guide
  `NOTES_Week1_WebPageGuide.Rmd`. The Week 1 Lecture 2 and Lab 1 PDF
  NOTES are in `lecture_notes/archive/`; LECTURE1 and INTRO are in
  `archive/`, replaced in the navbar by the Week 1 page. No as-taught
  report beyond the archived notes (Monday was syllabus + WOD; the
  workflow opener moved to Week 2).

- **Week 2 page (built Oct. 30, after the week):**
  `Week2_DeterministicFunctions.Rmd` (Bolker 3.3-3.5, 3.7). H1s:
  reading a function `#functions` (Monday: tadpole hump, the WOD
  `#wod-syntax` worked (three R bugs, the day-91 seasonal sine), `x`
  first with defaults, `curve()`, the `if` hockey stick vs. `ifelse()`,
  limits `#limits` with Michaelis-Menten, Ricker critical point
  `#critical-points`); repeating a calculation `#lab2` (new; no Lab 2
  opening NOTES existed: loops vs. vectorization vs. `sapply()`,
  `outer()` risk surface, `replicate()` quadrat means; it avoids an SSR
  grid search and a bootstrap loop, which are Lab 2 Acts 1 and 3);
  the bestiary `#bestiary` (Wednesday: WOD `#wod-limits` worked,
  inflection vs. critical points `#inflection`, family map `#map`,
  logistic from an Euler loop and Michaelis-Menten vs. monomolecular
  `#mechanism` (closest MM asymptote 5.93 vs. 5), bonuses Taylor
  `#taylor` and parameters/transformations `#parameters`). The page
  doesn't solve Holling IV's limit or the flexible Ricker's peak (Lab 2
  Act 2). Widgets `limits_zoom.html`, `tangent_slope.html`,
  `bestiary.html` (Holling IV left out of the explorer). Script
  `CODE_Week2_DeterministicFunctions.R`, guide
  `NOTES_Week2_WebPageGuide.Rmd`. The two Week 2 PDF NOTES are in
  `lecture_notes/archive/`. No legacy `LECTUREn` page covered Week 2,
  so none was archived (LECTURE1 is Week 1 material). No as-taught
  report.

- **Week 3 page (built Oct. 30, after the week):**
  `Week3_ProbabilityAndBayes.Rmd`. Labor Day cancelled Monday, so the
  H1s are the Lab 3 opening `#lab3` (sample spaces and axioms with seed
  fates, the complement rule, expected counts, a double-observer example
  for independence and the general addition rule) and the Wednesday
  lecture `#bayes-rule` (a 241-tree pinyon/juniper mistletoe table, which
  is LECTURE2's urn with the same counts; joint, marginal, conditional,
  independence, law of total probability, with a note that Bolker's p.
  142 version omits the weights; Bayes' rule with Bolker's medical test
  `#bayes`; liana classes `#many-hypotheses`; xkcd, nest-camera, and
  eDNA discussion prompts; bonuses Monty Hall `#monty-hall` and
  zero-inflated seeds `#zero-inflation`). The WOD (probability puzzle) is
  only linked; its worked version is on the Week 4 page. Lab 3 Act
  answers stay off the page. Widgets `prob_area.html`,
  `screening.html`, `monty_hall.html`. Script
  `CODE_Week3_ProbabilityAndBayes.R`, guide
  `NOTES_Week3_WebPageGuide.Rmd` (carries the Lab 3 opening script and
  Act quick checks). The Week 3 lecture NOTES and `NOTES_Lab3` are in
  `lecture_notes/archive/`; LECTURE2 is in `archive/`, replaced in the
  navbar by the Week 3 page. No as-taught report for Week 3.

- **Week 11 (Nov. 2-4), built Oct. 28, taught:** Veterans Day
  is Wed., Nov. 11 (Week 12 has Monday + the Tuesday lab period only). Page
  `Week11_LinearModelsAndVariance.Rmd` (H1s `#standard` = Bolker Ch. 9,
  lm/ANCOVA via `optim()`, model matrix, GLMs; `#linear-algebra` = Lab 9
  pre-lab, a fuller App. A.8; `#variance` = random intercept -> block
  $V$, AR(1) -> $\rho^{|s-t|}$ $V$, why harder: $O(n^3)$ cost,
  flat $\sigma_b$ surface with 4 stands, trend-vs-$\rho$ fan; bonuses:
  combined RI + AR(1) via `optim()` vs. `lme()` (replaces the take-home
  WOD; there is none this week), integrating out $b_j$). Example: simulated pinyon ring widths (seed 21; 4 stands x 5
  trees x 25 yr; truth stand SD 0.12, tree SD 0.10, $\rho$ 0.6, no
  trend); stand A's `lm()` trend p = 0.045 vs. 0.17 with AR(1). Widget
  `cov_structures.html`. WODs *Linear or Not?* and *Two Cores from One
  Tree* + keys. Lab 9 is a single Act (`labs/Lab9_Act1.Rmd`, "Lab 9:
  Matrices for Models", data `data/PinyonSeedlings.csv`, seed 4) + key;
  its optional bonus block-diagonal $V$ sets up Wednesday. Revised
  Nov. 3 (laptop allowed in 1a if stuck; 1d reminds how to invert a
  diagonal matrix; 1e drops the independence comparison; 2c only
  reminds that eigenvalues are variances, so must be nonnegative (no
  eigenvector talk); closing discussion is
  Part 2 muddiest points; the one-sigma-per-plot bonus was dropped). Script
  `CODE_Week11_LinearModelsAndVariance.R`, guide
  `NOTES_Week11_WebPageGuide.Rmd`. Lab 9 data CSV is pushed and loads.
  Ring-width ACF text (Nov. 4): stand A's lag-1 residual ACF 0.33 is
  inside the $\pm 0.39$ bounds ("not detected, not absent"); a chunk
  shows all four stands positive (0.33, 0.33, 0.48, 0.41).
  - **As taught:** Wednesday (Nov. 4) covered the Two Cores WOD and
    sections 1-3 of `#variance` (through the random intercept's
    block-diagonal $V$). **Not covered:** section 4 AR(1) (`#ar1`),
    section 5 why harder (`#harder`), the `#variance-discussion`
    prompts (both lean on sections 4-5), and both bonuses. The guide
    has a dated note. Monday (Nov. 2) covered the whole `#standard`
    module. The Lab 9 pre-lab (Nov. 3) covered `#linear-algebra` much
    as written.

- **Week 12 (Nov. 9-10), built Nov. 4, taught:** Monday +
  Tuesday only (Veterans Day). Page `Week12_MixedModels.Rmd`, H1s
  `#mixed-models-r` (Monday: Week 11's AR(1) `#ar1`, why harder
  `#harder`, and discussion `#variance-discussion` moved here verbatim;
  random slopes `#random-slopes` and the R packages `#packages`; bonuses
  RI + AR(1) `#bonus-combined` and Poisson GLMM by `integrate()` vs.
  `glmmTMB` `#glmm-by-hand`) and `#bayesian-hierarchical` (Tuesday lab
  lecture, ~60 min with laptops: partial pooling `#partial-pooling`,
  LKJ `#lkj`, Stan `#stan-model`, brms `#brms`, discussion, ridge-as-
  prior bonus `#ridge-prior`). Week 11's page keeps a pointer section
  `#ar1`; its script lost sections 4-5. Example: simulated drought
  sensitivity (seed 12; 12 stands, records 30/24/18/12/8/5 yr x 2,
  194 stand-years; precip in 10-cm units centered at 20 cm; truth
  $\mu$ 0.9, 0.25, $\tau$ 0.15, 0.10, $\rho$ -0.6, $\sigma$ 0.12).
  `optim()`, `lmer`, `lme`, `glmmTMB` all give logLik 114.4497
  ($\hat\rho$ -0.57); Stan (non-centered, `lkj_corr_cholesky(2)`,
  seed 746) gives $\rho$ median -0.37 (90% -0.76 to 0.17); S09-S12
  alone give a singular fit with $\hat\rho = -1$. Partial pooling did
  *not* help the short-record stands in this data set; the page says
  so and cites a 500-sim average (slope error 0.070 -> 0.051). Widgets
  `partial_pooling.html`, `lkj_prior.html`, `acf_pacf.html` (bonus
  `#bonus-acf-pacf`, added Nov. 23). Script
  `CODE_Week12_MixedModels.R`, guide `NOTES_Week12_WebPageGuide.Rmd`.
  No Monday WOD; required take-home WOD *Formula to Model*
  (`WOD_Week12_Lecture1_FormulaToModel`, due Nov. 16) + key. Tuesday
  ("Lab period, Week 12", not a numbered lab) = lecture + final-project
  work session, no Act; there was no later formal lab (Lab 10 was dropped Nov. 23). Legacy
  `stan_demo2.stan` / `rcode/stan_demo.R` (Oct. 2025 random slope with
  LKJ) has a bug: `rmvnorm()` never gets `sigma = vcv`; not used.
  - **Revised Nov. 8:** the first H1's overview section was removed
    (sections now 1 AR(1), 2 harder, 3 random slopes, 4 packages);
    AR(1) notation follows Hyndman ($\eta_t$ autocorrelated error,
    $\varepsilon_t$ innovation; the coefficient is now $\phi$, `nlme`'s `Phi`); stacked
    trend/residual/ACF figure for stand A; new bonus `#bonus-gls` (GLS by
    matrix algebra with $\rho$ profiled by `optimize()`, matches `gls()`;
    profile interval for $\rho$ -0.03 to 0.75); the intercept-slope
    "management plan" question was dropped. New reference handout
    `lecture_notes/NOTES_Reference_MixedModelSyntax.pdf` (rebuilt Nov. 10
    to 5 pp. pairing each model's math with its nlme, lme4, glmmTMB
    syntax; notation: $a_j, b_j$ intercept/slope, $\rho_{ab}$ their
    correlation, $v_{jk}$ nested, $w_{m[i]}$ crossed, $\eta$ correlated
    error, $\rho$ AR(1); glmmTMB as the practical default; every
    syntax pair tested, plus the nlme `pdBlocked` crossed workaround and
    an observation-level random effect), linked from the Week 11 and 12 pages, both
    scripts, the guide, and the schedule. Found while testing: in
    glmmTMB 1.1.11, `ar1()` treats observed times as consecutive (a
    missing year is lag 1, even with the level kept); `ou()` with
    `numFactor()` times matches `gls()`; `dispformula = ~0` makes glmmTMB
    AR(1)/spatial fits match `nlme` exactly.
  - **As taught (Mon., Nov. 9):** opening recap (mean vector + $V$, why
    the MVN, GLMMs as a latent normal layer; reworded on the page in the
    instructor's announcement language), AR(1), why harder. Random
    slopes, packages, and discussion moved to Tuesday's first hour;
    Bayesian hierarchical models (`#bayesian-hierarchical`) moved to the
    Mon., Nov. 16 (GAMs keep Wed., Nov. 18). Moved to the Week 13 page
    Nov. 10 (Week 12 keeps a pointer H1; script and guide trimmed).
    Also added Nov. 9: `#lagged-response` (AR errors vs. lagged
    response), matrix form of RI + slope + AR(1) in `#bonus-combined`,
    marginal-moments note in `#random-slopes`, AI-use footer on all
    weekly pages (`footer.html`), knitr `_cache/` folders untracked
    (Pages deploys were timing out at ~900 MB).
  - **As taught (Tue., Nov. 10):** the lab period's first hour covered
    the rest of the first H1 (everything up to `#bayesian-hierarchical`);
    the rest was the final-project work session. Guide has dated notes
    for both meetings.

- **Week 13 (Nov. 16-18), built Nov. 10, taught:** page
  `Week13_HierarchicalModelsAndGAMs.Rmd`. H1 `#bayesian-hierarchical`
  (Monday; moved from Week 12, drought data re-simulated on the page,
  numbers unchanged; section 2 `#pooling-by-hand` works the two-pond
  example as lecture; ridge
  bonus kept as the bridge to Wednesday) and H1 `#gams` (Wednesday:
  Bd thermal performance curve `#thermal`, splines as linear models
  `#basis` (with the matrix form $y = X\beta + \varepsilon$, row $i$ =
  every basis function at $x_i$), wiggliness penalty = prior, REML, `gam()` `#penalty`,
  Gaussian processes `#gp`, discussion `#gam-discussion`, bonuses
  `#derived`, `#smooth-brms`, `#gam-terms`). Example: simulated Bd
  growth on a thermal gradient plate (seed 13; 48 cultures, 4-29 °C;
  truth = Deutsch et al. 2008 two-piece curve, peak 0.3 at 20 °C, zero
  at 28 °C, noise SD 0.03). Bell fit (Topt 19.4) loses to `gam(k = 20,
  REML)` by 30.6 AIC (edf 8.2; peak 20.2, zero at 28.0); default GCV
  gives a wigglier edf; hand-coded squared-exponential GP
  ($\ell$ 10.1) matches the GAM within 0.011. Widgets
  `spline_basis.html` (poly / truncated power / B-spline / Gaussian
  bumps, knots, degree, iid or random-walk weights),
  `penalized_fit.html` (P-spline on the Bd data with evenly spaced
  extended knots, log-lambda slider, REML criterion curve; REML minimum
  edf 6.7/8.1/9.1 for K = 10/20/40), `gp_draws.html` (SE / Matérn 3/2
  / exponential kernels, prior draws, click to condition). Script
  `CODE_Week13_HierarchicalModelsAndGAMs.R` (checked end to end), guide
  `NOTES_Week13_WebPageGuide.Rmd`. WODs: the in-class *Partial Pooling
  by Hand* (Bd loads in two ponds; ranking flips, 3.6 vs. 3.8) was
  dropped Nov. 15 for time, never handed out; it and its key are in
  `wod/archive/` and `wod/answer_keys/archive/`, and its example is
  page section 2, worked as lecture. Take-home *Spline by Hand* (due
  Mon., Nov. 23; reservoir chlorophyll,
  `data/ReservoirChlorophyll.csv`, 44 weeks, seed 52; penalized NLL by
  hand with `bs(df = 20, intercept = TRUE)`, lambda 0/10/1000, vs.
  `gam(bs = "ps")`), with key. Revised Nov. 15: asides moved to 12
  footnotes (the model for the footnote rule), "hierarchical" = "mixed"
  = "multilevel" wording, Stan kept as a bonus. Added Nov. 16: level-
  banded DAGs (helper `draw_level_dag()` in the page's `helpers` chunk:
  one band per level, fixed prior boxes on top, plates, curved edges;
  reuse it for later hierarchical models) for the random slope model and
  a one-layer vs. two-layer contrast in `#what-hierarchical`, and a
  P-spline (flat prior on $\beta_1, \beta_2$; dashed "prior (Bayes only)"
  boxes). Moved Nov. 17, for time, to the bonus `#penalty-prior` with the
  penalty-as-prior argument and an empirical-Bayes footnote; `#penalty`
  keeps a one-paragraph "REML, like `lmer()`" summary and the P-spline
  definition.
  Added Nov. 18 (Wednesday's H1): gradient plate schematic in
  `#thermal` and a footnote on negative growth rates; in `#basis`, a
  basis-function-vs-matrix-column paragraph with a row-of-$X$ figure,
  a knots footnote, basis figures cut at the boundary knots (they had
  extrapolated past them), and the widget questions moved to a
  footnote (no time to discuss); `spline_basis.html` gained a thin
  plate option (Wood 2003 construction at 40 points, same span as
  `mgcv`'s; "Columns" menu: as built vs. rotated smoothest first);
  bonus `#spline-smoothness` (derivatives of a cubic spline via
  `splineDesign()`); Distill GP tutorial linked from `#gp` and Week
  14's `#gp-space`.
  **As taught (Wed., Nov. 18, from the announcement):** basis
  functions, splines, penalized splines, GAMs, then a few minutes on
  GPs (Distill link; "more next week"). Discussion and bonuses not
  covered. The Week 14 guide now opens Monday with a 3-min GP recap,
  notes the "short" Tuesday lecture (demo held to ~40 min if needed),
  and the rough-draft and peer-review logistics. The page needed no
  change (it already had the Distill link and the spatial tie-in).
  **As taught (Mon., Nov. 16, from the announcement):** definition,
  conditional vs. marginal fitting, shrinkage/partial pooling and the
  ridge link, LKJ (left out of the announcement as a technical detail),
  brief `brms`; the discussion wasn't mentioned (logged as not covered). Its
  wording ("hyperparameters", "global information used for local
  inference") is folded into `#what-hierarchical` and `#pooling-by-hand`.
  Added Nov. 16: the Stan bonus now opens with a plain program
  `#stan-plain` (explicit $G$, centered `multi_normal`, loops, LKJ(2) as
  Beta(2, 2) on $(\rho_{ab}+1)/2$), then `#stan-tricks` (Cholesky +
  non-centered, vectorized; brms does both by default). Full data: both
  clean. Six short-record stands: plain 86 divergences, ESS($\sigma_b$)
  101 vs. 10 and 1386.
  Tuesday = project check-ins, no
  lab. Thanksgiving: no class Wed., Nov. 25 (CSV updated), so spatial
  gets Nov. 23 + the Nov. 24 demo; the GP section spills there if not
  reached.
  - **Bayesian syntax handout (Nov. 15):**
    `lecture_notes/NOTES_Reference_BayesianMixedModelSyntax.pdf`, the
    brms/rstanarm companion to the nlme/lme4/glmmTMB handout (same
    section layout plus a priors section). Every syntax pair was run on
    simulated data (brms 2.22, rstanarm 2.32). Found while testing: brms
    `ar()` reports the innovation SD as `sigma` (with `cov = TRUE` too)
    and treats observed times as consecutive (fill gaps with NA rows and
    `y | mi()`); rstanarm silently ignores `re_formula`; rstanarm's
    `decov()` scales random-effect SDs by $\sigma_e$ in Normal models.
    Linked from the Week 12 and 13 pages, the Week 13 script, and the
    schedule.
  - **Possible bonus section (not built):** "multivariate" non-normal data (a
    student asked about multivariate Poisson/gamma after the MVN). No
    general multivariate gamma/Poisson exists (the MVN is unusual in
    having mean and covariance as separate parameters); you choose where
    the dependence lives: (1) a latent Gaussian process on the link
    scale (GLMM; likelihood is an $n$-dimensional integral; MCMC,
    Laplace/`glmmTMB` with `ar1()`, or Monte Carlo; the marginal isn't
    gamma); (2) observation-driven models,
    $\log\mu_t = \eta_t + \phi(\log y_{t-1} - \eta_{t-1})$, a product of
    gamma densities ($k$ is then conditional: 5.5 vs. a true marginal
    shape of 3 in a test); (3) a Gaussian copula with gamma margins and
    AR(1) normal scores $z_t = \Phi^{-1}(F(y_t))$, closed-form for
    continuous data (AR(1) term via $z_t \mid z_{t-1} \sim
    N(\rho z_{t-1}, 1-\rho^2)$); messy for counts. Test (seed 746,
    n = 200, truth $\beta$ = 1, 0.5, shape 3, $\rho$ 0.7): copula
    `optim()` gave 0.95, 0.52, 3.10, 0.68.

- **Announcements (Nov. 4):** the instructor's post-lecture student
  announcements are folded into the weekly pages (his wording preferred
  where it says the same thing; no dates or day references on pages;
  names and readings stay off; a dated "As taught" note in each guide).
  The backlog is done through Wed., Nov. 4 (Week 11); fold in new ones
  as they come.

- **Bonus page (built Nov. 10, not taught):** `Bonus_ModelPerformance.Rmd`,
  last item in the Lectures menu; replaces legacy LECTURE9 (and, with
  Week 10, LECTURE8; both archived). H1s: what makes a model good
  `#good` (myxo grade 1 Ricker-gamma, MLE a 3.56, b 0.171, shape 90.6);
  goodness of fit `#gof` (plug-in bounds, parametric bootstrap RMSE
  p 0.67, Stan posterior predictive check p 0.58); predictive
  performance `#prediction` (R2 0.47, McFadden 0.22; LECTURE9's
  hypothetical new rabbits: days 2-8 R2 0.46, days 10-16 McFadden
  -0.37; LOO CV RMSE 0.68 -> 0.74); ROC/AUC `#roc` (simulated pika
  occupancy, seed 746, 120 patches; habitat vs. + 8 noise covariates:
  AUC 0.79/0.81 in sample, 0.76/0.72 by 10-fold CV). Widgets
  `cv_overfit.html`, `roc_threshold.html`. Script
  `lecture_notes/CODE_Bonus_ModelPerformance.R`; no guide. Week 10 gained
  from LECTURE8: a BIC note, `#model-averaging` (predictions, not
  coefficients; Cade 2015), and a worked tadpole Bayes factor in the
  Bayesian bonus.

- **Random forest bonus page (built Nov. 10, not part of the course):**
  `Bonus_RandomForest.Rmd`, kept for past students; last in the Lectures
  menu. Rebuilt from legacy LECTURE10 (whose two images were missing):
  ML vs. statistics, trees, the forest algorithm (bootstrap of size n,
  feature subsets, out-of-bag error; widget `forest_average.html`), then
  Titanic (`data/titanic.csv`, 714 passengers, now with `Pclass`): a
  `party::ctree`, `ranger` (seed 746) permutation importance (Sex,
  Pclass, Fare, Age), true partial dependence (averaged over passengers,
  not other features at their means as the legacy page did), two-way
  interaction strength (Pclass x Sex, Sex x Age top), and performance
  (AUC 0.96 on training data vs. 0.87 out-of-bag and by 10-fold CV;
  logistic 0.85 CV). Script `lecture_notes/CODE_Bonus_RandomForest.R`.

- **Smooths vs. covariance bonus page (built Nov. 22, not taught, committed
  a6a8f78f):** `Bonus_SmoothsAndCovariance.Rmd` (Lectures menu,
  after Bonus_ModelPerformance): first-order (smooth in the mean) vs.
  second-order (covariance) views of $y = X\beta + B\gamma + \varepsilon$.
  H1 `#two-views`: big picture, random intercept both ways
  `#random-intercept` (4 ponds x 5 frogs, seed 7; ridge = BLUP = lmer),
  smooths are random effects `#smooth-random` (simulated 40-yr
  flowering dates, seed 12, truth temp slope -3, exponential field
  $\sigma_s$ 5, $\ell$ 6, $\sigma_e$ 2; `lm()` -1.36; P-spline via
  `smooth2random()`, ML $\sigma_e^2/\sigma_b^2$ = gam sp = 42.44, slope
  -3.21), covariance functions are smooths `#cov-smooth` (exponential
  ML -2.92, $\hat\ell$ 6.1; eigen basis reproduces GLS to 1e-12;
  low-rank table). H1 `#differences`: null-space trend `#null-space`
  (exp + trend -3.04, logLik +0.13), non-normal `#non-normal`
  (lognormal mean shift 38%), choosing table `#choosing`, discussion,
  reading (Hefley et al. 2017). Widget `smooth_covariance.html` (JS
  Jacobi eigen; kernel, $\ell$, $\sigma_s$, $\sigma_e$, k). Script
  `lecture_notes/CODE_Bonus_SmoothsAndCovariance.R`; no guide.
  Linked from Week 13 `#gp` and Week 14 `#gam-space` (332a1062).
  Nov. 23: every citation now links its DOI (all eight checked against
  Crossref); the instructor is vetting the references. The script's
  kriging-plot label matches the page.

- **ACF/PACF bonus (Week 12 page, built Nov. 23, not taught):**
  `#bonus-acf-pacf`, after `#bonus-gls`. MA(1) defined against AR(1);
  ACF/PACF identification table; seed-746 AR(1)/MA(1) series of 500
  (`arima()` AIC agrees); stand A's residuals (ACF 0.33, 0.27; PACF
  0.33, 0.18, all inside +/-0.39); 1000 simulated 25-yr AR(1) series
  ($\phi$ 0.6, seed 1): lag-1 inside the bounds 33%, AIC picks AR(1)
  over MA(1) only 62%; stand A `gls()` with `corAR1` vs. `corARMA(q = 1)`
  (AR(1) better by 1.2 AIC; trend SE 0.0026 independent, 0.0036 AR(1),
  0.0030 MA(1)). Widget `acf_pacf.html` (AR(1), AR(2), MA(1), MA(2),
  ARMA(1,1); length 25-500; sample bars vs. true values by
  Durbin-Levinson; non-stationary AR(2) warning). Hyndman &
  Athanasopoulos fpp3 ch. 9 linked. Script section added and run end
  to end. Week 15's `#acf-pacf` bonus links here for the basics and
  adds only the observation-noise (ARMA(1,1)) point; this section ends
  with a pointer to it.

- **New format from Week 10:** one web page per week plus short
  per-meeting instructor notes (see "Weekly materials"). Week 10's page
  (`Week10_ModelComparison.Rmd`, in the navbar) and delivery guide
  (`NOTES_Week10_WebPageGuide.Rmd`) are built; the old Week 10 and Lab
  8 PDF NOTES are in `lecture_notes/archive/`.
- **Week 4 page (built Oct. 29, after the week):**
  `Week4_ProbabilityDistributions.Rmd` (H1s: counting, random variables,
  and expectation `#expectation` (Monday), with the reused probability
  puzzle WOD `#wod-puzzle`, permutations/combinations with 4 of 12 ponds,
  the binomial coefficient from 6 nests (p = 0.25), the birthday problem
  `#birthday`, pmf vs. pdf `#pmf-pdf` (Bolker's pH example, trout
  Normal(22, 4)), expectation and variance `#moments`, and a log-scale
  bonus; probability distributions `#distributions` (Wednesday), with the
  sample-mean WOD `#wod-sample-mean`, d/p/q/r, discrete and continuous
  bestiaries, choosing a distribution with seed counts (seed 14, method
  of moments k = 1.65), and a gamma-Poisson bonus `#compounding`). No lab
  H1 (Tuesday was project pitches). Widgets `birthday.html`,
  `density_area.html`, `distribution_explorer.html`. Script
  `CODE_Week4_ProbabilityDistributions.R`, guide
  `NOTES_Week4_WebPageGuide.Rmd`. The Week 4 Monday PDF NOTES are in
  `lecture_notes/archive/` (Wednesday had none). LECTURE2 was archived
  once the Week 3 page covered its first half.
- **Week 5 page (built Oct. 29, after the week):**
  `Week5_SimulatingData.Rmd` (H1s: simulating data `#simulation`, with
  the WOD `#wod-dgm` worked for the lek counts, `r` functions, Bolker's
  linear/hyperbolic signal and noise `#anatomy`, tree goodness of fit
  `#gof` (straight line fails, girth-cubed lognormal fits, wide null),
  a lek no-trend null simulation `#null-sim` (8 years p = 0.071, 10
  years 0.011), and a process vs. observation noise bonus
  `#process-obs`; the Lab 4 opening `#lab4`, with the lognormal, a
  log-linear fit (lek index, 40% over 20 years, sigma 0.15, seed 2201),
  coverage, and error rates/power pointing to Week 6 `#power`; a short
  Wednesday H1 `#likelihood-wod` pointing to Week 6 `#wod-likelihood`).
  Widgets `dgm_builder.html`, `ci_coverage.html` (coverage about 90%
  with observation noise, about 24% with process noise),
  `process_obs.html`. Script `CODE_Week5_SimulatingData.R`, guide
  `NOTES_Week5_WebPageGuide.Rmd` (lists what not to give away before
  Lab 4 Act 1). The Week 5 Monday and Lab 4 PDF NOTES are in
  `lecture_notes/archive/`; LECTURE3 is in `archive/`, replaced in the
  navbar by the Week 5 page. No as-taught report for Week 5 Monday or
  the Lab 4 opening.
- **Week 6 page (built Oct. 29, after the week):**
  `Week6_LikelihoodAndPowerAnalysis.Rmd` (H1s: likelihood and MLE
  `#likelihood`, with the nest WOD `#wod-likelihood`, pikas, three ways
  to the MLE, and bonuses on fitting by simulation `#by-eye`; the Lab 5
  opening `#lab5`, with R's `trees` data (power law, normal noise; MLE
  a = 0.087, b = 2.24, sigma = 3.18), densities and units, NLL anatomy,
  starting values, checking the fit, and a deviance bonus; the Lab 4
  power analysis `#power`, with the two-bug WOD, the four functions,
  the k x s grid (cheapest k = 10, s = 4, 0.750), and an AI-prompting
  bonus). Widgets `likelihood_product.html` and `power_design.html`
  (the latter embeds the page's seed-746 power grid; regenerate it if
  the grid code changes). Script `CODE_Week6_LikelihoodAndPowerAnalysis.R`,
  guide `NOTES_Week6_WebPageGuide.Rmd`. The two Week 6 PDF NOTES are
  in `lecture_notes/archive/`; LECTURE4 is in `archive/`, replaced in
  the navbar by the Week 6 page.
- **Week 7 page (built Oct. 29, after the week):**
  `Week7_IntervalsAndBayes.Rmd` (H1s: likelihood intervals `#intervals`,
  with the chytrid WOD `#wod-interval`, pikas 6 vs. 24 plots, the 1.92
  cutoff; the Lab 6 opening `#lab6`, with the quadratic approximation,
  tadpole slices vs. profiles, and a bonus on why the MLE is normal;
  logistic regression and Bayes' rule `#bayes`, with nests on a grid,
  conjugacy, and a frog brute-force bonus from LECTURE6). Widgets
  `lr_wald.html`, `logistic.html`, `bayes_grid.html`. Script
  `CODE_Week7_IntervalsAndBayes.R`, guide `NOTES_Week7_WebPageGuide.Rmd`.
  The Week 7 and Lab 6 PDF NOTES and the two old Week 7 scripts are in
  `lecture_notes/archive/`; LECTURE6 is in `archive/`. The Week 8 page's
  grid-posterior bonus gained a 95% region contour so LECTURE6's 2-D
  material is covered.
- **Week 8 page (built Oct. 28, after the week):**
  `Week8_PosteriorsAndOptimization.Rmd` (H1s: priors and posteriors
  `#priors`, with the tortoise WOD `#wod-priors`, germination, summaries,
  sticking points, why Bayes, discussion, and bonuses on a grid
  posterior for the myxo Gamma and two-peaked posteriors; derivative-based
  optimization `#optimization`, with the full workflow, Newton in 1D,
  finite differences, Newton in 2D and BFGS, discussion, and a bonus on
  the shape-scale correlation, mean/shape reparameterization, and
  Bolker's 7.4 checklist). Widgets `prior_posterior.html` and
  `newton.html`. Script `CODE_Week8_PosteriorsAndOptimization.R`, guide
  `NOTES_Week8_WebPageGuide.Rmd`. The two Week 8 PDF NOTES and their
  old scripts are in `lecture_notes/archive/`; LECTURE5 is in `archive/`.
- **Week 9 page (built Oct. 28, after the week):** `Week9_MCMC.Rmd`
  (H1s: derivative-free optimization and Metropolis `#metropolis`; log
  scale `#log-scale` for the Lab 7 opening; chain checks, Gibbs, HMC,
  Stan `#hmc`), four widgets (`nelder_mead`, `annealing`, `mcmc_chain`,
  `samplers` in `widgets/`), the rebuilt
  `CODE_Week9_MCMCAndStan.R` (now in page order), and
  `NOTES_Week9_WebPageGuide.Rmd`. The three Week 9/Lab 7 PDF NOTES
  are archived; LECTURE7 (MCMC) is in `archive/` and its navbar entry
  is replaced by the Week 9 page. `NOTES_Reference_CmdstanrQuickStart.pdf`
  (one-page Stan setup) is linked from the page and the schedule.
- **Site menus (Oct. 27-28; counts as of Nov. 23):** navbar has `WODs`
  (21 PDFs), `Labs` (19 Acts; Lab 4 Acts 2-3 left out), and `Data sets`
  ("Lab data" for Labs 1-9, then "Other", which holds the Week 13-15
  page and WOD data). `schedule.Rmd` has a `links`
  table (83 links;
  `stopifnot` checks weeks and files). Week 1's cells (both lectures
  and the lab) link the Week 1 page (Week 2's cells, including
  the lab, link the Week 2 page; Week 3's lab and Wednesday
  cells link the Week 3 page; Week 4 links the Week 4 page; Week 5 Monday and lab link the Week 5 page; Week 5 Wednesday
  and Week 6 link the Week 6 page). Navbar updates: re-render
  `index.Rmd`, then copy its `<ul class="nav navbar-nav">` block (through
  the line before the `navbar-right` list) into the current-navbar
  pages (FINALPROJ, LAB3, LAB4, Links, Bonus_ModelPerformance,
  Bonus_RandomForest, Bonus_SmoothsAndCovariance, Week1-Week15; schedule and the newest week page
  get it by re-rendering); GIT-tutorial, GIT_tutorial, MAIN, and LAB1,
  2, 5 carry older navbars
  and are left alone (their links to archived pages were repointed by
  `sed`). Long menus scroll via
  `styles.css` (`css:` in `_site.yml`); pages not re-rendered got its
  `<link>` inserted before `</head>`.

- **Weeks 1-9 built and taught.** Week 7's NOTES and the Week 8 guide
  carry "as taught" notes; Week 8 Monday has no report. Every WOD and
  every handed-out lab Act through Lab 7 has a (color-only) key.
- **Lab 7 data** (Lab 8 builds on it): Act 1 is one pond, 2 of 20
  frogs Bd-positive, Beta(2, 8) prior; Act 2 is a 12-pond survey
  (`data/BdPondSurvey.csv`, simulated but presented as field data; P11
  is Act 1's pond), logistic infection vs. water temperature, with
  centering at 17 °C fixing a badly mixing sampler.
- **Week 9 as taught:** Lab 7 Act 2 went home after 45+ min of group
  work; the HMC/Stan lecture went well (it used the myxo Gamma model,
  not chytrid). Some students still lack a
  working Stan install (take-home WOD due Mon., Oct. 26); fix installs
  at the start of Lab 8.
- **Week 10 (Oct. 26-28): model comparison and regularization.** Theme:
  every method is a penalty (AIC on the number of parameters; ridge and
  lasso on coefficient size; shrinkage priors as the Bayesian version;
  CV and LOO on held-out data). Reading: Bolker 6.6 (printed p.
  267-290). Tredennick et al. 2021 (Ecology 102: e03336) and Hooten &
  Hobbs 2015 (Ecol. Monogr. 85: 3-28) were optional, not assigned.
  - **Built (Monday):** NOTES, `CODE_Week10_ModelComparison.R`
    (Monday), WOD *Connect the Dots* + key. Order: big picture, WOD,
    lecture. Fir models for LRT/AIC (no-wave best; full vs. no-wave
    D = 2.01, p = 0.57); simulated brown creepers (50 stations, 10
    covariates, truth = big trees, snags, road distance; seed 19) for
    all-subsets AIC vs. ridge/lasso (`glmnet`). The notes correct
    legacy LECTURE8: Poisson *is* nested in the negative binomial (on
    the boundary).
  - **Built (Lab 8):** `labs/Lab8_Act1.Rmd`, `Lab8_Act2.Rmd`, both
    keys, `archive/NOTES_Lab8_ModelComparisonAndRegularization.Rmd`, data
    `data/BdRegionalSurvey.csv` (60 ponds, 8 standardized features;
    simulated, presented as field data; truth = temp, bullfrogs,
    canopy; temp-elevation r = -0.94; generator `sim_ponds(3)` is not
    in the repo). Act 1 (paper): AIC table for 7 models (Model 5 =
    truth is best; Model 6 within 2 but an uninformative parameter),
    two LRTs, temp vs. elevation inseparable, and ridge/lasso budgets
    at t = 0.3 on temp-canopy contours (ridge about (-0.26, 0.14);
    the lasso hits the corner and zeros canopy; 2b asks whether ridge
    can ever zero a coefficient, 2c when the lasso does; changed from a
    temp-elevation panel on Oct. 22). Act 2 (take-home capable): ridge NLL by hand with
    `optim()` (temp -0.64 at lambda 0, -0.41 at 10), ridge path,
    `cv.glmnet` lasso (keeps temp, elev, canopy, bullfrogs), CV
    pseudocode; no Stan. Part 3 (rewritten Oct. 27 so it's workable at
    home without the contour geometry): 3a compares Options A (temp
    -0.6, elev 0) and B (-0.3, 0.3), with nearly the same log-odds
    change (-0.60 vs. -0.58) but ridge penalties 0.36 vs. 0.18, to
    explain the elevation line in the ridge path; 3b gives the lasso
    penalty (0.60 for both) and a `glm()` SE table (temp SE 0.08 without
    elevation, 0.24 with it) and asks how far to trust *either*
    method's split (worded so ridge doesn't look preferable). Tuesday opens with a Stan check (~10 min) and
    a ~34-min pre-lab lecture; its catch-up section is a placeholder
    to fill in once Monday's coverage is known. Push the CSV to
    `gh-pages` before the handout goes out.
  - **Built (Wednesday), before Monday was taught; adjust after
    Monday's report:** `archive/NOTES_Week10_Lecture2_BayesianModelComparison.Rmd`,
    the script's Wednesday section (Stan; run Monday's section first),
    no in-class WOD (the ridge-as-prior derivation, lambda = 1/(2
    tau^2), lasso = Laplace prior, is a ~6-min board + R demo in
    section 2; it was a WOD until Oct. 22), and take-home WOD *Comparing Pond Models with LOO*
    + key (never handed out; now in `wod/archive/` and
    `wod/answer_keys/archive/`; students fill in the `log_lik` line; four pond models; B =
    temp + bullfrogs + canopy is best, looic 221.8; D = all eight with
    a Normal(0, 0.3) prior is 2.8 elpd behind, SE 2.7, with p_loo 8.2
    vs. 9.7 for the vague prior). Lecture: fir no-wave vs. full by AIC,
    DIC, WAIC, LOOIC (2278.0/2278.0/2278.6/2278.6 vs. about 2282; elpd
    difference 2.1, SE 1.8); creeper slopes under vague, Normal(0,
    0.2), and Laplace(0, 0.15) priors (northness 0.23 -> 0.08);
    horseshoe as a sketch only; Bayes factors and RJMCMC as a bonus section.
    Posterior predictive checks move to Week 11.
  - **Page additions (Oct. 27-28):** "Bonus: elastic net"
    (`#elastic-net`, end of the lab-tools H1) with
    `widgets/elastic_net.html` (alpha and lambda sliders, one-coefficient
    price picture; the grouping effect is left off the page because
    Lab 8 Act 2 Part 3 covers it); a "one dial" paragraph in section 5
    (lambda path replaces the 1024-subset search); a log-likelihood
    column in the creeper all-subsets AIC table (page and script); both
    AIC tables report `logLik`, not NLL.
  - **Wednesday as taught (Oct. 28):** Bayesian model comparison was
    **not covered** and the LOO WOD was not handed out; the instructor
    is moving on to new topics in Week 11 rather than carrying it over.
    The lecture included a sidebar on causal inference (DAGs: which
    variables to include or leave out). The page now has a "Causal
    diagrams" H1 (`#dags`: confounder/mediator/collider panels with
    creeper examples; a seed-1 collider sim where big trees have no
    effect but adding bark insects moves the slope 0.01 -> 0.38 and
    lowers AIC by 27.9; two discussion prompts), and the Bayesian H1 is
    now "Bonus: Bayesian model comparison and shrinkage priors"
    (`#bayesian`). Script and delivery guide match; the schedule's
    Wednesday cell links `#dags`.
  - **Monday and Lab 8 as taught** (reported Nov. 4): everything
    except the bonus Bayesian material; the ridge-as-prior demo moves
    to the Week 12 lab period (an "if time" item in the Week 12 guide).
- **Open item:** archived `NOTES_Lab8` still says Act 1 2c "sets up
  Act 2 3b" (stale after the Part 3 rewrite; left because it's
  archived). Optional readings stay listed in `CourseSchedule.csv`,
  marked "optional:".
- **Unused material, free to reuse:** Lab 4 Act 3 (raw vs. log-scale
  analysts); Bolker's 7.4 fitting checklist (only in a bonus section of
  the Week 8 page, never taught). Lab 4 Act 2 was only a
  live-coding demo, without its AI part (the instructor wants an AI
  live-coding demo in a later lecture). *Curvature by Hand*
  (`WOD_Week8_Lecture2_CurvatureByHand.Rmd`) went out as optional and
  uncollected, so don't assume students did it.
- **Framing to keep:** Hessian intervals are the practical default for
  multiparameter models; profiles are the check (Bolker's cautions
  apply). Gamma regressions use Bolker's parameterization (constant
  shape, scale = mean/shape).
