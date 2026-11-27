# Paper status: "Toward scalable computed bounds for 2D photonic design"

The title was "Scaling 2D photonic limits" until 2026-11-22. Ian agreed to the cold referee's
suggestion to retitle, since the old title read as a claim of achieved scaling.

Updated 2026-11-22, after the first end-to-end pass. This file says where the paper stands
and what is left. The claims ledger is `claims.md`, the draft is `paper.md`, and the typeset
copy is `paper.pdf`.

## How to rebuild

From `bounds/`:

1. `pod/py.sh paper/build_data.py` writes `paper/data/bounds.json` and `designs.json` from the
   bundle table and the design data.
2. `paper/py.sh paper/figures.py` draws the nine figures into `paper/fig/` from `paper/data/`.
3. `paper/build.sh` typesets `paper.md` to `paper.pdf` (pandoc and typst through nix) and
   writes `paper.tex` for a later LaTeX submission.

## What exists

| Piece | State |
|---|---|
| Text, abstract to Section 8 | Clean posting copy of the fourth draft, about 11,800 words, on the seven-part spine, revised after three internal review rounds (see "Posting copy" below) |
| Figures | Eight in the paper, all drawn from `paper/data/` by `figures.py` (the sizes bar chart is still drawn but no longer used) |
| Tables | Seven |
| References | 32, each checked against arXiv or Crossref (`refs-check.md` for 1 to 24; 25 to 32 checked by hand on 2026-11-22) |
| Quotations | Tutorial, Yale, Kuang, Princeton and Morrison read in full; DTU, Lee, Shaker and Princeton re-checked against the PDFs (`docs/lit-review/2026-11-22-quote-recheck.md`) |
| Round one | `review-1.md` (major revision, 13 objections), `audit-1.md` (11 mismatches), `review-1-response.md` |
| Round two | `review-2.md` (cold read: major revision, 19 objections), `audit-2.md` (2 mismatches, 15 loose wordings), `review-1-verification.md` (which round-one fixes landed), `review-2-response.md` |
| Round three | `review-3-claude.md` and `review-3-codex.md` (two cold referees, Claude Opus and Codex gpt-6.2-astra, same brief `review-3-brief.md`: both major revision), `audit-3.md` (no wrong numbers), `review-3-response.md` |
| Typeset PDF | `paper.pdf`, 24 pages, built by `build.sh` |
| New evidence from this pass | The second checker passes on the 2, 3, 5 and 6 λ ladder values, so Table 2 has two checkers at every size from 0.5 to 6 λ. 44 bundles, 26 with two checkers |

## What the three reviews changed in the paper's claims

- **The headline is scoped.** The 78,961-pixel per-pixel bound is on a mirror-symmetric
  variant of the benchmark at the higher loss. At the benchmark's own loss the per-pixel
  bound is proven to 3 λ, 14,400 pixels. The abstract says both.
- **Symmetry is accounted for.** It makes the big solves about 8 times cheaper in the dense
  factorization. The one run without it (4 λ, 2,908 s) is reported, and "11 times faster
  than dense" is gone.
- **"Proof" is stated for the problem file**, with a paragraph on the three links from
  physics to number.
- **The growth claim** is "1.4 from 2 to 6 λ, steepening above", shown beside our own dense
  solver's measured times.
- **The cost figure stops at 20 λ.** The 30 and 40 λ per-pixel dollar figures are one
  sentence with the 26 TB memory figure. (The blog chart still shows them; that is a
  different audience and Ian's call.)
- **Other groups are treated more carefully.** Morrison et al. get their real sizes. The
  Stanford comparison is out until its authors have seen it. The Princeton comparison is
  described as not clean, with both reasons. The sizes bar chart is dropped from the paper.
- **The few-constraint comparison** is four selected pairs, −0.03% to +1.4%, stated as a
  difference between certified values, with the public code's 10-constraint result (5% to
  13% looser) added.
- **Printed bounds are rounded up**, so each printed inequality follows from its
  certificate (43.084, 687.17, 56.404).
- **Designs are scored on the same absorbing layer as their bound.** The 10 λ share is 53%,
  and the headline is 53% to 88%.
- **The third-party GPU solver case is out**, because it used the withheld mode-converter
  problem.

## What has not had a look

The fourth draft has had no independent review. Three rounds in a row came back "major
revision", each for a new kind of problem, while the number audits went from 11 wrong
numbers to 2 to 0. The remaining objections are mostly about what the evidence can support
in principle. That is the point at which an outside physicist's read is worth more than a
fourth agent round.

## What only Ian can do

1. **Two messages to other groups.** Ian will send them himself, as a heads-up; since
   2026-11-27 they no longer gate posting. Drafts belong in `docs/`; nothing is sent by an
   agent.
   - Stanford: the published 0.981, the converged 0.979, and the factor of 2 on the
     excitation term in the public code (`docs/g1-formulation-questions.md`).
   - Princeton: the source-distance reference point; the 1 λ point that reads below our
     per-pixel bound; and why their Fig. 5 bounds at 4 λ (864 to 1,052) differ from their
     Fig. 2a (about 1,300).
2. **An expert read.** No physicist outside this project has read the draft.
3. **Authors, the statement on AI agents, and where it is submitted.** The draft has a
   placeholder statement to rewrite. arXiv needs an endorser for a first submission in
   physics.optics.
   - **Correction, later on 2026-11-27:** Ian recalled that his plan was to post on Optica
     Open, the publisher's preprint server (`opticaopen.org`). Posting there is the next
     step. Whether an Optics Express submission follows is open. The port to the journal's
     LaTeX template was stopped before any file was written. Optica Open takes a PDF, so it
     does not need the port. What it does need is in "Optica Open: what posting needs" below.
   - **Earlier the same day: Optics Express.** Ian picked it when asked which site he meant. It is the Optica Publishing
     Group journal where Princeton's benchmark paper appeared (Opt. Express 34(5), 7337), and
     one of the two journals the three referee rounds were briefed for. Its submission
     requirements have not been checked yet: template, length, publication fee, policy on AI
     tools, data and code availability statement, and whether a preprint is allowed
     alongside.
4. **The release repository:** its name, the public author identity, and where the 5.8 GB of
   bundle inputs are hosted. The draft's "Code and data" section points at it.

## Zenodo draft (2026-11-27)

Ian chose Zenodo over Optica Open, whose upload flow pushed toward a journal submission. He
created the draft `https://zenodo.org/uploads/24599825`; an agent filled it in through his
browser on his request and saved it. **It is a draft and is not published.** Only Ian
publishes.

- Reserved DOI: `10.5281/zenodo.24599825`. It becomes live on publishing.
- Resource type "Publication / Preprint", the paper's title, author "McLaughlin, Ian" with
  no affiliation or identifier, publication date 2026-11-27, the 120-word abstract as the
  description, language English.
- Keywords: photonic inverse design, performance bounds, semidefinite programming, local
  density of states, GPU computing.
- License: Creative Commons Attribution 4.0, Zenodo's default, left as it was. Ian's call.
- File: `paper.pdf`, md5 `05f5dec4247f6fe0ed1170dd544a75a0`, built at 13:30 with the GitHub
  link in Data availability. `figures.py` was edited at 13:19, after the figures were last
  drawn at 13:00, so this PDF may be behind the chart code.
- Repository URL field (Software section): `https://github.com/ianm199/photon-limits`.
- Operating note: click "Save draft" by its element reference. A coordinate click on the
  sticky side panel once landed on "Publish"; the confirmation prompt was cancelled.
- Zenodo does not allow adding, removing or changing files after publishing; a changed PDF
  then needs a new version of the record. So chart updates and the open wordings below
  should land first, and the PDF on the draft must be replaced after each rebuild.

## Posting copy (made 2026-11-27)

`paper.md` is now the clean posting copy, and `paper.pdf` is built from it. The fourth
internal draft, with its draft-status block and the full held passages, is kept as
`paper-draft4-internal.md`. Charts can still change: the build steps above are unchanged.

What changed from the fourth draft:

- **Abstract** cut from 386 words to 120, toward Optica's guideline of about 100. The run-time
  fit, the method comparison, the cost projections and the list of open problems left the
  abstract. All of them remain in the body.
- **Front matter**: author "Ian McLaughlin", date "Preprint, November 2026". The
  draft-status block is gone.
- **Back matter** in Optica's order: Funding, Use of AI tools, Disclosures, Data
  availability. These replace "Code and data" and "How this work was produced".
- **References renumbered** in order of first citation, as Optica's template asks. The old
  numbers are the ones `refs-check.md`, the review files and the audits use; the old list is
  in `paper-draft4-internal.md`. Old to new: 6→4, 27→5, 7→6, 8→7, 9→8, 10→9, 30→10, 4→11,
  5→12, 11→13, 12→14, 13→15, 29→16, 31→17, 32→18, 21–24→19–22, 14→23, 25→24, 26→25,
  15→26, 16–18→27–29, 19→30, 20→31, 28→32. References 1 to 3 kept their numbers.
- **The DTU reference** (now 7) cites the arXiv version only, which is the version that was
  read. Crossref lists a 2025 article by the same three authors in Struct. Multidisc. Optim.
  68, 144 with a different title ("On the potential use of performance bounds based on
  semidefinite programs for topology optimization"). Neither arXiv nor Crossref links the
  two records, so it is not cited.
- **The two Princeton passages** lost their hold marks. The Section 4.3 passage keeps its
  full text; the Section 3.1 sentence now ends "and we follow their public code".

Wording in the posting copy. **Ian accepted all of these on 2026-11-27**, and changed item 7
to a GitHub link:

1. **The Princeton comparison in Section 4.3. Settled by Ian on 2026-11-27: the full text
   is in.** The posting copy carries the fourth draft's wording without the hold mark: the
   published 1 λ point reads below our per-pixel optimum on our reconstruction, and their
   Fig. 5 and Fig. 2a disagree at 4 λ. Contacting authors first is a courtesy and no rule
   requires it; the hold was an agent's caution. Ian will email the Princeton and Stanford
   authors himself, and posting does not wait on a reply. The Stanford mode-converter
   finding stays out of the paper because the paper does not study that problem.
2. **The source distance in Section 3.1.** The posting copy says Chao et al. state 0.2 λ and
   that we follow their public code.
3. **Author line.** Name only. No affiliation and no email are given.
4. **Funding**: "This work received no external funding."
5. **Disclosures**: "The author declares no conflicts of interest."
6. **Use of AI tools.** It names Claude Opus 5.5, Claude Fable 5.2 and gpt-6.2-astra. Ian
   should add any other model that was used and check the wording against Optica's sample
   statements, which have not been read.
7. **Data availability.** It links `https://github.com/ianm199/photon-limits`, the public
   export of this project (MIT licence). It says that arrays over 1 MB are left out and
   listed in `DROPPED-FILES.tsv`, that they include the multiplier vectors of the largest
   cases (68 `y.npy` files are in that list), and that they can be had from the author on
   request.

**The public repository is behind the paper.** It was last pushed on 2026-11-22. It has 40
`ldos` bundles where this project has 44, and it lacks the four `verify2-dd.json` results
behind "two checkers at every size from 0.5 to 6 λ" in Table 2, the `LDOS_SYM_Y_EDGE`
switch, and the current paper. Refreshing it needs a commit here, a re-run of the scrub
filter, Ian's review, and a push. It should happen before the Zenodo record is published.

Optica guidelines not applied to the posting copy, since they only matter for the journal:
the page limit, the LaTeX template, table titles in place of captions, "et al." after three
authors, and the novelty statement.

## Optica Open: what posting needs (guidelines and FAQ read in full, 2026-11-27)

- A PDF with figures and tables embedded. No template is required. No fee. No page limit
  was stated. The existing `paper.pdf` build is the right kind of file.
- An Optica account, which needs a name and an email. Only an author may submit, so Ian
  posts it himself.
- A license choice: the Optica non-exclusive license (their suggested default), CC BY 4.0,
  CC BY-SA 4.0 or CC BY-NC-SA 4.0.
- Screening takes about one business day. It is a scope and plagiarism check, with no
  peer review.
- **A posted preprint cannot be removed.** It can be marked withdrawn, and new versions can
  be added. So the draft-only material has to be settled first: the draft-status block, the
  author line, the "How this work was produced" paragraph, the bracketed notes, and the
  three **[HOLD]** marks about other groups' published numbers.
- A data availability statement is not required for a preprint. Funder names go in the
  manuscript if there are any. A link to supplemental material goes in the submission.
- A journal submission to an Optica journal can be started from the preprint later, and an
  arXiv copy is allowed alongside.

## Optics Express: what the draft must change (checked 2026-11-27)

Sources and their limits. Optica's own policy pages (`opg.optica.org`) refuse automated
fetches, so nothing below was read on them directly. "Template" means the source of the
"Universal manuscript template for Optica Publishing Group journals" on Overleaf, read in
full. "Search" means a search-engine summary of an Optica page, which Ian should confirm in
a browser before relying on it. Optica Open's guidelines and FAQ were read in full.

| # | Requirement | Source | Draft today | Change |
|---|---|---|---|---|
| 1 | Abstract about 100 words; a work cited in the abstract is written out in full | Template | 386 words | Rewrite to about 100 words |
| 2 | Charge covers up to 15 published pages; a per-page fee applies above that. Figures seen: \$2,300 base, \$145 per extra page, \$2,550 with CC BY (2026) | Search, garbled table | About 12,200 words, 8 figures, 7 tables, 32 references; a rough estimate is 25 to 30 pages in the Express layout | Decide: cut to about 15 pages and move Methods 8.1 to 8.9 and some tables into a supplemental PDF, or pay for the extra pages. Confirm the fee and whether long papers need editor approval |
| 3 | Class `optica-article`, `\journal{opticajournal}`, bibliography style `opticajnl.bst`; submit a ZIP of the `.tex` and figures in PDF or EPS, all files at the root level | Template | Markdown through pandoc and typst; figures already exist as PDF | Port `paper.md` to the template. Compiling it gives the real page count for row 2 |
| 4 | References numbered in order of first citation; the first one cited is [1]; up to three authors, then "et al."; no footnotes | Template | First-citation order is 1, 2, 3, 6, 27, …; entries list every author; no footnotes | Renumber and shorten author lists (BibTeX with the style file does both) |
| 5 | Back matter in this order, unnumbered: Funding, Acknowledgment, Disclosures, Data availability, Supplemental document | Template | "Code and data" and "How this work was produced" only | Add all five. Funding is entered in the submission system |
| 6 | Disclosures statement required. With none: "The authors declare no conflicts of interest." | Template | Absent | Ian decides the wording |
| 7 | Data availability statement required, starting "Data underlying the results presented in this paper are available in …" with a numbered reference; code and datasets are cited as references with a DOI (the examples use figshare) | Template | Release repository not public; 5.8 GB of bundle inputs have no host | Deposit code and bundles where they get a DOI, then cite them. This depends on the release-repository decisions above |
| 8 | AI tools cannot be authors. Their use must be disclosed with the type of tool and how it was used. Editing and grammar help needs no disclosure. The policy page has sample statements | Search (Optica "General Policies" page and a 2023 Optica news article) | Placeholder paragraph for Ian to rewrite | Write the statement against Optica's sample wording, which has not been read yet. Agents wrote the solvers, checkers and manuscript, so this is far beyond the editing exemption |
| 9 | A novelty and impact statement under 200 words, shown to reviewers and not published | Search (2015 Optics Express editorial; may have changed) | Absent | Draft one; confirm it is still required |
| 10 | One corresponding author with an email address; affiliation block | Template | "[authors to fill]" | Ian fills this. The template states no rule about authors without an institution |
| 11 | Tables have titles, not captions; equations are numbered and cited as "Eq. (1)"; figures must not rely on color alone | Template | Tables carry multi-sentence captions; 3 displayed equations; figures already vary marker shape and line style | Shorten table captions to titles and move the notes into the text or table footnotes |
| 12 | Preprints on Optica Open, arXiv or other servers are allowed before submission. Optica Open is free, needs only a name and email, and screens in about one business day | Search (copyright page); Optica Open pages read in full | Not posted | Optional. Optica Open avoids the arXiv endorser problem |
| 13 | Draft-only material | — | Draft-status block, three [HOLD] marks, bracketed notes in references 8 and "Code and data" | Remove before submission; the [HOLD] items still wait on the two messages to other groups |

Not obtained: the Optics Express review criteria (a PDF dated October 2025 exists on
Optica's site), the exact fee table, discounts and waivers, the peer-review model, and the
text of the sample AI statements. Ian can open these in a browser:
`opg.optica.org/content/author/portal/item/review-pub-charge/`,
`…/item/review-general-policies/`, `…/item/submission-checklist/`,
`…/item/style-optica-styleguide/` and
`opg.optica.org/resources/author/Optics_Express_Research_Article_criteria_Oct2025.pdf`.

## Notes from Ian to come back to

- 2026-11-22: Ian noted that open (hollow) markers for a second kind of point make the
  charts harder to read, that the "earlier design search" markers felt useless, and then
  asked for the remaining hollow markers to go. Done: no chart in the paper, the blog draft
  or the explainer uses a hollow marker now. Earlier-search points are removed. Priced and
  hypothetical costs are dashed and dotted line segments with a range bar and a label.
  Published readings are a filled grey series. The blended 10 λ point is a triangle and the
  stopped 10 λ solve a cross. In the explainer, second-kind points are filled diamonds, and
  the superseded "early looser run" points are removed.

## What an agent can still do without compute

- A run of an established chordal solver on one of our instances, as a baseline (CPU; needs a MOSEK licence or Morrison et al.'s code).
- The restructuring both round-three referees suggest (`review-3-response.md`, "Not done").
- The items listed under "Not done" in `review-2-response.md`.
- Items the first review raised that were not done: solver primal values for Table 4 (they
  are in run folders), a zoom of the rim in the designs figure, a per-value table of shift,
  proof error and certifier build, commit hashes for the two public codes, the antenna
  QCQP literature, a passivity count for every instance (CPU only).
- Read the Optics Express author instructions and list what the draft must change to meet
  them.
- Convert to the Optics Express LaTeX template (`paper.tex` is a plain pandoc export).
- Sync the release repository with the new bundles and the design record.
- Read Princeton's journal version if someone opens it in a browser (captcha).
- Confirm that Struct. Multidisc. Optim. 68, 144 (2025) is the DTU preprint's journal
  version. It has a different title and no record links the two (checked 2026-11-27), so
  this needs a read of the journal article.

## The 10 λ symmetric-file test (done 2026-11-22, negative)

The cold referee suggested re-proving the 10 λ per-pixel multipliers on an exactly symmetric
problem file. Done on the desktop, no spend:

- `LDOS_SYM_Y_EDGE=1` is a new opt-in switch in `builder/ldos.py`. It drops the flux term at
  the outer high-y edge so both outer edges carry the same boundary condition. The default
  operator is unchanged bit for bit; the switched operator is exactly mirror-symmetric.
- `instances/field/field-symx-L401-imchi2.*` is the 10 λ instance and problem file built with
  it. `audit/spec_check.py` passes on it.
- The certifier refused the stored multipliers
  (`runs/20261108T0013Z-H200-completion-L401m-eps1e-10/y.npy`) on that file after 16
  corrections: two negative directions at the given multipliers, one after raising the
  amplitude multiplier by about 1.5%, never zero. On the original file it is one. Output:
  `runs/20261122T-desktop-sym10/`.
- Before the run the prediction was a pass with probability about 0.5. It failed. The
  result does not refute the asymmetry diagnosis: the symmetric file differs from the
  solver's averaged operator by a similar few parts per million.
- What would settle it and give an unblended 10 λ per-pixel bound: one sparse solve on the
  symmetric file (about 4.4 hours on a 141 GB GPU, about \$24). Needs compute.

## What would need compute (none is budgeted)

- A sparse per-pixel solve at 10 λ on the exactly symmetric file `field-symx-L401-imchi2`.

- One clean timing pass at one code version for Figure 6.
- The per-pixel bound at 10 λ on an exactly symmetric instance.
- The few-constraint and per-pixel pair at every size, for Table 4.
- Grid refinement above 2 λ, and at the lower loss.
- The stronger design search at Im χ = 10⁻² for Table 2 (CPU, about \$15).
