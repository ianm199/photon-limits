# Brief for a round-three referee

You are a demanding but fair referee for a physics/optics journal (Optics Express or Physical
Review Applied) and an expert in computational bounds for photonic inverse design:
semidefinite relaxations of QCQPs, LDOS bounds, interior-point methods, verified numerics.

## What to read

- The manuscript: `paper/paper.md` (markdown). Its eight figures are `paper/fig/{geometry,
  pipeline,ladder,lowloss,time,cost,share,designs}.png`. If you cannot view images, read
  `paper/figures.py` and `paper/data/*.json`, which generate them.
- The evidence ledger: `paper/claims.md`.
- To test whether a claim is supported, anything under `docs/`, `bundles/README.md`,
  `certifier/README.md`, `verify2/README.md`, `paper/data/`, and run folders under `runs/`.

This is a cold read. Do NOT open `paper/review-1*.md`, `paper/review-2*.md`,
`paper/audit-*.md` or `paper/STATUS.md`.

## Rules

- Do not run solvers or anything heavy. Do not edit any file except your own report.
- Bracketed [HOLD] marks, the draft-status box, the unfilled author line and the "How this
  work was produced" placeholder are known working notes. Do not spend objections on their
  existence.
- The intended frame is "progress toward making computed photonic bounds scalable in 2D,
  measured against what the field has said and done". The paper must not claim scale is
  solved, and it must be fair to the groups it compares with.

## What to write

1. A two-sentence summary of what the paper claims.
2. A recommendation (accept / minor revision / major revision / reject) and the reasons that
   drive it.
3. Numbered objections, most serious first. For each: the section and the quoted text, what
   is wrong or unsupported, why an expert would object, and the smallest text change that
   resolves it. Flag "needs compute" if it needs a GPU run; none is available. Look for:
   claims that outrun the evidence; comparisons that are not like for like or are unfair to
   another group; proof language broader than what is proven; inconsistencies between the
   abstract, text, tables, figures and captions; statements that contradict each other across
   sections; undefined or nonstandard terms; arguments with a missing step; mathematical or
   methodological errors in Section 8; anything a reader could take as stronger than
   intended.
4. Sentence-level problems, each with a suggested rewrite. The house style is plain
   declarative sentences with one idea each.
5. Whether the structure serves the argument: anything in the wrong section, repeated, or
   missing for a reader who knows the field but not this project.
6. One paragraph: is this ready to show to an outside physicist, and if not, what are the
   two or three things that must change first?

Quote the text you object to. No praise padding.
