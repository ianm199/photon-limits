# Published pages and their sources

Every page published for this project is built from a file in this repository.
The table maps each claude.ai artifact to its source. Snapshot: 2026-11-04.

| Artifact | URL | Source | Notes |
|---|---|---|---|
| Photonics Bounds Side Project (showcase, the main page) | https://claude.ai/artifact/JTaKfTfB2tgS6M6ew3eN7o | `site/showcase.html` | Republished 2026-11-05 as a new artifact; private until shared. Self-contained HTML; Three.js loads from jsDelivr. |
| Photonics Bounds Side Project (old showcase) | https://claude.ai/artifact/WSv44Ghp8S1bsRZkaNRK6V | `site/showcase.html` at 2fb8ee0 | Shared as "anyone with link". Published from another account, so this session cannot update it. Stale since 2026-11-04. |
| Photonics Bounds in 3D (the 3D track) | https://claude.ai/artifact/QDLGBf4qQsvbTngWMXcYp4 | `site/3d.html` | Published 2026-11-05, updated 2026-11-06 with the spherical-wave ball (Results 5 and 6); private until shared. Data from research/3d/README.md; Three.js loads from jsDelivr. |
| A2 Continuum Review (Codex independent review of the ball work) | https://claude.ai/artifact/H1r72SgSxwd7ZVkBTenz1Q | `docs/review-2026-11-06-a2-continuum.html` | Published 2026-11-06; private until shared. Written by Codex GPT-6 Astra with web search. |
| Certified 2D Photonic Bounds (plain-language explainer of the 2D results, with expandable open-work notes) | https://claude.ai/artifact/QWGfUp2QELDyPn4zGzpdRB | `site/2d-explainer.html` | Published 2026-11-10, version 10 on 2026-11-11 (low-loss designs to 10λ added); private until shared. Self-contained; fonts from Google Fonts. Numbers are written into the HTML by hand from docs/bundle-table.md and the results register. Version 13 on 2026-11-22: aligned with paper draft 3 (ladder has two checkers from 0.5λ to 6λ, 26 of 44 bundles, the symmetric-variant scope up front, the 10λ symmetric-file test, the Princeton run-time row restored). |
| How the Bounds Work | https://claude.ai/artifact/XzfSrtRpmqcX8YbjNQ2HaQ | `site/how-bounds-work.html` | Self-contained. |
| Photonic Bounds Frontier | https://claude.ai/artifact/GwZYr141uoyfUS5uhHHKCn | `site/frontier.html` | Published copy matches the file. |
| The Bounds Journey | https://claude.ai/artifact/4nTuZ77UCHfHeSTRTAxFiA | `site/journey.html` | Published copy matches the file. |
| Certified Bounds at Scale | https://claude.ai/artifact/GsxAhAAEqmaWZ1QqAMNw69 | `site/research-preview.html` | The file is newer than the published copy (3D scenes, low-loss 2λ value 205.12). |
| Computational Photonics Primer | https://claude.ai/artifact/8uKEc7fHxy98MXazg9ufcd | `../primer/photonics-primer.html` | Written before this repo existed. |
| Photonic bounds lab (results dashboard) | https://claude.ai/artifact/AtMNknLcZfgnqdsrA5xmM9 | `dash/index.html` (page), `dash/export.sh` (data) | Dashboard artifact type. `export.sh` writes `dash/out/*.json` from `ledger.jsonl` and the hand-kept JSON in `dash/`. Last refreshed 2026-11-02. |
| Bounds push plan (dashboard) | https://claude.ai/artifact/45pMQGXagvPQvBS2RLjZNy | `dash-today/index.html` (page), `dash-today/*.json` (data) | Dashboard artifact type. `spend.json` comes from `jq -s -f dash-today/spend.jq ledger.jsonl`. Last refreshed 2026-11-02. |

## Rebuilding outside claude.ai

The six `site/` and `primer/` pages are plain HTML with inline CSS and
JavaScript. They need no build step. Any static host serves them as they are,
for example GitHub Pages pointed at `site/`. Their numbers are written into the
HTML by hand; `bundles/claims.json` maps each shown number to the certificate
that proves it.

The two dashboards use the claude.ai Dashboard artifact type, which supplies the
chart components and the `--cds-*` CSS variables. Outside claude.ai, their
`index.html` files are templates, and the JSON files are the data. Rebuilding
them elsewhere means porting the charts.

## Numbers to keep in sync

When a headline number changes, update all of these together:

- `site/showcase.html`: the charts, the 3D scene arrays (`CEIL`, `PTS`) and the
  prose.
- `bundles/claims.json`: the `shown` and `where` fields.
- `README.md`: the results table.
- `HANDOFF.md`: the status table.

`docs/audit-dossier.md` Part 4 lists every shown number with its certificate.
- Photonic bounds results (dashboard), https://claude.ai/artifact/GAy8vEqACtqxCgnNtTEVVv — source `site/results-dashboard.html`, data `docs/register-data/{headlines,3d-ladders,2d-size-frontier,cost-per-run}.csv` (attached to the dashboard as fixed files), register `docs/results-register.md`. The tight 10λ row (H2) is PENDING: when the ε 1e-8 rerun certifies, set its value in headlines.csv, re-upload, and point the `headlines` dataset at the new file.
- Bounds at Scale Draft (light first draft of the article: the field's own quotes on why bounds matter and why scale is in the way, with a few sentences around them), https://claude.ai/artifact/4uqjGvXXHjouktaNJAfVNd — source `site/article-draft.html`. Published 2026-11-21, version 1; private until shared. Tutorial quotes checked against the saved full text (`../scratch/crossover/tutorial/tut.txt`); the Science Advances quote is from reading notes.
- Agents Paper Challenge (light first draft of the narrative piece: the friend's challenge, the field we found, one chart of our sizes beside the published ones), https://claude.ai/artifact/Qrir7DBvpQTbDxo2ZG7KL9 — source `site/narrative-draft.html`. Published 2026-11-21, version 1; private until shared. The challenge quote is a paraphrase until Ian adds the screenshot. Chart numbers are the explainer's side-by-side table. Version 9 on 2026-11-22: aligned with paper draft 3 (the tight result is on the mirror-symmetric variant at the higher loss; the 10λ tight run is drawn as a triangle, proof only as a blend; cheap projections $35–53, $96–189, $208–453; Morrison et al. named in the caption).
- 2026-11-27: Agents Paper Challenge (`site/narrative-draft.html`) is at version 12. The sizes chart is split into a per-pixel panel and a few-constraint panel, every bar is in pixels of the design region (Yale's is an upper limit), and the page says "per-pixel" and "few-constraint" where it said "tight" and "cheap". The cost chart's vertical marker is labelled as the largest published few-constraint bound.
