# Published devices against computed bounds: is a headroom atlas new?

Written 2026-11-05 for the planned "headroom atlas". Reading only. No compute was run.

This review extends two earlier notes and does not repeat them:
- `2026-11-05-3d-bounds.md` (Q5 lists 3D designs, Q6 lists adjacent communities);
- `2026-11-05-antenna-instances.md` (the GaP antenna instances: Mignuzzi 2019, Vidal 2024, Brûlé 2022).

Labels:
- **Observed**: I read the sentence in the arXiv LaTeX or PDF text. Quotes are verbatim.
- **Observed (secondary)**: I read a review that describes the source. I did not open the source.
- **From abstract only**: I read only the abstract or a search-engine summary.
- **From memory**: not read today. Treat as a lead to verify.

Each claim carries a confidence (0–1) that it is correct as stated.

Working definition of the atlas, used to judge novelty. For each published device, compute a certified upper bound on the device's own figure of merit. The bound uses the same material and the same design region (footprint) as the device. Report the device's value as a fraction of that bound. Do this across many devices from many groups.

---

## 1. Answer: is a certified per-device headroom atlas new?

**Yes, for nanophotonics. Confidence 0.8.**

- No paper found takes a set of published nanophotonic devices and computes, for each one, a numerical bound over that device's own design region and material.
- No paper found reports a certified (rigorously verified dual) bound for any published device.
- The question itself is posed in the field's main review. Chao et al. (arXiv 2109.05667) write: "what are the fundamental limits to optical control and how close are existing devices to reaching them?" Observed, 0.95. The review then treats bounds and inverse designs. It does not tabulate fabricated devices (grep for "experiment" and "fabricat" in the LaTeX finds only fabrication-constraint remarks). Observed, 0.9.

**The weaker claim "nobody has compared published devices to bounds" is false.** Five kinds of precedent exist:

1. **Literature tables against an analytic bound, one device class at a time.** Achromatic metalenses (Presutti & Monticone 2020), spaceplates (Shastri et al. 2022), wide-field-of-view metalenses (Li & Hsu 2024) and RF planar inductors (Abdelrahman & Monticone 2026). The inductor table reports exactly the "reported Q versus bound" pair per device.
2. **One group's own fabricated device against an analytic bound.** Ag nanodisk colloids (Anquillare et al. 2016), Au nanorod colloids (Miller, Park, Vaia 2022), Smith–Purcell gratings (Yang et al. 2018), Ag nanoparticle metamaterials (Worland et al. 2026).
3. **Published 3D cavity designs against an extrapolated computational bound.** Zhao, Zhang, Miller 2020 compare the Choi 2017 and Hu 2018 bowtie cavities to a "2.5D" extrapolation of a 2D mode-volume bound.
4. **One literature device against a same-thickness, same-material bound.** Abdelrahman & Monticone 2022 place a published microwave polarization converter under their reflection bound.
5. **The antenna community does this routinely.** Sievenpiper et al. 2012 surveyed published antennas against the Chu limit. Capek et al. 2019 computed bounds over each antenna's own bounding rectangle and checked a fabricated prototype. Section 3 covers this.

**What none of them combines.** The atlas would be the first to combine all five properties below. Each precedent has at most three.

| Property | Who already has it |
|---|---|
| Many published devices from many groups | metalens and spaceplate tables, inductor table, Sievenpiper survey |
| Bound over the device's own region and material | Capek 2019 (antennas, own rectangle); Abdelrahman 2022 (one reflector, same thickness); Miller-group colloids (per-volume, same material) |
| Numerical bound with local constraints, not a closed form | Zhao 2020 (2D only, then extrapolated); Capek 2019 (global power constraints in MoM) |
| Certified dual value | none found (Lee 2608.08492 certifies a 9-voxel toy, see the 3D review) |
| Nanophotonic emitters or cavities (Purcell, LDOS) | Zhao 2020 only, and only via extrapolation |

Residual risks to the novelty claim:
- Morrison et al., PR Applied 26, 034051 (2026), is unread (paywalled). Its abstract describes SDPs with local Maxwell constraints for "fully three-dimensional, and fabricable" devices. It may report SDP values next to its own fabricated devices. It is not a cross-literature atlas either way. Confidence 0.85 that it does not undercut the atlas claim.
- Abdelrahman & Monticone (Cornell) have now published three "literature devices versus our bound" comparisons in four years (reflector 2022, inductors 2026, Ag metamaterials 2026 with Miller). They are the most likely group to publish a broader atlas next. Inferred, 0.5.

---

## 2. Closest precedents and how the atlas differs

Ordered by closeness to the atlas. Fractions are device value divided by bound, so 1.0 means the device reaches the bound.

### 2.1 Abdelrahman & Monticone, "Maximum Q-factor of planar inductors", arXiv 2604.20497 (2026). Observed, 0.9.

- **Devices.** Nine published planar inductors from 100 kHz to 10.6 GHz: coils, spirals, a PCB inductor, a flex inductor, a fractal inductor.
- **Bound.** An upper bound on Q for any planar current in a given area, from a semidefinite relaxation and a characteristic-mode estimate in a method-of-moments model. The table uses a closed-form density version: "Q^m_max/ka = 0.3 η0 σ0 δ". Not certified. Global constraints only.
- **Same footprint?** Partly. The bound uses each design's electrical size ka and conductivity. The closed form is "fully independent of geometry" within that size, so it ignores the exact outline.
- **Result.** Table: "A comparison of the Q-factor upper bound for planar inductors ... with the reported Q-factor of several designs from the literature". My arithmetic on their table gives fractions 0.14, 0.22, 0.31, 0.31, 0.36, 0.42, 0.56, 0.62, 0.81.
- **Quote.** "the numerical and analytical bounds established here can definitely be helpful in assessing whether a given design is already very close to its maximum possible Q-factor, given its area and material, or if further improvements are possible."
- **How the atlas differs.** Optics instead of RF. A per-device numerical bound on the exact region. Local constraints. A certified dual. Emission and cavity figures of merit.
- **Why it matters.** This is the format the atlas proposes, already in print, for a neighbouring field. Cite it as the direct precedent for the table format.

### 2.2 Zhao, Zhang, Miller, "Minimum dielectric-resonator mode volumes", arXiv 2008.13241 (2020). Observed, 0.9.

- **Devices.** Two published 3D silicon bowtie cavities: Choi et al. 2017 (1 nm gap, simulated) and Hu et al. 2018 (4 nm gap; a fabricated device, but the compared value is its simulated mode volume). Also tip-based and inverse-designed 2D structures.
- **Bound.** A Lagrangian-dual lower bound on mode volume with minimum-feature-size constraints, computed in 2D (TE and TM) with CVX. Not certified. It uses per-block fabrication constraints near the centre.
- **Same footprint?** No. The 3D comparison is an extrapolation: "we can apply a '2.5D' analysis to make predictions ... with λ/2n confinement in the third dimension".
- **Result.** Their table: Choi 7e-5 λ³ against a "2.5D bound" of 2e-7 λ³. Hu 2e-4 λ³ against 2e-6 λ³. Caption: "2.5D extrapolations of the bounds ... suggest the possibility for two orders of magnitude improvement." In 2D the tip designs "show a large gap (20X) from the bounds at smaller feature sizes".
- **Reason they did not compute 3D.** "Solving [the dual] can require significant computation times (7 hours on a 20-core machine even for a single 2D TM bound), which for 3D bounds will require new software implementations that are out of the scope of this paper".
- **How the atlas differs.** A true 3D bound on each device's region replaces the 2.5D extrapolation. The figure of merit is Purcell or LDOS. The value is certified. Albrechtsen et al. 2022 (Purcell about 6 × 10³) cites this paper but does not compare to any bound (grep of its LaTeX). Observed, 0.85.
- **Why it matters.** It is the only prior comparison of published dielectric nanocavities to a computed bound. Its "100× headroom" claim is exactly what a certified 3D bound would confirm or refute. That makes it a natural first target and the most important paper to position against.

### 2.3 Delay-bandwidth limits applied to published meta-optics. Observed, 0.85.

- **Presutti & Monticone, "Focusing on bandwidth: achromatic metalens limits", Optica 7, 624 (2020), arXiv 2001.10899.**
  - Devices: about 15 published achromatic metalenses, many of them fabricated (Chen/Capasso, Shrestha/Yu, Wang/Tsai and others are in the citation list; that they are fabricated is From memory, 0.8).
  - Bound: analytic, from delay-bandwidth products (single-resonator, Tucker, Miller). Inputs are each lens's NA, focal length, thickness and index contrast. Not computed over a design region.
  - Quotes: "We compared these bandwidth limits to various broadband metalens designs available in the literature." "all the metalens designs obey our limits based on Tucker's or Miller's TBP". Results are in a table and normalized plots.
  - Caveat they raise: "some have non-negligible focal length variations, or do not disclose the exact field profile at the focal plane". This is the same reporting problem the atlas will face.
- **Shastri et al., "To what extent can space be compressed? Bandwidth limits of spaceplates", Optica (2022), arXiv 2201.11340.**
  - Table caption: "List of various spaceplate designs reported in the literature and their thickness ..., numerical aperture, compression ratio, fractional bandwidth ... and the corresponding maximum achievable compression ratio ... and maximum achievable bandwidth". Text: "All spaceplate designs reported in the literature are below the appropriate upper bounds."
- **Li & Hsu (2024, arXiv 2311.13592) via the Miller–Monticone tutorial.** Observed (secondary), 0.8. Tutorial figure caption: "literature wide-FOV metalens designs (markers) lie below the lower bound". The tutorial adds: "The bounds described above have largely been used to *evaluate* existing designs."
- **How the atlas differs.** These bounds are closed-form and depend on device-level parameters, not on the design region. They are not certified numerics. They bound bandwidth or thickness, not a field quantity at a point.

### 2.4 Antenna community: same-footprint bounds with a fabricated prototype. Observed, 0.9.

Capek, Jelinek, Schab, Gustafsson, Jonsson, Ferrero, Ehrenborg, "Optimal planar electric dipole antennas", IEEE APM 61(4) (2019), arXiv 1808.10755. See Section 3 for the full treatment. In short: the bound is computed over the antenna's own bounding rectangle, and one design was fabricated and measured. The abstract states the gap the atlas fills: "Rarely, however, are the resulting antenna designs compared to rigorous physical bounds on those metrics."

### 2.5 One literature device under a same-material, same-thickness bound. Observed, 0.85.

Abdelrahman & Monticone, "How thin and efficient can a metasurface reflector be?", arXiv 2208.05533 (2022).
- **Device.** A published reflective microwave polarization converter (their ref. lonvcar2018reflective), Cu, h/λ = 0.04, cross-polarized reflectance R_PC ≈ 0.8.
- **Bound.** An analytic Lagrangian-dual bound for any planar structure of one material and a given thickness. It uses global constraints.
- **Result.** "the minimum possible thickness to achieve R_PC = 0.8, using the same material, is h_min = 0.003λ, which is more than an order of magnitude lower than the proposed design". At the device's own thickness the bound is about 1, so the device sits at about 0.8 of it.
- **How the atlas differs.** One device only. Analytic slab bound. No local constraints.

### 2.6 Experimental validations by the bound's own authors (Miller group). Observed unless marked.

These show measured devices against analytic bounds. In every case the authors designed and made the device themselves. None is a cross-literature survey, and none uses a design-region bound.

| Paper | Devices | Bound | Reported result | Tag, conf. |
|---|---|---|---|---|
| Anquillare, Miller, Hsu et al., OE 2016, arXiv 1510.01768 | synthesized Ag nanodisk colloids | analytic broadband extinction per volume (material only) | measured σ_ext/V reaches "86%, 67%, and 100% of the optimized response". These fractions are of the optimized design, not of the bound | Observed, 0.85 |
| Miller, Park, Vaia, OE 30, 25061 (2022), arXiv 2105.01175 | ten synthesized Au nanorod ensembles, plus one literature dataset | analytic extinction per volume (material only), the same family as 1503.03781 | "The synthesized nanoparticles reach within factors of 1.5–2.6 of the global bounds"; the gap is assigned to polydispersity | Observed, 0.9 |
| Yang et al., Nat. Phys. 14, 894 (2018), arXiv 1901.06593 | fabricated Au-on-Si Smith–Purcell grating | analytic shape-independent bound (material factor and distance) | "The envelope spanned by the measurement peaks follows the upper-limit lineshape across the visible spectrum" | Observed, 0.85 |
| Worland, Monticone, Miller, Cossairt, Nano Lett. (2026), DOI 10.1021/acs.nanolett.6c03845 | Ag nanoparticle monolayers (index up to 10.3) | Bergman–Milton composite bounds | "our best assemblies reach two-thirds of the high-index–low-loss Pareto frontier ... with the remaining samples approaching within a factor of 1.7–4" | From abstract only, 0.85 |
| Li, Koutserimpas, Monticone, Miller, arXiv 2409.20351 (2024) | published quantum-well SHG measurements | analytic oscillator-strength bounds | "known bounds, a variety of optimal design techniques, and previous experimental measurements nearly coincide" for SHG | From abstract only, 0.75 |

The Miller near-field chapter (arXiv 2304.07253) summarizes the colloid work as: "Plasmonic nanoparticles can approach these bounds". It cites the Smith–Purcell paper as the one where bounds "were validated theoretically and experimentally". Observed, 0.9.

**What these teach.** A measured device can sit within 1.5–2.6× of a bound. The useful output is the attribution of the gap (polydispersity, here). The atlas should attribute its gaps too (Section 3).

### 2.7 Reviews and analytic-bound papers checked for device tables

- **Chao et al., Nat. Rev. Phys. 2022 (2109.05667).** Poses the question (Section 1 quote). Uses Shockley–Queisser, Yablonovitch 4n² and Chu as historical examples of limits. No table of fabricated devices. Observed, 0.9.
- **Miller & Monticone tutorial (2605.24738).** Contains the meta-optics comparisons in 2.3. It mentions an "Experimental verification" of the Sohl–Gustafsson extinction sum rule (sohl2008). It has no Purcell or cavity device table. Observed, 0.9.
- **Kuang thesis (2308.08698).** Compares bounds only to its own inverse designs ("designs ... directly reach the bounds" for metalenses). No fabricated or literature devices (grep for "experiment", "fabricated", "measured", "reported"). Observed, 0.9.
- **Molesky et al., "Inverse design in nanophotonics", Nat. Photon. 2018 (1801.06715).** Mentions bounds only in passing. No device table. Observed, 0.8.
- **Miller et al., OE 2016 (1503.03781).** Compares its analytic bounds to designed nanorods (Au, doped InAs) computed with BEM. It compares materials by |χ|²/Im χ using measured optical constants. It includes no fabricated devices (grep for "experiment", "fabricat", "measured"). Observed, 0.85.
- **Yao et al. (2005.05374).** Compares shape-optimized Ag cavities to the analytic LDOS bound: "within a factor of about 4 of the polarized-LDOS bound"; earlier results "often came only within 10²–10³ of the bound". All computational. Observed, 0.9.
- **Chao et al., max LDOS (2209.08668).** Bounds and designs "often coming within an order of magnitude"; 2D only (from the antenna-instances note).
- **Michon et al., SERS limits (1909.00202).** No experimental comparison (grep). Observed, 0.8.
- **Shim et al. PRX 2019 (1805.02140) and Venkataram et al. PRL 2020 (1903.07968).** Compare bounds to computed planar and patterned structures. No experimental data found by grep. Observed, 0.8.

---

## 3. The antenna precedent and what it teaches about presentation

The antenna community has compared real antennas to physical bounds for decades. It is the clearest model for the atlas.

### 3.1 What exists

- **Chu (1948) and Wheeler (1947).** The lower bound on radiation Q for any antenna inside a sphere of radius a. It scales as (ka)^-3. From memory, 0.95.
- **Survey of published antennas against Chu: Sievenpiper et al., "Experimental validation of performance limits and design guidelines for small antennas", IEEE TAP 60(1), 8 (2012).** From abstract only, 0.85.
  - They pulled measured performance from "a large body of published designs" and compared it to the Wheeler–Chu limit on size, bandwidth and efficiency.
  - Findings, paraphrased from the abstract: the limit is consistent with all available experimental evidence; the best antennas use low permittivity, an aspect ratio near one, and fields spread evenly through the smallest enclosing sphere.
  - From memory (0.6): the survey has on the order of 100 antennas and uses a bandwidth–efficiency product as the plotted metric.
- **Fundamental designs against Chu: Hanna & Best, "A performance comparison of fundamental small-antenna designs", IEEE APM 52 (2010).** Spherical and cylindrical folded helices, disk-loaded and spherical-cap dipoles, with simulations and measurements. From abstract only, 0.75.
- **Shape-dependent bounds replacing the sphere: Gustafsson, Sohl, Kristensson, Proc. R. Soc. A 463, 2589 (2007), and IEEE TAP 57, 1319 (2009).** Bounds for the antenna's own enclosing shape (cylinders, planar rectangles, parallelepipeds) from polarizability dyadics. The 2007 abstract says the bounds are "sharper ... for non-spherical geometries". The 2009 paper verifies the bounds "against numerical results for various small antennas". From abstract only, 0.8.
- **Same-footprint computed bounds with a fabricated prototype: Capek et al. 2019 (arXiv 1808.10755).** Observed, 0.9.
  - Bound region: "the lower bound on radiation Q-factor ... corresponding to a rectangular region bounding the meanderline".
  - Normalization: "the value of radiation Q-factor Q_rad is normalized with respect to the minimal TM radiation Q-factor", across aspect ratios of the bounding rectangle.
  - Measured prototype: "an antenna design sample with ka = 0.42 was scaled to 1.4 GHz and fabricated ... [shown with] its confidence interval of width equal to two times the standard deviation".
  - Two-metric result: meander lines "closely approach the radiation Q-factor bound limited to TM radiation", yet "are far away from the efficiency bounds".
  - Their stated principle: "It is the normalized ratio of the actual device's performance to the fundamental bounds what reveals the real quality of the design."
- **Follow-ups.**
  - Shahpari, Thiel, Lewis, IEEE TAP 2014, "An investigation into the Gustafsson limit for small planar antennas using optimization". They compare optimized meander dipoles with Sievenpiper's survey of planar antennas. From search summary only, 0.6.
  - Latypov, arXiv 2604.26980 (2026). A figure of merit "quantifying proximity to this limit", applied to Navy ELF/VLF stations and two published mechanical antennas. "The measurements reveal that mechanical antennas operate near theoretical FOM limit, questioning claims of possible further orders-of-magnitude gains." From abstract only, 0.85.

### 3.2 Lessons for the atlas

1. **Use the device's own region, and say which region.** The Chu sphere flatters 3D antennas and penalizes planar ones. That is why Gustafsson's shape bounds replaced it. Capek also shows that the choice of region changes the ratio: perforating the bounding plate (slots, meanders, loops) lowers the attainable optimum. The atlas should report the bound for the region the authors declared. It should add the bound for the device's bounding box if the declared region is unclear. The Mignuzzi 530 nm versus 1 µm region question in the antenna-instances note is this exact issue.
2. **Plot one dimensionless ratio against electrical size.** Antenna papers plot Q/Q_lb (or Q·(ka)³) on a log axis against ka. That puts every device on one chart regardless of frequency. For the atlas, plot F/F_bound against region size in wavelengths, with the dipole gap as a second axis or colour.
3. **Show the bound that matches the device's constraints next to the absolute one.** Capek's meanders reach the TM-only bound but not the full TE+TM bound, because a planar single-feed antenna cannot excite both. The atlas analogue: the bound for the fixed dipole orientation versus the orientation-optimized bound; the bound with the device's keep-out gap versus a smaller gap.
4. **Report more than one metric, because a device close on one can be far on another.** Q versus efficiency in antennas; for us, Purcell versus bandwidth (Q), or radiative versus total LDOS for lossy materials.
5. **Put measured devices on the same chart with error bars.** Capek shows one fabricated prototype with a 2σ interval. The atlas should mark simulated, re-simulated and measured values with different symbols.
6. **Accept heterogeneous reporting and say so.** Sievenpiper used data as published. Presutti notes some metalenses "do not disclose the exact field profile at the focal plane". The atlas will meet unknown dipole orientations, unstated regions and mixed figures of merit (brightness versus LDOS). A column for "re-simulated by us: yes/no" handles this honestly.
7. **Expect two kinds of conclusion.** "The best devices sit near the bound" (Sievenpiper, Latypov, the nanorods) caps hype. "There is 100× headroom" (Zhao 2020, the reflector) directs effort. Both are publishable results.
8. **Decompose the gap.** The PV field does this. Polman et al., Science 352, aad4424 (2016), sort 16 record cells into classes above 75%, 50–75% and below 50% of the Shockley–Queisser limit, and attribute the shortfall to light management versus carrier management. From abstract only, 0.8. The nanorod paper assigns its 1.5–2.6× gap to polydispersity. For the atlas, the natural split is: bound → best inverse design on the same region → the published design → the measured device.

---

## 4. Search log

Scratch files: `/tmp/scratch/devb/`. They contain `s2/*.json` (forward citations), `src/<arXiv id>/` (LaTeX and PDF text), `axlog.txt` and `oalog.txt`.

### 4a. Forward-citation walks (Semantic Scholar `/graph/v1/paper/arXiv:ID/citations`)

New today:

| Seed | Citers | Hits opened |
|---|---:|---|
| 1503.03781 Miller OE 2016 | 155 | 1510.01768, 2105.01175 (full); abstracts of 2504.14901, 2502.19352, 2310.02811, 2304.07253, OME "mine the gap", ACS AMI 2023 nanorods, 1909.10800, ACS Photonics 2020 nanovolume, OL 2018 mid-IR, Koenderink "Single-photon nanoantennas", EuCAP 2020 feasibility |
| 2005.05374 Yao | 5 | none relevant |
| 2008.13241 Zhao mode volume | 7 | 2108.01681 Albrechtsen (grep: no bound comparison) |
| 2002.00521 Kuang Optica | 33 | 2105.01175 (already), 2112.10475 (grep: 2D plasmonic detectors, no device table) |

Reused from the 3D review's Semantic Scholar pulls (fetched earlier today) and re-screened by title for this question:

| Seed | Citers | Hits opened |
|---|---:|---|
| 2008.08168 | 33 | 2007.12344 Chakravarthi (grep: no bound comparison), 2105.01175 |
| 2504.10469 | 6 | 2604.20497 inductors (full) |
| 2209.08668 | 22 | 2409.20351 (abstract) |
| 2109.05667 | 6 | none relevant |
| 2303.17691 | 8 | none relevant |
| 2008.13325 | 52 | 2604.20497, 2604.28058 (abstract), 2208.05533 via arXiv search |
| 2605.24738 | 8 | Worland et al. Nano Lett. 2026 (abstract via OpenAlex), 2608.26633 (abstract) |

- Semantic Scholar title search for three antenna papers failed on 429s after four backoff retries each. I used web search instead.
- OpenAlex citation walks were not repeated today. The 3D review's OpenAlex union of 147 citers was not re-screened for this question.

### 4b. arXiv API searches (`export.arxiv.org/api/query`, relevance order, top 8–15 screened)

Format: query → total hits. Relevant hits are named.

- ti:"achromatic metalens" AND ti:limits → 1 (2001.10899)
- ti:spaceplates AND ti:bandwidth → 1 (2201.11340)
- ti:efficiency AND ti:limit AND ti:metalenses → 1 (2303.00726)
- ti:"achromatic flat lens" → 2 (none relevant)
- ti:thickness AND ti:bound AND ti:metalenses → 1 (2205.09366)
- ti:"maximal spontaneous photon emission" → 1 (1901.06593)
- abs:"fundamental limit" AND abs:fabricated AND abs:compare → 11 (none relevant)
- abs:"upper bound" AND abs:"experimentally demonstrated" AND abs:nanophotonic → 0
- abs:"of the fundamental limit" AND abs:Purcell → 10 (2008.08168, 2109.05667, already known)
- abs:"fundamental limits" AND abs:"existing devices" → 1 (none relevant)
- abs:"fundamental bound" AND abs:"state-of-the-art" AND abs:photonic → 0
- abs:bounds AND abs:"published designs" → 2 (none relevant)
- abs:"physical bounds" AND abs:"measured" AND abs:antennas → 1 (none relevant)
- abs:limits AND abs:survey AND abs:"small antennas" → 0
- abs:"fundamental limits" AND abs:nanoantennas AND abs:fluorescence → 0
- abs:bounds AND abs:"existing designs" AND abs:photonic → 4 (2208.05533, 2311.13592, 2604.04390)
- abs:limits AND abs:"reported designs" → 14 (none relevant)
- abs:"fundamental limit" AND abs:"grating coupler" → 0
- abs:bound AND abs:"mode converter" AND abs:footprint → 0
- abs:"performance bounds" AND abs:"inverse design" AND abs:experimental → 0
- abs:headroom AND abs:photonic → 4 (none relevant)
- abs:"physical bounds" AND abs:benchmark AND abs:electromagnetic → 0
- abs:"fundamental limits" AND abs:"selective thermal emitter" → 0
- abs:bound AND abs:Purcell AND abs:dielectric → 6 (none compare devices to bounds)
- abs:"mode volume" AND abs:bound AND abs:dielectric → 7 (2008.13241)
- abs:"fundamental bounds" AND abs:metasurface AND abs:efficiency → 1 (none relevant)

The arXiv API matches words exactly, so recall is low. Three queries returned empty on the first try and were re-run.

### 4c. OpenAlex keyword searches (title and abstract, from 2008, top 15 screened)

- fabricated devices compared to fundamental upper bound photonic fraction of limit → 4,439 (none relevant)
- experimental nanoantenna Purcell enhancement compared with fundamental limit bound → 629 (Koenderink 2017 perspective; 1503.03781)
- surface-enhanced Raman scattering experiments approach fundamental limit bound comparison → 14,873 (none relevant)
- near-field radiative heat transfer experiments compared to fundamental limits bound → failed (shared-IP budget notice), not retried
- DOI lookup 10.1021/acs.nanolett.6c03845 → Worland et al. abstract

### 4d. Web searches

1. nanophotonic devices compared against fundamental upper bounds fraction of the bound published experimental designs survey (extended). No survey found. This is consistent with the novelty claim.
2. Sievenpiper "Experimental validation of performance limits ..." (standard). Bibliographic data and abstract; led to Shahpari, Thiel, Lewis 2014.
3. Capek Jelinek "Optimal planar electric dipole antennas" (standard). Led to arXiv 1808.10755, read in full.
4. Gustafsson Sohl Kristensson "Illustrations of new physical bounds ..." (standard). Abstract only.
5. Presutti Monticone "Focusing on bandwidth" (standard). Led to 2001.10899, read.
6. Polman et al. "Photovoltaic materials: present efficiencies ..." (standard). Abstract and class thresholds.
7. "how close" published nanophotonic devices fundamental limits benchmark ... Purcell 2024 2025 (extended). Nothing new beyond Albrechtsen and Yao.
8. microwave absorbers comparison table "Rozanov limit" (standard). Single-paper uses of the Rozanov ratio only. No survey table found.
9. Miller "fundamental limit for optical components" / "how complicated must an optical component be" (standard). No device comparison found.
10. Pfeiffer "Fundamental efficiency limits for small metallic antennas" (standard). Led to Latypov 2604.26980.
11. Best Hanna "A performance comparison of fundamental small-antenna designs" (standard). Abstract only.
12. Miller "Why optics needs thickness" (standard). No device comparison found.
13. Gustafsson Sohl Kristensson 2007 Proc. R. Soc. A (standard). Abstract excerpt only.
14. Light trapping reviews against the Lambertian 4n² limit (standard). Leads only: Massiot et al., Nat. Energy 2020 (ultrathin cells against light-trapping models), Mokkapati & Catchpole JAP 2012, Ingenito et al. ACS Photonics 2014.

### 4e. Full texts opened (arXiv LaTeX or PDF text, grepped and read in the cited sections)

1510.01768, 2105.01175, 2604.20497, 2008.13241, 2304.07253, 2605.24738, 2109.05667, 1808.10755, 2001.10899, 2201.11340, 2303.00726, 1901.06593, 2208.05533, 2308.08698, 1905.09213, 1503.03781, 2005.05374, 1909.00202, 1805.02140, 1903.07968, 2108.01681, 2007.12344, 2112.10475, 1801.06715.

### 4f. Not covered

- **Full text not read:** Sievenpiper 2012, Hanna & Best 2010, Gustafsson 2007 and 2009, Shahpari 2014, Polman 2016, Massiot 2020, Engelberg & Levy 2021 ("Achromatic flat lens performance limits"), Worland 2026, Morrison 2026, Li & Hsu 2024 (read only through the tutorial).
- **Fields searched only lightly:** radar absorbers against Rozanov, thermal emitters, solar absorbers, grating couplers, mode converters. Single-device "close to the Rozanov limit" claims exist (an mm-wave absorber at 12.7 µm against a 7.6 µm minimum, arXiv 1606.00483, from search summary). No survey table was found.
- **Not walked:** forward citations of 1808.10755 (Capek) and of 2604.20497 (inductors). These are the two most likely places for a newer atlas-style paper. Do this before submission.
- **Not searched:** Google Scholar directly; IEEE Xplore full text.
