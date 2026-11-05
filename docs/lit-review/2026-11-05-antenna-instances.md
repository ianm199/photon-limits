# Dielectric nanoantenna instances for a certified LDOS bound

Date: 2026-11-05. Reading only. No compute was run.

Purpose: find exact, quotable instance specifications so an SDP upper bound on the decay-rate (LDOS) enhancement of a point dipole can be computed for the same instance and compared with the published numbers.

## Tags used for every item

- **Observed**: read in the paper text or SI (arXiv PDF, quoted).
- **Observed (figure)**: read off a plotted figure or figure label. Values are approximate.
- **Not stated**: the paper and SI do not say.
- **From abstract only**: I saw only the abstract or a search summary of it.
- **From memory**: general knowledge, not read in any source here. Treat as a hint to verify.

## What I could and could not open

- Mignuzzi arXiv 1809.05514 v3 (8 Mar 2019): full text read. Text was extracted from the PDF, and Fig. 3 and Fig. 4 were viewed as images.
- Mignuzzi v1 and v2 were downloaded. They have the same five pages and no appended SI.
- The Mignuzzi SI (derivation of Eq. 2, analytic arg[f], Born-approximation optimization) was not reachable. The ACS SI link returned 403 and the Exeter open-access copy returned an empty page. The arXiv v3 text cites "Methods", but no Methods section is in the PDF. So the FDTD mesh, domain size, boundary conditions, pixel size, step size and iteration count for the 708 and 800 designs are all **Not stated** in what I read.
- Vidal arXiv 2310.07309 v2 (8 Feb 2024): full text and the appended SI (pages 20-30) read. Figures 1, 2 and 3 were viewed as images.
- Brûlé et al. arXiv 2201.01734 v2: full main text read.
- Chao et al. arXiv 2209.08668: skimmed for the bound set-up only.
- Regmi et al. (Nano Lett. 2016): HAL and ACS pages were bot-blocked. Only a search summary of the abstract was seen.

---

## 1. Mignuzzi et al., Nano Lett. 19, 1613 (2019), arXiv 1809.05514

Title: "Nanoscale design of the local density of optical states". Authors: Mignuzzi, Vezzoli, Horsley, Barnes, Maier, Sapienza. DOI 10.1021/acs.nanolett.8b04515.

### Correction to the brief

The two numbers belong to two different structures. 708 is a GaP nanodisk with a hand-drawn double hole. About 800 is the iterated ring-like design. They peak at different wavelengths (see below).

### Wavelengths

- Disk and iterated designs, **Observed**. Fig. 3 caption: "excited by a dipole (λ = 700 nm) in its center at mid-height, surrounded by vacuum."
- Fig. 4 designs, **Observed**. Caption: "optimized for a wavelength of 700 nm."
- Parallel-plate test, **Observed**. Fig. 2 caption: "for a perpendicular dipole (λ0 = 800 nm) in the middle of the air gap."
- Peak wavelengths, **Observed (figure)**. In Fig. 3b the perforated disk (yellow) peaks near 640 nm. The iterated design (black) peaks near 705 nm. The full disk (blue) peaks near 700 nm. Text: "the decay rate enhancement is peaked at ∼ 700 nm, and is never larger than ∼ 2 times."
- The text says "The blue-shift of the resonance is due to a lower effective refractive index." This explains why the perforated disk peaks below 700 nm.

### Material

- **Observed**. Text: "gallium phosphide (GaP) dielectric nanodisk" and "for air (εr = 1) and GaP (εr ∼ 10), using a threshold of εr = 5.5". The epsilon glyph was lost in text extraction and restored here.
- **Observed**. Text: "In the following we will assume the environment is composed by dielectrics with εr real, i.e. without ohmic losses."
- No n + ik value and no source for the GaP permittivity is given. **Not stated**.
- From memory: GaP has n of roughly 3.2 near 700 nm, so ε is about 10 with negligible absorption. Verify before use. The paper's own number is ε ∼ 10.

### Design region

- Disk, **Observed**. Fig. 3 caption: "GaP nanodisk resonator (440 nm diameter, 50 nm height)". At 700 nm this is 0.63 λ across and 0.071 λ thick.
- Perforated disk, **Observed**. Text: "the red double-hole region between the dotted lines in Fig. 3a, is removed" and "In our design the double-hole is bridged via a nanogap of 8 nm, which is feasible with He focused ion beam drilling [34]."
- Iterated design, **Observed (figure)**. The inset in Fig. 3b labels the black design 530 nm wide and the yellow design 440 nm wide. At 700 nm, 530 nm is 0.76 λ. Text: "a GaP slab is transformed into a closed ring-like structure, shown in black in the inset of Fig. 3b."
- The starting region for the iterated single-dipole design is **Not stated** in the text. The disk footprint is the natural reading, but this is my inference.
- Fig. 4 designs, **Observed**. Text: "gradually changing the dielectric constant of an infinite 50 nm thick slab of GaP, within a region of 1 × 1 µm2". That is 1.43 λ square and 0.071 λ thick.
- Optimization variable, **Observed**. Text: "for each step the permittivity ε is gradually changed by an infinitesimal amount ±δε, depending on whether Im[f] is positive or negative". The result is converted to binary: "The graded index resulting from the optimization is then converted to a binary index, for air (εr = 1) and GaP (εr ∼ 10), using a threshold of εr = 5.5". Also: "In particular, the structure is planarized using the index profile at mid-height of the slab." So the final designs are prismatic (extruded) over 50 nm.
- Pixel size, step size δε, iteration count: **Not stated**.

### Background and substrate

- Vacuum, no substrate, **Observed**. Fig. 3 caption: "surrounded by vacuum." Fig. 1a sketch: "Sketch of an emitter in vacuum in the proximity of a dielectric structure".
- Fig. 4 says "infinite 50 nm thick slab of GaP" as the starting point. The background there is not stated explicitly. Vacuum is implied by the method section but not spelled out. Treat as **Not stated**.

### Emitter

- Position, **Observed**. "a dipole at the center of the disk, at half its height" and "in its center at mid-height".
- Orientation for Fig. 3 designs, **Not stated** in the text. In Fig. 3a the drawn dipole arrow lies in the plane of the slab, along the axis that crosses the slit (**Observed (figure)**). The text calls it only "an electric dipole". Treat in-plane as an assumption.
- Fig. 4 sources, **Observed**: a circular dipole, a quadrupole, and three coherent dipoles "at a distance of 400 nm from each other". These are not single dipoles.
- Parallel-plate test, **Observed**: "oriented perpendicular to the interfaces", "εr = 1 at the dipole position and εr = 10 within the dielectric plates", gap width 32 nm in the field maps.
- Keep-out region: the structure itself leaves an 8 nm air slit around the dipole. No separate keep-out radius is stated. The permittivity at the dipole point is 1 ("εr = 1 at the dipole position" in the plate test).

### Figure of merit

- **Observed**. Eq. 1: "ρp/ρ0 = γ/γ0 = 1 + (6π ε0)/(|d|² k³) Im{d* · Es(rd)}".
- **Observed**. "ρ0 and γ0 are the free space LDOS and radiative decay rate respectively." So the normalization is the same dipole in vacuum.
- **Observed**. "The total decay rate considered is therefore only radiative." The material is lossless, so total and radiative decay rates are equal.
- **Observed**. Eq. 2 (volume form): "γ/γ0 = 1 + (6π ε0)/(|d|² k³) Im ∫V d³r (εr(r) − 1) E_d*(r) · E(r)".
- The 708 and 800 values are peak values of a single-frequency curve (Fig. 3b y-axis "Decay rate enh. γ/γ0"). They are not bandwidth-averaged. The paper says the mode "retains a Q of ∼ 10".
- Fig. 4 reports radiated power P/P0 for non-point sources. Do not mix these with the single-dipole numbers.

### Numerical method

- **Observed**. "We numerically calculate f(r) and the decay rate, as prescribed by Eq.2, using FDTD." This sentence is in the parallel-plate paragraph.
- **Observed**. Binary threshold: "found by FDTD by maximizing the value of the LDOS."
- Solver, mesh size, PML and run time for the disk and iterated designs: **Not stated** in the arXiv text. The SI may say.
- From memory: the 8 nm slit inside a 50 nm slab needs a fine mesh for FDTD. Brûlé et al. (below) note that decay rates in discretized dielectric structures depend strongly on the mesh. Treat 708 and 800 as having unknown numerical error.

### Reported values

| Item | Value | Tag |
|---|---|---|
| Full GaP disk peak | "never larger than ∼ 2 times" | Observed |
| Perforated disk | "the decay rate increases to γ/γ0 = 708" | Observed |
| Iterated ring-like design | "a further boost of γ/γ0 to ∼ 800" | Observed |
| Conclusion | "decay rate enhancements of 800 for an electric dipole in an improved Mie resonator" | Observed |
| Circular dipole (Fig. 4) | "a maximum of 280" | Observed |
| Quadrupole (Fig. 4) | "135" | Observed |
| Three coherent dipoles (Fig. 4) | "the radiated power increases by 680 times" | Observed |
| Prior art quoted | "a decay rate enhancement as high as ∼ 30 has been demonstrated [26, 27]" | Observed |

There are no measured values. This is a computational paper.

### Stated bound or comparison

- No quantitative bound is given. **Observed**. Text: "The decay rate could be further increased with a double-tip with a smaller gap or by increasing the index contrast."
- The paper says the designs are at a local optimum of a greedy phase-based procedure. It does not claim global optimality.

---

## 2. Vidal et al., Nano Lett. 24, 2437 (2024), arXiv 2310.07309

Title: "Fluorescence enhancement in topologically optimized gallium phosphide all-dielectric nanoantennas". DOI 10.1021/acs.nanolett.3c03773. The arXiv v2 PDF contains the main text and the SI.

### Wavelengths

- LDOS map, **Observed**. Fig. 1 caption: "(d) Map of the LDOS enhancement at λ = 650 nm for a 30 nm gap antenna with dipole emitter aligned along the gap."
- Dye, **Observed**. "Alexa Fluor 647 dyes, with excitation wavelength at 635 nm and emission at 670 nm, where GaP is transparent".
- Collection band, **Observed**. "The fluorescence emission in the 650 to 690 nm range is collected by the same microscope objective".
- Spectral plot, **Observed (figure)**. Fig. 1e shows the LDOS spectrum for a 6.5 nm gap over 530-730 nm. Fig. 1f spans 550-750 nm.

### Material

- GaP, **Observed**. SI: "The dielectric function of GaP was taken from Ref. 1." Ref. 1 is Aspnes and Studna, Phys. Rev. B 27, 985 (1983). No n + ik number is printed.
- Losses, **Observed**. SI: "as the wavelength of interest is sufficiently above the band gap, we neglected the ohmic losses in the antenna."
- Main text mentions "high losses due to an increase in the imaginary part of the refractive index" only as a possible fabrication effect.

### Design region

- Design dimensions, **Observed**. "Nanoantennas were designed with a range of gap sizes from 15 nm to 45 nm, with 660 nm x 510 nm dimensions." At 650 nm this is 1.02 λ by 0.78 λ.
- Shape, **Observed**. "shaped like the infinity symbol, with a bowtie-shaped nanogap at its center".
- Base design, **Observed**. "we base the nanoantenna design on the one from Ref. 29 i.e. 50 nm thick, 550 nm long and 10 nm gap size." Ref. 29 is Mignuzzi. Note two small mismatches with Mignuzzi: the figure label there says 530 nm, and the text gap there is 8 nm.
- Simulated geometry, **Observed**. SI: "created by importing the two-dimensional cross-section from a scanning electron micrograph (SEM) and raising it to a height of 50 nm. Antennas with different gap sizes were created by distorting the central region of the SEM to increase the gap size without affecting the other dimensions."
- Fabricated height, **Observed**. "heights of H = 63.9 ± 0.53 nm". SI Fig. S2 caption: "a 40 nm gap, 67 nm height". The simulation uses 50 nm, so there is a 14 nm height mismatch with the sample.
- SEM sizes, **Observed**. SI Table S1 lists lengths 500-765 nm, widths 390-590 nm, gaps 15-45 nm for 11 antennas.
- The design is a bowtie-style two-tip gap. This is not a topology-optimization run in this paper. The paper takes the Mignuzzi shape and scales it.

### Background and substrate

- **Observed**. SI: "We have considered an overall average background refractive index nb = 1.41 to account for both the glass substrate and surrounding aqueous solution."
- So the simulation is a free-standing GaP slab in a uniform medium of index 1.41. This is a homogeneous background and it is a clean match for a bound calculation.
- Real sample, **Observed**. "a GaP film is deposited on a glass substrate" and "immersed in a buffer solution of Alexa Fluor 647". Substrate and water indices are not printed.

### Emitter

- **Observed**. SI: "For this calculation, the emitter is placed at the centre of the gap, aligned along the gap."
- Main text: "a dipole emitter with 8% quantum yield aligned in the centre of the nanogap".
- Height of the emitter above the substrate: **Not stated**. Mid-height of the 50 nm slab is the natural reading but I did not see it written.
- Keep-out: none stated. The emitter sits in the open gap.
- Experimentally the molecules diffuse. The paper says "individual molecules might be unable to access the centre of the smaller nanogap".

### Figure of merit

This is where care is needed. The headline numbers are fluorescence brightness, not LDOS.

- **Observed**. SI Eq. 5 and Eq. 6, low-intensity regime: "E ≈ γ P F / (1 − η0 + η0 P)". Here P is the Purcell (LDOS) factor, F the excitation-intensity enhancement, γ the collection-efficiency modification, and η0 the intrinsic quantum yield (8% here).
- **Observed**. "The enhancement factors of local density of optical states (LDOS), for different combinations of locations of the emitter, were evaluated by performing separate simulations with an electric dipole source for each combination, and obtaining the Purcell factor P."
- Normalization of the LDOS plots: **Not stated**. Fig. 3 caption says only "the reference quantum yield of the emitter in homogeneous environment". The natural reference is the same dipole in the n = 1.41 medium, but this is my inference.
- My arithmetic, not the paper's: with η0 = 0.08 and P about 15 (30 nm gap), the denominator is 0.92 + 0.08 × 15 = 2.12. A brightness of about 70 then needs γF of about 10. So the brightness number cannot be converted to P without F and γ.

### Numerical method

- **Observed**. "We performed electrodynamic simulations using Lumerical, a commercial finite difference time domain (FDTD) solver." Ref. 47 is Ansys Lumerical FDTD, Release 2021 R1.3.
- Mesh, PML, domain size, source type: **Not stated** in the main text or SI pages I read.

### Reported values

| Item | Value | Tag |
|---|---|---|
| Measured average brightness enhancement | "an average of 63-fold fluorescence brightness enhancement with a maximum of 93-fold for dye molecules in nanogaps between 20 nm and 50 nm" | Observed (abstract) |
| Best single antenna | marker near 94 at a 20 nm gap in Fig. 2d | Observed (figure) |
| Typical 30 nm gap sample | SI Table S2: "Enhancement 72.4", "Volume (zL) 235" | Observed |
| Simulated brightness curve | "The solid line in Figure 2d deduced from the numerical simulations without any free parameter shows a remarkable agreement with the experimental data." The curve is about 100 at 20 nm and about 25 at 45 nm | Observed (figure) |
| Simulated LDOS, 30 nm gap, 650 nm | colorbar of Fig. 1d runs 0 to 15, so the peak in the gap is about 15 | Observed (figure) |
| Simulated LDOS, 6.5 nm gap | Fig. 1e spectrum runs from about 36 to about 64, peak near 650 nm | Observed (figure) |
| Simulated LDOS vs gap | "LDOS enhancement factors exceeding 40-fold are predicted for nanogap sizes below 10 nm (Figure 1f)". Fig. 1f colorbar runs 4 to 80 | Observed |
| Scaling | "the LDOS enhancement in the gap decays inversely proportional to the gap size as seen from simulations" | Observed |
| Predicted brightness limit | "predict enhancement factors exceeding 1000-fold for all-dielectric GaP nanoantennas, albeit for emitters with quantum yields below 2% and gap sizes below 10 nm" | Observed |
| Measurement uncertainty | "The error in brightness enhancement measurements is 20%" | Observed |

Design and measured values differ in height (50 nm simulated against 64-67 nm fabricated), in lateral size (SI Fig. S4 says fabricated parts have "10% smaller lateral dimensions" than the optimum) and in gap (design 15-45 nm).

### Stated bound or comparison

- No upper bound is quoted. The "1000-fold" statement is a simulation extrapolation for low quantum yield, not a bound.
- Comparison to other antennas at 30 nm gaps (silicon dimer, gold antenna-in-box) is in Fig. 3a.

---

## 3. Second comparators

### 3a. Brûlé, Wiecha, Cuche, Paillard, Colas des Francs, Opt. Express (2022), arXiv 2201.01734

Title: "Magnetic and electric Purcell factor control through geometry optimization of high index dielectric nanostructures". This paper is open and has a stated region size. It also uses the Mignuzzi Im[f] picture to explain its results. It is a planar silicon design, not 3D free-form, and it sits on a substrate.

Instance, all **Observed**:

- Emitter wavelength: "λe = 610 nm" for the electric dipole transition.
- Design region: "N = 300, 400, 500, and 600 Si nanopillars (each 20 nm × 20 nm × 100 nm) lying on a SiO2 substrate (n2 = 1.5) in an area limited to 1.68 × 1.68 µm2. The surrounding medium is air." At 610 nm this is 2.75 λ square and 0.16 λ thick.
- Grid: "20 × 20 nm2 discretized grid of the 1.68 × 1.68 µm2 plane, core emitter positions excluded (i.e. 85² − 5 = 7220 possible positions)". The extracted text shows "852 − 5", which I read as 85² − 5.
- Emitter: "The core consists in a Gd2O3:Eu3+ matrix of 100 nm height and 50 nm diameter (optical index n1 = 1.8)". The emitter is "situated at the center of the core r0 = [0, 0, 50] nm and oriented either along or perpendicular to the substrate". So the emitter is at mid-height of the 100 nm layer, inside a fixed 50 nm core that acts as a keep-out.
- Silicon index: "taken from" Edwards, Handbook of Optical Constants of Solids (Palik). No number printed. From memory, Si at 610 nm has n near 3.9 and k near 0.02, so it is slightly lossy.
- Method: Green Dyadic Method (pyGDM), "the cubic mesh size has been limited to 20 nm". Error estimate: "of the order of 5% for the electric Purcell factor but up to 30-50% for magnetic Purcell factor". Optimizer: differential evolution, 64 individuals.
- Figure of merit: Γe/Γ0 with Eq. 1 "Γe/Γ0 = 1 + (6π ε0)/(k0³|d|²) Im{d · Es(rd)}". Γ0 is the free-space rate. Whether the 1.8 core is included in Γ0 is **Not stated**.
- Result: "The optimized structure leads to an in-plane electric Purcell factor Γe∥/Γ0 ≃ 227." Geometry: "A bowtie aperture antenna is formed and circular rings also appear."
- Magnetic result, for context: Γm⊥/Γ0 = 1010 after "Nit = 29404 iterations". Later FEM studies reach about 1940.
- No bound is stated.

Fit as a comparator: moderate. It has the cleanest stated region size and discretization. It needs a substrate, a fixed 1.8 core and lossy Si, so it is not a homogeneous-background problem.

### 3b. Regmi et al., Nano Lett. 16, 5143 (2016)

**From abstract only**, through a search summary: a silicon dimer antenna with a 20 nm nanogap gave "270-fold" fluorescence enhancement in a volume "of about λ³/1800". This is brightness from FCS, not LDOS, and I did not obtain region dimensions. It is a pointer, not an instance.

### 3c. Bound context: Chao, Strekha, Kuate Defo, Molesky, Rodriguez, Nanophotonics 12, 549 (2023), arXiv 2209.08668

This is the closest published bound for the same quantity, so it shows what inputs a fair comparison needs.

- **Observed**. The bounds depend on "the bandwidth, material susceptibility, and device footprint, with no assumptions on geometry".
- **Observed**. Single-frequency LDOS can diverge. Text: "the maximum LDOS achievable in a structured medium is known to grow indefinitively in the single-frequency limit of ∆ωsrc → 0." A finite source bandwidth and "a minimum vacuum gap d between source and medium" remove the divergence.
- **Observed**. Normalization: "ρsca normalized by the single-frequency vacuum dipole radiation ρ0 ≡ ρvac (ω0)".
- **Observed**. Calculations are 2D (TM and TE) with lossless medium and χ = 4 in Fig. 1. They are not 3D.
- **Observed**. Against topology-optimized designs: "bounds and designs often coming within an order of magnitude of each other".
- So a 3D bound for the Mignuzzi instance would be new. No published bound for the 708 or 800 designs was found.

---

## Recommended first instance

### Pick: Mignuzzi, iterated GaP design, vacuum, lossless

Why this one:

- It is already a homogeneous background (vacuum). No substrate to drop.
- The permittivity is a single real number (ε ≈ 10). No dispersion data is needed.
- The dipole is a single electric dipole at the centre, at mid-height.
- The figure of merit is exactly the vacuum-normalized Purcell factor in Eq. 1, with no quantum-yield, excitation or collection factors.
- The slab is thin (50 nm = 0.071 λ), so the 3D bound on a slab region is a modest problem.

### Concrete instance for the bound

| Quantity | Value | Source tag |
|---|---|---|
| Background | vacuum, ε = 1 | Observed |
| Material contrast | ε = 10, lossless (binary designs, so ε in {1, 10}) | Observed |
| Wavelength | 700 nm for the design. Also evaluate at about 640 nm and 705 nm, the peaks of the 708 and 800 curves | Observed / Observed (figure) |
| Design region | prism of 50 nm thickness, centred on the dipole in z (±25 nm), lateral square 1 × 1 µm² | Observed for Fig. 4. Assumed for the 800 design |
| Dipole | electric, at the centre, mid-height, in-plane along the slit axis | Observed position. Orientation is an assumption from Fig. 3a |
| Keep-out | air within about 4 nm of the dipole (half of the 8 nm slit) | Inferred |
| Targets | 708 (perforated disk, about 640 nm) and about 800 (iterated, about 705 nm) | Observed |
| Lateral sizes in wavelengths | disk 0.63 λ, iterated design 0.76 λ, Fig. 4 region 1.43 λ | Observed / Observed (figure) |

A smaller second run with a 440 nm disk region (the Fig. 3 disk footprint) tests the case where the optimization started from the disk.

### Simplifications needed

- None for the background. Vacuum is already the paper's background.
- Restrict the bound's design region to the 50 nm slab. A bound over the slab is valid for every fill of that slab, including the paper's extruded designs. A full 3D box would give a looser bound and would be an unfair comparison.
- Use a lossless ε = 10. The paper does the same.
- Evaluate the bound at each design's own peak wavelength, since each number is a single-frequency peak.
- Vidal's instance is the natural second run: GaP slab 50 nm thick in a uniform n = 1.41 medium, 660 × 510 nm region, 650 nm, dipole at the centre along the gap, gap 30 nm. It drops the glass and water interface exactly as the authors did. Its LDOS targets (about 15 at 30 nm, about 64 at 6.5 nm) come from figure reading only, and their normalization is not stated. Use it as a sanity check, not as the headline.

### What would make the comparison unfair

- **Region mismatch.** The size of the starting region for the 800 design is not in the text. A bound over 1 × 1 µm² against a design that used a 530 nm footprint overstates the gap. Run both regions and report both.
- **Keep-out gap.** Chao et al. show single-frequency bounds depend on the minimum vacuum gap d around the dipole. The Mignuzzi designs have an 8 nm slit. Choosing d much smaller than 4 nm inflates our bound. Report the bound as a function of d.
- **Bandwidth.** The designs have Q of about 10 and the numbers are peak values. A strictly monochromatic bound on a lossless medium can be far larger. Compare at the same single frequency and say so. Optionally also compute a Q = 10 bound.
- **Unknown solver error.** The FDTD mesh for the 8 nm slit is not stated. Brûlé et al. warn that discretized decay rates are mesh-sensitive. The published 708 and 800 may be off by tens of percent. A bound near 800 would not be informative either way until the design is re-simulated.
- **Dipole orientation.** An in-plane dipole across the slit and an out-of-plane dipole give very different values. The text does not give the orientation.
- **Voxelization of the dipole.** A point dipole in a voxel grid with an 8 nm slit needs voxels of 4 nm or smaller. Coarser voxels change the keep-out and the bound.
- **Mixing figures of merit.** Vidal's 63-fold and 93-fold values are measured brightness including excitation and collection factors at 8% quantum yield. They are not LDOS and must not be set against an LDOS bound. Fig. 4 values (280, 135, 680) are for non-point sources.
- **Heuristic designs.** Both papers' designs are local optima from a greedy or scaled procedure. A bound above them is expected. The meaningful result is the size of the gap, not an agreement.

### Open items that would need the Mignuzzi SI

- FDTD software, mesh, PML and domain size.
- Pixel size, step size δε and iteration count of the Born-approximation optimization.
- The lateral region of the single-dipole iterated design and its dipole orientation.

The SI is at the ACS DOI page (10.1021/acs.nanolett.8b04515). It was blocked from this machine. Ian's Mac browser can likely fetch it.
