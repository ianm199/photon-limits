Hey — following up on our AI-agents-in-physics conversation. I took you up on it and have been running a small project with a fleet of coding agents. I'd love a sanity check from someone who actually knows the physics.

The project: compute certified performance bounds for photonic inverse-design problems (the Lagrange-dual / SDP relaxation bounds from the Angeris–Boyd, Rodriguez and Miller groups), using the GPU low-rank SDP solvers the optimization people built in the last two years (cuLoRADS, cuHALLaR). The Miller–Monticone tutorial from May lists SDP scaling as the main open problem, and as far as I can tell nobody in the bounds community has tried these solvers. Every bound we report is checked by an independent fp64 certifier, so a sloppy solver can loosen a bound but never fake one.

Where it stands:
- We reproduced the Stanford 2D mode-converter bound (Angeris, Diamandis, Vučković, Boyd, arXiv 2204.05243, Sec. 4.2). The paper reports 0.981. Their own SDP, solved to convergence, certifies at 0.979. The 0.981 comes from SCS stopping at its default 1e-4 tolerance.
- A cuLoRADS run on a cheap cloud L4 GPU certifies the same bound (0.97867) in 6 minutes. A CPU interior-point solver takes 19.

The finding I'd most like you to check: their code (PhysicalBounds.jl, `construct_matrices`) seems to put a factor of 2 on the excitation term in each local power constraint. With x = (y, α), it writes −b_i at both (i, end) and (end, i), so the constraint comes out as y_i² + y_i(Gy)_i − 2 b_i y_i α ≤ 0, where I think the physics gives coefficient 1. Their best design (purity 0.9659) satisfies all 800 constraints with coefficient 1 and violates 196 with coefficient 2, which suggests the coded SDP isn't a valid relaxation as written. Fixing it moves the bound only 0.979 → 0.9786, so the paper's conclusion stands. I don't want to email the authors until someone who knows this stuff says I'm reading it right.

Questions, most important first:
1. Is that factor of 2 a bug, or a convention we're missing?
2. If we can push these bounds to much larger 2D regions (around 100 λ², roughly 3× past the largest published) and eventually small 3D regions (about 6×6 µm of 220 nm SOI), would you or people you know care? Which problems would make it interesting: mode converters, Purcell/LDOS cavities, something else?
3. We reproduced Princeton's LDOS setup (arXiv 2504.10469) and certified the per-pixel SDP at 1λ: 4.5733 at Im χ = 1e-4. Their own code (dolphindes) gives 4.5955 there, just above ours as it should be. But their Fig. 2a point at 1λ reads about 4.37, below the certified optimum. We ran the public GCD with the notebook settings and never saw an indefinite dual matrix, so we do not know the cause. GCD must sit at or above the pixel dual (4.5733), so 4.37 cannot be a valid ceiling for the setup the paper states. Did that point use a different setting, such as a design square one pixel short? Is the script for Fig. 2a available?
4. The certificate needs a valid upper bound on ‖x‖² plus the constraint slacks (an auxiliary SDP gives R = 2300 for this problem). Is there a physical argument, from power or passivity, for a tighter bound on the excitation scale α? Every unit we shave off makes the certified bounds tighter.
5. Smaller ones, when you have time:
   - Their code weights the output column by √(1+contrast), while the paper's text describes a plain mode selector. With the weighting their best design scores 0.966; without it, 0.860. Is the weighting intended, and which figure should a bound target?
   - Grid convergence: a fixed design's simulated score moves about 3% between λ/60 and λ/120. Is there a standard way people report bounds given that, or is it usually ignored?
   - We added the per-pixel phase equality Im(conj(y_i) z_i) = 0, which Dalklint et al. (arXiv 2410.20375) and Gertler et al. also use. It tightens the certified bound from 0.9786 to 0.9771, closing 12% of the gap to the best design. Any reason the Stanford paper would have left it out?

Happy to send the full write-up with derivations and numbers. Even 20 minutes on the factor-of-2 question would help a lot.
