# Problem construction and bound copied verbatim from PhysicalBounds.jl
# paper/mode-converter.jl (commit d211344); plotting and BSON removed.
using Pkg
Pkg.activate(joinpath(@__DIR__, "env"))
using Random, LinearAlgebra
using PhysicalBounds, WaveOperators
using JuMP, SCS, COSMO

which = ARGS[1]   # "dump", "heuristic", "scs", "cosmo"
outdir = ARGS[2]

n = 60
width, height = 1.6, 1
k = 2π
g = Grid(height, width, 1/n, k)
contrast = 10
waveguide = Slab(height/2, height/4)
set_contrast!(g, waveguide, contrast)
mode_input_position = 0
mode_number = 1
input_line = VerticalLine(mode_input_position)
mode = add_mode!(g, input_line, mode_number)
d_height = height/3
d_width = height/3
x_pos = height/2 - d_height/2
y_pos = width/2 - d_width/2
design_region = Rectangle((x_pos, y_pos), (d_height, d_width))
designidx = getindices(g, design_region)
set_contrast!(g, design_region, contrast)
target_line = VerticalLine(width)
g_functions = generate_G(g, design_region, target_line)
modes = compute_modes(g, target_line)
output_mode = 2
c = modes.vectors[:, output_mode]
@. c *= sqrt(1 + g.contrast[:,end])
normalize!(c)
@. g_functions.b_target *= sqrt(1 + g.contrast[:,end])
g_functions.G_target .= Diagonal(sqrt.(1 .+ g.contrast[:,end])) * g_functions.G_target

if which == "dump"
    for (nm, A) in [("Gd", g_functions.G_design), ("Gt", g_functions.G_target),
                    ("bd", g_functions.b_design), ("bt", g_functions.b_target), ("c", c)]
        open(joinpath(outdir, nm * ".bin"), "w") do io
            write(io, Int64(size(A,1)), Int64(size(A,2)))
            write(io, ComplexF64.(A))
        end
    end
    println("dims ", size(g.contrast), " design ", length(designidx))
elseif which == "heuristic"
    Random.seed!(0)
    θ₀ = rand(length(designidx))
    t = @elapsed fstar, θstar = heuristic_solve(LBFGS, g_functions, 100*c; θ₀, λ=0.0, factr=1e7, maxiter=500, maxfun=1000, iprint=-1)
    design = deepcopy(g)
    design.contrast[designidx] .*= θstar
    sol_design = WaveOperators.solve(design)
    target_x = @. (sol_design[:, end] * sqrt(1 + g.contrast[:,end]))
    f1 = abs(dot(target_x, c))^2 / sum(x -> abs(x)^2, target_x)
    println("HEURISTIC purity=$f1 fstar=$fstar time=$t")
    open(joinpath(outdir, "theta_purity.txt"), "w") do io
        for v in θstar; println(io, repr(v)); end
    end
else
    P, Q, A = PhysicalBounds.construct_matrices(g_functions, c)
    Av = vcat(A, [Q])
    b = vcat(zeros(length(A)), [1.0])
    ineq = vcat(trues(length(A)), [false])
    opt = which == "scs" ? SCS.Optimizer() : COSMO.Optimizer()
    t = @elapsed model, X = PhysicalBounds.primal_problem_solve(-P, Av, b; ineq, optimizer=opt)
    println(solution_summary(model))
    println("BOUND solver=$which purity_bound=$(-objective_value(model)) dual_obj=$(-dual_objective_value(model)) status=$(termination_status(model)) time=$t")
end
