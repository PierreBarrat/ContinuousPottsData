#=
This does the following
- take a potts model and an equilibrium sample from it
- select a set of sequences with varied substitution rates
- starting with each as a root, simulate evolution along a relatively short tree
- use the resulting alignment to perform a model inference with iqtree
- compare the rates of the resulting model to the rates of the original model

The whole thing should be repeated many times for each root sequence.
=#

using DrWatson
@quickactivate "ContinuousPotts"

using DataFrames
using PottsEvolver
using ContinuousPotts
using TreeTools

family = "PF00072"
step_type = :glauber
aa_or_cod = "aa"
n_leaves = 64
τ = 0.1
total_height = log2(n_leaves)*τ

global_params = @strdict(family, step_type, aa_or_cod, total_height)
outfolder = mkpath(datadir(
    "simulated/phylogeny/iqtree_models_from_potts",
    savename(global_params, connector="--"),
))
wsave(joinpath(outfolder, "params.yaml"), CP.YamlWrapper(global_params))

#====================================#
############# Load model #############
#====================================#

potts = CP.load_model(; family=(family, "potts"))
L = size(potts).L
average_R_model = CP.ref_families[family]["potts"]["av_sub_rate_model"][aa_or_cod][string(step_type)]

#=========================================================#
#################### Initial sequences ####################
#=========================================================#

@info "Generating initial sequences..."
M_equilibrium = 300
params_eq = PottsEvolver.SamplingParameters(;
    sampling_type=:continuous,
    step_type,
    Teq=50,
    burnin=500,
    substitution_rate=average_R_model,
)
eq_sample = mcmc_sample(
    potts, M_equilibrium, params_eq;
    init=AASequence(L), alignment_output=false, progress_meter=true, verbose=1
).sequences

R_values = map(eq_sample) do seq
    CP.unscaled_total_substitution_rate(seq, potts, step_type) / average_R_model * L
end
perm_R = sortperm(R_values)
eq_sample = eq_sample[perm_R] # eq. sequences sorted by substitution rate
R_values = R_values[perm_R]

indices = [10, 50, 100, 150, 200, 250, 290]
initial_sequences = eq_sample[indices] # two extremes and two in middle
initial_sequences_R = R_values[indices]

@info "Writing initial sequences to $(joinpath(outfolder, "initial_sequences.fasta"))"
aln_init = Alignment(initial_sequences)
aln_init.names = map(enumerate(initial_sequences_R)) do (i, R) "$i - R=$R" end
write(joinpath(outfolder, "initial_sequences.fasta"), aln_init)


#============================================================#
##################### Simulate evolution #####################
#============================================================#


tree = TreeTools.Generate.balanced_binary_tree(n_leaves, τ) # height 6*τ
write(joinpath(outfolder, "tree.nwk"), tree)

repetitions = 25
params_evo = PottsEvolver.SamplingParameters(;
    sampling_type=:continuous,
    step_type,
    burnin=0, # we pick the root sequence manually,
    substitution_rate=average_R_model,
)

simulated_alignments = Dict()
for (i, s0) in enumerate(initial_sequences)
    out_folder_s0 = mkpath(joinpath(outfolder, "init_$i"))
    simulations = mcmc_sample(potts, tree, repetitions, params_evo; init=s0, )
    for (r, sim) in enumerate(simulations)
        aln_name = joinpath(out_folder_s0, "rep_$(r).fasta")
        write(aln_name, sim.leaf_sequences)
        simulated_alignments[(init=i, rep=r)] = aln_name
    end
end

#==============================================================================#
########################### Infer model with IQ-Tree ###########################
#==============================================================================#


inferred_models = map(enumerate(initial_sequences)) do (i, s0)
    map(1:repetitions) do r
        aln = simulated_alignments[(init=i, rep=r)]
        wdir = dirname(aln)
        prefix = "rep_$(r)/iqtree"
        iqtree_dir = mkpath(joinpath(wdir, dirname(prefix)))

        # I found LG+I+G4 most of the time, LG+I+R4 sometimes
        # in the latter case, branch lengths of the tree cannot be fixed
        # so I use the former
        cmd = [
            "iqtree2",
            "-s $(basename(aln))",
            "-m LG+I+G4", # "-m MF -mset LG",
            "-te",  "../tree.nwk", "-blfix",
            "-pre $prefix",
            # "-redo"
        ]
        cmd = Cmd(split(join(cmd, " ")))
        cmd = Cmd(cmd; dir=wdir, ignorestatus=true)
        run(cmd)

        # # regex below will match the line where says which model it found
        reg = r"To simulate .*\n\n--alisim .* -m \"(.*)\""
        iqtree_file = joinpath(iqtree_dir, "iqtree.iqtree")
        if isfile(iqtree_file)
            m = match(reg, join(readlines(iqtree_file), "\n"))
            m.captures[1]
        else
            missing
        end
    end
end

df = DataFrame(
    seqid = vcat([idx*ones(Int, repetitions) for idx in indices]...),
    R = vcat([R*ones(repetitions) for R in initial_sequences_R]...),
    LG_I_G4_model = vcat(inferred_models...)
)

output = Dict("eq_sample"=>eq_sample, "R_values"=>R_values, "params"=>global_params, "data"=>df)
wsave(joinpath(outfolder, "output.jld2"), output)
