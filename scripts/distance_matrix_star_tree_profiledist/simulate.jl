using DrWatson
@quickactivate

using Accessors
using BioSequenceMappings
using Chain
using DataFrames
using Dates
using DelimitedFiles
using PottsEvolver
using ContinuousPotts
using TreeTools

family = "PF00072"
step_type = [:glauber, :gibbs]

# tree characteristics
# `n_repeats` branches of length k*τ, with k in 1:n_leaves_τ
τ = 0.05
n_leaves_τ = 20
n_repeats = 50

params = @strdict family τ n_leaves_τ n_repeats step_type

function simulate(params)
    @unpack family, folder = params
    potts = CP.load_model(; family=(family, "potts"))
    profile = CP.load_model(; family=(family, "profile"))

    # Build tree
    @unpack n_leaves_τ, n_repeats, τ = params
    tree = make_tree(n_leaves_τ, n_repeats, τ)
    newick = joinpath(folder, "tree.nwk")
    write_newick(newick, tree)

    # Tree distance matrix
    # tree_dmat = TreeTools.distance_matrix(tree)
    tree_dmat = map(branch_length, traversal(tree; root=false))
    writedlm(joinpath(folder, "tree.mat"), tree_dmat, " ")

    # initial sequences
    @unpack step_type = params
    Rpotts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
    @info "Sampling initial sequences..."
    t = @elapsed (initial_sequences = get_init_sequences(potts, Rpotts, step_type))
    @info "Done in $t seconds."

    for (i, s0) in enumerate(initial_sequences)
        @info "Root $i/$(length(initial_sequences))"
        subfolder = mkpath(joinpath(folder, "init_$i"))

        Rinit = sum(PottsEvolver.transition_rates(s0, potts, step_type))
        aln_init = Alignment([s0])
        aln_init.names[1] = "r=1_R=$(round(Rinit; sigdigits=5))" # alisim refers to this name
        write(joinpath(subfolder, "root.fasta"), aln_init)

        # Sampling + reconstruction with Potts
        @unpack evolution_parameters = params
        evolution_parameters = @set evolution_parameters.substitution_rate = Rpotts
        sequences = mcmc_sample(
            potts, tree, evolution_parameters; init=s0,
        ).leaf_sequences
        @info "Reconstructing optimal distances for Potts sequences..."
        t = @elapsed begin
            Dmat = reconstruct_profile(s0, map(AASequence, sequences), profile, step_type)
            Dmat = vec(Dmat)
        end
        @info "Done in $t seconds."
        write(joinpath(subfolder, "potts.fasta"), sequences)
        writedlm(joinpath(subfolder, "potts.dmat.profile"), Dmat)

        # Sampling + reconstruction with Profile
        Rprofile = CP.ref_families[family]["profile"]["av_sub_rate_model"]["aa"][string(step_type)]
        evolution_parameters = @set evolution_parameters.substitution_rate = Rprofile
        sequences = mcmc_sample(
            profile, tree, evolution_parameters; init=s0,
        ).leaf_sequences
        @info "Reconstructing optimal distances for profile sequences..."
        t = @elapsed begin
            Dmat = reconstruct_profile(s0, map(AASequence, sequences), profile, step_type)
            Dmat = vec(Dmat)
        end
        write(joinpath(subfolder, "profile.fasta"), sequences)
        writedlm(joinpath(subfolder, "profile.dmat.profile"), Dmat)
    end

    return folder
end
function make_tree(n_leaves_τ, n_repeats, τ)
    N = n_repeats*n_leaves_τ
    times = collect(Iterators.flatten([ones(n_repeats)*k*τ for k in 1:n_leaves_τ]))
    return TreeTools.Generate.star_tree(N, times)
end
function get_init_sequences(potts, R, step_type)
    parameters = SamplingParameters(;
        sampling_type=:continuous,
        step_type=step_type,
        substitution_rate=R,
        Teq=5,
        burnin=20,
    )
    sequences = mcmc_sample(
        potts, 100, parameters; init=:random_aa, alignment_output=false,
    ).sequences
    subrate(seq) = sum(PottsEvolver.transition_rates(seq, potts, step_type))
    sort!(sequences, by=subrate)
    return sequences[[5, 50, 95]] # 3 sequences
end

function reconstruct_profile(root, leaf_sequences, profile, step_type)
    Dmat, _ = CP.maximum_likelihood_distance([root], leaf_sequences, profile, step_type)
    return Dmat
end

for p in dict_list(params) # should only iterate on step_type
    @unpack step_type = p
    wsave(joinpath(folder, "parameters.yaml"), YamlWrapper(p))

    # output folder
    timestamp = string(today())
    _folname = "$(step_type)_$timestamp"
    folder = mkpath(datadir("simulated/phylogeny/distance_matrix_star_tree_profdist/", family, _folname))
    p["folder"] = folder

    # mcmc parameters
    Rpotts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
    evolution_parameters = SamplingParameters(;
        sampling_type=:continuous,
        step_type=step_type,
        substitution_rate=Rpotts,
    )
    p["evolution_parameters"] = evolution_parameters

    simulate(p)
end
