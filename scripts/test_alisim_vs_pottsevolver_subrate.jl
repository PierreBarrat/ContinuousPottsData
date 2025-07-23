using DrWatson
@quickactivate

using BioSequenceMappings
using Chain
using ContinuousPotts
using JLD2
using PottsEvolver
using StatsBase
using TreeTools

function get_initial_sequences(family, model, step_type, method)
    # get three initial sequences
    # one with average R, and two at the deciles

    # first get a set of sequences
    sequences = if method == :nat
        aln = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
        _M = min(2500, length(aln)) # subsample the natural alignment to gain time
        aln = BioSequenceMappings.subsample_random(aln, _M) # sample without replacement
        map(AASequence, aln)
    elseif method == :sample
        sp = SamplingParameters(;
            sampling_type=:discrete,
            Teq=100,
            burnin=1000,
        )
        mcmc_sample(
            model, 2500, sp;
            init=:random_aa, alignment_output=false, progress_meter=true
        )[1]
    else error()
    end
    # compute rates and sort
    Rvalues = map(x -> CP.unscaled_total_substitution_rate(x, model, step_type), sequences)
    idx = sortperm(Rvalues)
    Rvalues = Rvalues[idx]
    sequences = sequences[idx]
    # get sequences at different quantiles
    Rquantiles = quantile(Rvalues, [.1, .5, .9])
    init_sequences = []
    i = 1
    for (r, s) in zip(Rvalues, sequences)
        if r > Rquantiles[i]
            push!(init_sequences, s)
            i += 1
        end
        if length(init_sequences) == 3
            break
        end
    end

    return [
        ("low-rate", init_sequences[1]),
        ("med-rate", init_sequences[2]),
        ("high-rate", init_sequences[3]),
    ]
end

function generate_data(parameters)
    @unpack family, model, time_values, n_leaves = parameters
    model_graph = CP.load_model(; family=(family, model))
    initial_sequences = get_initial_sequences(family, model_graph, :glauber, :sample)
    (; L) = size(model_graph)

    folder = datadir("simulated/tests/test_alisim_vs_pottsevolver_subrate")

    for time in time_values
        time = round(time, sigdigits=3)
        subfolder = mkpath(joinpath(folder, "time=$(string(time))"))
        # star tree shared by potts and alisim
        tree = TreeTools.Generate.star_tree(n_leaves, time/2)
        newick = joinpath(subfolder, "tree.nwk")
        write_newick(newick, tree)

        # generate with alisim
        alisim_model = "LG+G4"
        CP.alisim(
            newick, alisim_model; L, out_directory=subfolder, prefix="alisim",
        )

        # generate with pottsevolver
        sp = SamplingParameters(;
            sampling_type=:continuous,
            step_type=:glauber,
            substitution_rate=CP.ref_families[family][model]["av_sub_rate_model"]["aa"]["glauber"],
        )
        for (label, init) in initial_sequences
            aln = mcmc_sample(model_graph, tree, 1, sp; init, alignment_output=true)[1]
            aln = aln.leaf_sequences
            write(joinpath(subfolder, "aln_$(label).fasta"), aln)
        end
    end

    return folder
end

function (@main)(ARGS)
    family = "PF00072"
    model = "potts"
    time_values = logrange(.001, .1, length=6) # should be short enough
    n_leaves = 1_000
    parameters = @strdict family model time_values n_leaves
    return generate_data(parameters)
end
