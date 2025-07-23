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
        potts = CP.load_model(; family=(family, "potts"))
        sp = SamplingParameters(;
            sampling_type=:discrete,
            Teq=1000,
            burnin=1000,
        )
        mcmc_sample(
            potts, 2500, sp;
            init=:random_aa, alignment_output=false, progress_meter=true
        )[1]
    else error()
    end
    # compute rates and sort
    model = CP.load_model(; family=(family, model))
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

function three_leaves_tree(time)
    tree = node2tree(TreeNode(; label="root"))
    for i in 1:3
        graft!(
            tree, TreeNode(; label="node$i"), root(tree);
            graft_on_leaf=true, time
        )
    end
    return tree
end

function remove_gapped_positions!(alignment)
    L, M = size(alignment)
    to_keep = collect(1:L)
    for seq in alignment, (i, a) in enumerate(seq)
        if alignment.alphabet(a) == '-'
            idx = findfirst(==(i), to_keep)
            !isnothing(idx) && deleteat!(to_keep, idx)
        end
    end
    alignment.data = alignment.data[to_keep, :]
    return setdiff(collect(1:L), to_keep) # removed positions
end

function generate_three_sequences_tree(family, input_parameters)
    @unpack outfolder, n_alignments = input_parameters

    time_values = collect(range(.05, .5, length=19))
    step_type = :glauber
    initseq_method = :sample

    # Av. substitution rate (Ω)
    # av_sub_rate = "av_sub_rate_nat" # means n_sub vs time will be slope L, but leads to underestimation of time (only makes sense if starting from nat ofc)
    av_sub_rate = "av_sub_rate_model" # means n_sub typically larger than time*L, which is normal since we start (slightly) out of eq (if starting from nat)

    model = ["potts", "profile"]
    model_graphs = Dict(m => CP.load_model(; family=(family, m)) for m in model)

    # Always using potts to pick the initial sequences - this way they're the same for both models
    @info "Picking initial sequences..."
    initial_sequences, _t, _ = @timed get_initial_sequences(
        family, "potts", step_type, initseq_method
    )
    @info "Done in $_t seconds."

    parameters = @strdict model initial_sequences time_values
    for params in dict_list(parameters)
        model = model_graphs[params["model"]]
        time = params["time_values"]
        init_label, init = params["initial_sequences"]

        # substitution rate
        substitution_rate = @chain CP.ref_families[family][params["model"]] begin
            _[av_sub_rate]
            _["aa"][string(step_type)]
        end

        # rate of initial sequence
        R = CP.unscaled_total_substitution_rate(init, model, step_type)/substitution_rate
        aln_init = Alignment([init], names=[R])

        # simulating
        tree = three_leaves_tree(time)
        sp = SamplingParameters(;
            sampling_type=:continuous,
            step_type,
            substitution_rate,
        )
        alignments = mcmc_sample(model, tree, n_alignments, sp; init, alignment_output=true)
        alignments = map(x -> x.leaf_sequences, alignments)
        foreach(remove_gapped_positions!, alignments)

        # saving
        savename_dict = Dict(
            "model" => params["model"],
            "init" => init_label,
            "time" => time,
        )
        savefolder = joinpath(outfolder, savename(savename_dict))
        mkpath(savefolder)
        write(joinpath(savefolder, "init.fasta"), aln_init)
        write(joinpath(savefolder, "tree.nwk"), tree)
        for (i, aln) in enumerate(alignments)
            write(joinpath(savefolder, "aln_$(i).fasta"), aln)
        end
    end
end

function (@main)(ARGS)
    n_alignments = 10
    families = ["PF00072"]
    @info "Running main of $(@__FILE__) with default families $families (cmd line args ignored)"
    for family in families
        parameters = Dict(
            "outfolder" => datadir("simulated/three_seqs_trees", family),
            "n_alignments" => n_alignments
        )
        generate_three_sequences_tree(family, parameters)
    end
end
