using DrWatson
@quickactivate

using BioSequenceMappings
using ContinuousPotts
using PottsEvolver
using ProgressMeter
using StatsBase
using TreeTools
using YAML

"""
    balanced_four_taxon_tree(T, r)

Build a balanced 4-taxon rooted tree with topology ((A,B),(C,D)).
- `T`: total root-to-leaf depth
- `r`: fraction of T taken by the internal branch (root → ancestor)

Branch lengths: t_int = r*T (root to ancestor), t_ext = (1-r)*T (ancestor to leaf).
"""
function balanced_four_taxon_tree(T, r)
    t_int = r * T
    t_ext = (1 - r) * T

    tree = TreeTools.Generate.balanced_binary_tree(4)
    TreeTools.label!(tree, root(tree), "ABCD")
    TreeTools.label!(tree, tree.root.child[1], "AB")
    TreeTools.label!(tree, tree.root.child[2], "CD")
    TreeTools.label!(tree, tree.root.child[1].child[1], "A")
    TreeTools.label!(tree, tree.root.child[1].child[2], "B")
    TreeTools.label!(tree, tree.root.child[2].child[1], "C")
    TreeTools.label!(tree, tree.root.child[2].child[2], "D")

    branch_length!(tree["AB"], t_int)
    branch_length!(tree["CD"], t_int)
    for leaf in ("A", "B", "C", "D")
        branch_length!(tree[leaf], t_ext)
    end

    return tree
end

"""
    get_initial_sequences(family, step_type, quantiles)

Pick sequences from the natural alignment at given quantiles of the Potts substitution rate.
Returns a vector of `(label, sequence)` pairs.
"""
function get_initial_sequences(family, step_type, quantiles)
    aln = BioSequenceMappings.read_fasta(projectdir(CP.ref_families[family]["alignment"]))
    _M = min(2500, length(aln))
    aln = BioSequenceMappings.subsample_random(aln, _M)
    sequences = map(AASequence, aln)

    potts = CP.load_model(; family=(family, "potts"))
    Rvalues = map(s -> CP.unscaled_total_substitution_rate(s, potts, step_type), sequences)
    idx = sortperm(Rvalues)
    Rvalues = Rvalues[idx]
    sequences = sequences[idx]

    Rquantiles = StatsBase.quantile(Rvalues, quantiles)
    init_sequences = []
    i = 1
    for (r, s) in zip(Rvalues, sequences)
        if r > Rquantiles[i]
            push!(init_sequences, s)
            i += 1
        end
        length(init_sequences) == length(quantiles) && break
    end

    labels = ["q$(round(Int, q*100))" for q in quantiles]
    return collect(zip(labels, init_sequences))
end

"""
    remove_gapped_positions!(alignment)

Remove columns from the alignment that contain gaps in any sequence. Modifies the alignment in place.
"""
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
    return alignment
end

function simulate_potts_profile!(outfolder, model_graph, tree, init, n_replicates, sp)
    alignments = mcmc_sample(
        model_graph, tree, n_replicates, sp; init, alignment_output=true
    )
    for (i, result) in enumerate(alignments)
        aln = result.leaf_sequences
        remove_gapped_positions!(aln)
        write(joinpath(outfolder, "aln_$(i).fasta"), aln)
    end
end

function simulate_alisim!(outfolder, tree_file, init_fasta, init_name, alisim_model, n_replicates)
    tmp_dir = joinpath(outfolder, "_alisim_tmp")
    mkpath(tmp_dir)
    for i in 1:n_replicates
        CP.alisim(
            tree_file, alisim_model;
            root_seq=(fastafile=init_fasta, name=init_name),
            out_directory=tmp_dir,
            prefix="rep_$(i)",
            repetitions=1,
            write_internals=false,
        )
        # alisim writes `rep_i.fasta`; extract only the 4 leaves, rename to aln_i.fasta
        aln = BioSequenceMappings.read_fasta(joinpath(tmp_dir, "rep_$(i).fa"))
        aln.names = map(strip, aln.names)
        leaf_aln = BioSequenceMappings.subsample(aln, ["A", "B", "C", "D"])
        write(joinpath(outfolder, "aln_$(i).fasta"), leaf_aln)
    end
    rm(tmp_dir; recursive=true)
end

"""
    generate_data(config, outdir)

Main entry point. Reads parameters from `config` dict and writes simulated alignments
under `outdir`. For each condition (T, r, init_sequence, simulator), creates a subfolder
named by DrWatson's `savename` and writes `aln_1.fasta` ... `aln_N.fasta` inside it.
Also writes `true_tree.nwk` per condition for reference.
"""
function generate_data(config, outdir)
    family = config["family"]
    step_type = Symbol(config["step_type"])
    av_sub_rate = config["av_sub_rate"]
    n_replicates = config["n_replicates"]
    # T_values = logrange(config["T_min"], config["T_max"], length=config["n_T"])
    T_values = if haskey(config, "T_values")
        config["T_values"]
    else
        logrange(config["T_min"], config["T_max"], length=config["n_T"])
    end
    r_values = config["r_values"]
    simulators = config["simulators"]
    alisim_model = config["alisim_model"]
    quantiles = config["init_rate_quantiles"]

    # Initial sequences — shared across simulators
    @info "Picking initial sequences at quantiles $quantiles..."
    init_sequences = get_initial_sequences(family, step_type, quantiles)
    init_fasta = joinpath(outdir, "init_sequences.fasta")
    mkpath(dirname(init_fasta))
    write(
        init_fasta,
        Alignment([s for (_, s) in init_sequences]; names=[l for (l, _) in init_sequences]),
    )
    @info "Saved $(length(init_sequences)) initial sequences to $init_fasta"

    # Load Potts/profile models upfront
    model_graphs = Dict(
        sim => CP.load_model(; family=(family, sim))
        for sim in simulators if sim in ("potts", "profile")
    )

    sim_dir = joinpath(outdir, "simulations")
    mkpath(sim_dir)

    # Flatten all conditions so we can parallelise with @threads
    conditions = [
        (init_label, init, T, r, sim)
        for (init_label, init) in init_sequences
        for T in T_values
        for r in r_values
        for sim in simulators
    ]

    p = Progress(length(conditions))
    Threads.@threads for (init_label, init, T, r, sim) in conditions
        T_rounded = round(T; sigdigits=3)
        tree = balanced_four_taxon_tree(T, r)

        subfolder = joinpath(sim_dir, savename(
            Dict("simulator"=>sim, "init"=>init_label, "T"=>T_rounded, "r"=>r)
        ))
        mkpath(subfolder)

        tree_file = joinpath(subfolder, "true_tree.nwk")
        write(tree_file, tree)

        if sim in ("potts", "profile")
            R_scale = CP.ref_families[family][sim][av_sub_rate]["aa"][string(step_type)]
            sp = SamplingParameters(;
                sampling_type=:continuous,
                step_type,
                substitution_rate=R_scale,
            )
            simulate_potts_profile!(subfolder, model_graphs[sim], tree, init, n_replicates, sp)

        elseif sim == "alisim"
            simulate_alisim!(subfolder, tree_file, init_fasta, init_label, alisim_model, n_replicates)
        end

        next!(p)
    end
    finish!(p)
end
