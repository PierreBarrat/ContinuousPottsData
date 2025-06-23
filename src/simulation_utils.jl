"""
    generate_tree(style, nleaves, height)

`style` should be of the form `(style=symbol, params=...)`.
*e.g.*: `(style=:kingman,)` or `(style=:birth_death, r=0.5)`.
"""
function generate_tree(style::Symbol, nleaves, height::Real; kwargs...)
    return generate_tree((;style,), nleaves, height; kwargs...)
end
function generate_tree(style, nleaves, height; kwargs...)
    return generate_tree(style, nleaves, rand(height); kwargs...)
end
function generate_tree(
    style, nleaves::Integer, height::Real;
    label_postorder=true, randomize_branch_length=true,
)
    tree = if Symbol(style[1]) == :yule
        coa = TreeTools.Generate.YuleCoalescent(n=nleaves, b=1)
        TreeTools.Generate.genealogy(coa)
    elseif Symbol(style[1]) == :kingman
        coa = TreeTools.Generate.KingmanCoalescent(n=nleaves, N=1)
        TreeTools.Generate.genealogy(coa)
    elseif style[1] == :birth_death
        λ = 1
        μ = style.r * λ
        complete = false
        tree = nothing
        while !complete
            tree, complete = TreeTools.Generate.birth_death(
                nleaves, λ, μ; warn_incomplete=false,
            )
        end
        tree
    else
        throw(ArgumentError(
            "Unrecognized tree style $style. Choose among `[:yule, :kingman, :birth_death]`"
        ))
    end

    # Randomize if needed
    if randomize_branch_length
        for node in nodes(tree; skiproot=true)
            old_bl = branch_length(node)
            new_bl = old_bl * max(1e-5, (1 + 0.05*randn()))
            branch_length!(node, new_bl)
        end
    end

    # rescaling branches
    H = TreeTools.tree_height(tree) # current height
    for node in nodes(tree; skiproot=true)
        old_bl = branch_length(node)
        new_bl = old_bl * height/H
        branch_length!(node, new_bl)
    end

    if label_postorder
        # label leaves with integers, which correspond to index in a postorder traversal
        # Rename everything randomly first for safety
        for leaf in traversal(tree; root=true)
            label!(tree, leaf, TreeTools.random_label())
        end
        if label(root(tree)) != "root"
            label!(tree, root(tree), "root")
        end
        # now rename based on integers
        for (i, leaf) in enumerate(traversal(tree, :postorder; internals=false))
            label!(tree, leaf, string(i))
        end
    end
    return tree
end

"""
    alisim_util(parameters)

Runs (roughly) `alisim alignment -m alisim_model -t newick --root-seq ...`
Result is saved in `family_folder`/alisim/`alisim_model/init_sequence_names`
"""
function simulate_alisim(parameters)
    @unpack family_folder, newick, repetitions = parameters
    @unpack init_sequences_fasta, init_sequence_names, alisim_model = parameters
    # init_sequence_names is just one name despite the plural
    outdir = mkpath(
        joinpath(
            family_folder,
            "alisim",
            "model=$(alisim_model)",
            "rootseq=$init_sequence_names",
        )
    )
    root_seq = (fastafile=init_sequences_fasta, name=init_sequence_names)
    return CP.Phylogeny.alisim(
        newick, alisim_model;
        root_seq, out_directory=outdir, repetitions, write_internals=false,
    )

    return outdir
end

"""
    simulate_potts(parameters)

Expect the following as keys of `parameters`:
- newick: a file with the tree
- potts: the model
- sampling_parameters: the SamplingParameters struct
- init_sequences_fasta: a fasta with the init. sequences
- outfolder: where to write the output - will be divided into repetitions subfolders
- repetitions: number of repetitions for each init
- write_fasta: whether to write output as fasta
"""
function simulate_potts(parameters)
    @unpack potts, newick, sampling_parameters = parameters
    @unpack init_sequences_fasta, outfolder, repetitions, write_fasta = parameters

    outdir = mkpath(
        joinpath(family_folder, "potts", "", "rootseq=$init_sequence_names")
    )

    tree = read_tree(newick)

    root_seq = @chain begin
        init_sequences_fasta # fasta file
        read_fasta #
        find_sequence(init_sequence_names, _)[2] # View of Vector{Int}
        CodonSequence(; source=:aa) # random backmap to codons
    end

    sampling_parameters = SamplingParameters(;
        Teq=0, branchlength_meaning=BranchLengthMeaning(:sweep, :round), burnin=0,
    )
    for rep in 1:repetitions
        aln = mcmc_sample(
            potts, tree, sampling_parameters;
            init=root_seq, logfile=joinpath(outdir, "sampling_$(rep).log"), logfile_verbose=1,
        ).leaf_sequences
        write_fasta && write(joinpath(outdir, "alignment_$(rep).fa"), aln)
    end

    return (; outdir, alignment=aln)
end


"""
    read_alisim_data(folder)
    read_potts_data(folder)

The two functions respectively expect alignments to be in
- `folder/alisim/model=xxx/rootseq=yyy/zzz.fa`
- `folder/potts/rootseq=yyy/zzz.fa`

Output a dataframe with columns `(alisim/potts, model, rootseq (AASequence), trajectory, fasta)`
"""
function read_alisim_potts_data(folder)
    init_sequences = read_fasta(joinpath(folder, "init_sequences.fasta"))
    tvals = vec(YAML.load_file(joinpath(folder, "parameters.yml"))["tvals"])

    data = DataFrame()
    pattern = [r"(alisim|potts)", r"model=*", r"rootseq=*", r"\.fa$"]
    for file in glob(pattern, folder)
        generator = splitpath(file)[end-3] # potts or alisim
        model = @chain splitpath(file)[end-2] match(r"model=(.*)", _).captures[1]
        rootseq = @chain splitpath(file)[end-1] begin
            match(r"rootseq=(.*)", _).captures[1] # rootseq=xxx --> xxx
            find_sequence(_, init_sequences)[2] # view Vector{Int}
            map(Int8, _)
            AASequence
        end

        aln = read_fasta(file)
        @assert size(aln, 2) == length(tvals) "Inconsistency between tvals and number of seqs"
        trajectory = map(zip(aln, tvals)) do (seq, t)
            (;t, seq=AASequence(convert(Vector{Int8}, seq)))
        end

        file = relpath(file, projectdir())
        push!(data, (;generator, model, rootseq, trajectory, file); cols=:union)
    end

    return data
end
