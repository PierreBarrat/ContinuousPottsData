"""
    alisim(
        tree::AbstractString, model::AbstractString;
        L::Int=0,
        root_seq = (fastafile=nothing, name=""),
        out_directory=".",
        prefix="alignment",
        repetitions=1,
        write_internals=true,
    )

Simulate sequences along tree `newick` using `model` by calling (roughly)
`iqtree2 alisim prefix -m model -t newick`.
If `root_seq` is provided, search `fastafile` for a sequence `name` to use at root.
Otherwise, the length of simulated seqeunces `L` must be provided.
"""
function alisim(
    newick::AbstractString, model::AbstractString;
    L::Int=0,
    root_seq = (fastafile=nothing, name=""),
    out_directory=".",
    prefix="alignment",
    repetitions=1,
    write_internals=true,
)
    # Checks
    ## Output directory
    @argcheck isabspath(out_directory) """
    Expected absolute path for `out_directory`. Instead $(out_directory)
    """
    # if !isempty(readdir(out_directory))
    #     @warn "There is already data in $out_directory - Not running alisim"
    #     return nothing
    # end

    ## consistency between L and root_seq
    @argcheck xor(L == 0, root_seq == (fastafile=nothing, name="")) """
    Provide one of `L` or `root_seq`, not both. Instead $L and $(root_seq).
    """

    #
    mkpath(out_directory)
    alisim_prefix = joinpath(out_directory, prefix)
    cmd = [
        "iqtree2", "--alisim",
        alisim_prefix,
        "-m", model,
        "-t", newick,
        "--out-format", "fasta",
        "--num-alignments", "$repetitions",
    ]
    write_internals && push!(cmd, "--write-all")
    if L != 0
        push!(cmd, "--length", "$L")
    else
        push!(cmd, "--root-seq", "$(root_seq.fastafile),$(root_seq.name)")
    end

    out = run(pipeline(Cmd(cmd), stdout=joinpath(out_directory, "logfile"), append=true))

    return out
end

chain_tree(T::Real, dt::Real) = chain_tree(0:dt:T)
function chain_tree(tvals)
    tvals = collect(tvals)
    if tvals[1] != 0
        tvals = pushfirst!(tvals, 0)
    end

    tree = Tree()
    n = root(tree) # the first internal node
    t_previous = 0
    for t_now in tvals[2:end]
        graft!( # graft a leaf at distance 0 from current internal node
            tree, TreeNode(; label="leaf_$(round(t_previous; sigdigits=4))"), n;
            graft_on_leaf=true, time=0.,
        )
        n = graft!(tree, TreeNode(), n; graft_on_leaf=true, time=(t_now - t_previous)) # new internal node
        t_previous = t_now
    end
    label!(tree, n, "leaf_$(round(tvals[end]; sigdigits=4))")
    return tree
end
