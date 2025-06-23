"""
    iqtree_bionj(
        fastafile, model;
        out_folder="", out_newick="", out_distance_matrix="",
    )

Reconstruct a nearest neighbour tree using BIONJ as implemented in iqtree.
Essentially run `iqtree2 -s fastafile -m model -te BIONJ`.
The output tree and distance matrix will be in `out_folder/out_newick` and
`out_folder/out_distance_matrix`.

## Notes
- `out_folder` must be an absbolute path (not a file name)
- `out_newick` and `out_distance_matrix` must be file names (not paths)
"""
function iqtree_bionj(
    fastafile;
    model=nothing,
    model_set="LG", # Currently this FAILS with mset because iqtree segfaults. looks like a real bug on their end
    out_folder="",
    out_newick="BIONJ.newick",
    out_distance_matrix="BIONJ.mldist",
)
    @argcheck isabspath(out_folder) && !isfile(out_folder) """
    `out_folder` should be (i) an absolute path and (ii) not a file. Instead $(out_folder)
    """
    mkpath(out_folder)

    is_file_path(x) = (!isempty(x) && length(splitpath(x)) == 1)
    @argcheck is_file_path(out_newick) == 1 && is_file_path(out_distance_matrix) == 1 """
    `out_newick` and `out_distance_matrix` should be file names (not paths).
    Instead $(out_newick) and $(out_distance_matrix)
    """

    base_cmd = ["iqtree2 -s $fastafile -te BIONJ --keep-ident -redo"]

    # add model
    if !isnothing(model)
        push!(base_cmd, " -m $model ")
    elseif !isnothing(model_set)
        push!(base_cmd, " -mset $(model_set) ")
    end

    prefix = joinpath(out_folder, "IQTREE") # for easier moving around of files after
    push!(base_cmd, " -pre $(prefix)")

    logfile = joinpath(out_folder, "iqtree_command.log")
    cmd = string.(split(prod(base_cmd))) |> Cmd
    write(logfile, "Running iqtree with command $cmd")
    out = run(pipeline(cmd, stdout=logfile))


    # remove ML tree
    rm(joinpath(out_folder, "IQTREE.treefile"))

    # move bionj tree to required output
    out_newick_full = joinpath(out_folder, out_newick)
    mv(joinpath(out_folder, "IQTREE.bionj"), out_newick_full)

    # parse and move distance matrix to required output
    Dmat = parse_iqtree_distance_matrix(joinpath(out_folder, "IQTREE.mldist"))
    out_distance_matrix_full = joinpath(out_folder, out_distance_matrix)
    writedlm(out_distance_matrix_full, Dmat, '\t')
    rm(joinpath(out_folder, "IQTREE.mldist"))

    return out, out_newick_full, out_distance_matrix_full
end

function parse_iqtree_distance_matrix(file)
    # This is based on the fact that
    # (1) the leaves are named 1, 2, 3 ... and IQ-TREE orders them alphabetically in its dmat
    # (2) 1, 2, 3... are also the post-order of leaves in the original tree
    # the second point is necessary to compare this file to the dmat of the original tree
    Dmat = readdlm(file)
    Dmat = Dmat[2:end, 2:end]
    return convert(Matrix{Float64}, Dmat)
end

"""
    reconstruct_iqtree(newick, fasta; kwargs...)

Reconstruct using `newick` and `fasta`.
Note that `iqtree` will recompute the branch lengths of the tree, and potentially change
the position of the root if no outgroup is provided.

# Keyword arguments
- `outfolder`: folder to store results. Default "./".
- `prefix`: prefix all output files. Default "IQTREE".
- `outgroup_name`: label of node to root on. Not tested if `""` is passed.
- `out_tree_file`: iqtree recomputes the tree (branch lengths). The new tree is stored here.
- `model`: provide a specific model. If `nothing`, uses iqtree's model finder.
"""
function iqtree_optimize_branch_lengths(
    newick, fasta;
    outfolder="./",
    out_tree_file="iqtree.nwk",
    prefix="IQTREE",
    model=nothing,
    model_set="LG",
    root_with_init_tree=true,
    relabel_with_init_tree=false,
)
    mkpath(outfolder)

    # reconstruction
    tot_prefix = joinpath(outfolder, prefix)
    base_cmd = ["iqtree2 -s $fasta -te $newick -pre $(tot_prefix) --keep-ident -redo"]
    if !isnothing(model)
        push!(base_cmd, "  -m $model ")
    elseif !isnothing(model_set)
        push!(base_cmd, " -mset $model_set ")
    end

    cmd = string.(split(prod(base_cmd))) |> Cmd
    @info "Running iqtree with command $cmd"
    run(cmd)

    if root_with_init_tree
        tree_model = read_tree(newick)
        tree_iq = read_tree(joinpath(outfolder, "$(prefix).treefile"))
        tree_iq = rearrange_from_model(tree_iq, tree_model; relabel=relabel_with_init_tree)
        write(joinpath(outfolder, out_tree_file), tree_iq)
    else
        cp(
            joinpath(outfolder, "$(prefix).treefile"),
            joinpath(outfolder, out_tree_file);
            force=true
        )
    end

    model = parse_best_model(joinpath(outfolder, "$prefix.iqtree"))

    return model
end

"""
    rearrange_from_model(tree, tree_model)

Assume `tree` and `tree_model` have the same topology when unrooted. This will
- reroot `tree` in the same way as `tree_model`,
- relabel internal nodes of `tree` in the same way as tree_model
Both trees need to *share leaf node labels* in order for this to work.
Return a copy of `tree`.
"""
function rearrange_from_model(input_tree, model; relabel=true)
    @argcheck share_labels(input_tree, model) "Only works on trees that share leaf nodes"

    tree = copy(input_tree)
    TreeTools.root!(tree; method=:model, model)

    S = SplitList(tree)
    @argcheck S == SplitList(model) "Trees differ in topology, aborting."

    if relabel
        # relabel nodes as in model
        for i in 1:length(S)
            node_model = model[S, i]
            node = tree[S, i]
            if label(node_model) != label(node)
                label!(tree, node, label(node_model))
            end
        end
    end

    return tree
end

# parses the .iqtree file
function parse_best_model(iqtree_file)
    re = r"Best-fit model according to BIC: (.*)$"
    for line in eachline(iqtree_file)
        m = match(re, line)
        isnothing(m) && continue
        return m.captures[1]
    end
    @info "Could not parse the best model from $iqtree_file. Expected line \"Best-fit model according to BIC...\" "
end
