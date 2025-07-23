using DrWatson
@quickactivate

using BioSequenceMappings
using Chain
using DataFrames
using DataFramesMeta
using Glob
using TreeTools

function collect_iqtree_results(folder)
    # model used
    # estimated branch lengths
    tree = read_tree(joinpath(folder, "IQTREE.treefile"))
    inferred_branch_lengths = map(branch_length, leaves(tree))

    # parsing model found by modelfinder
    lines = readlines(joinpath(folder, "IQTREE.iqtree"))
    idx_line = findfirst(lines) do line
        occursin("Best-fit model according to BIC:", line)
    end
    model = if isnothing(idx_line)
        # @warn "Could not find best fit model in file $(joinpath(folder, "IQTREE.iqtree"))"
        missing
    else
        split(lines[idx_line], ":")[2][2:end]
    end

    return inferred_branch_lengths, model
end

function read_results(family)
    data = DataFrame()
    for folder in glob([family, r"init="], datadir("simulated/three_seqs_trees"))
        parameters = parse_savename(splitpath(folder)[end])[2]
        parameters["Rinit"] = @chain joinpath(folder, "init.fasta") begin
            read_fasta
            _.names[1]
            tryparse(Float64, _)
        end

        for subfolder in glob([r"aln_\d+_results"], folder)
            parameters_local = copy(parameters)
            inferred_time, iqtree_model = collect_iqtree_results(subfolder)
            parameters_local["inferred_time"] = inferred_time
            parameters_local["iqtree_model"] = iqtree_model
            parameters_local = NamedTuple((Symbol(k), v) for (k, v) in parameters_local)
            push!(data, parameters_local)
        end
    end
    return data
end
