using DrWatson
@quickactivate

using CSV
using Dates
using JLD2

include("generate_data.jl")
include("run_iqtree.jl")
include("read_results.jl")

function (@main)(ARGS)
    families = ["PF00072"]
    outfolder = datadir("simulated/three_seqs_trees")
    n_alignments = 50
    # if iqtree_model=nothing, run model finder
    # the folder PF00072_iqtree_model contains results of such a run
    # notebook in results/details shows that the most frequent model is LG+G4
    iqtree_model = "LG+G4" # the most frequent, by far for large times
    date = now()
    parameters = @strdict n_alignments iqtree_model
    @tag! parameters

    for family in families
        parameters["outfolder"] = joinpath(outfolder, family)
        generate_three_sequences_tree(family, parameters)
        run_iqtree(family, parameters)
        data = read_results(family)
        CSV.write(joinpath(outfolder, family, "results.csv"), data)
        @save joinpath(outfolder, family, "results.jld2") data parameters
    end
end
