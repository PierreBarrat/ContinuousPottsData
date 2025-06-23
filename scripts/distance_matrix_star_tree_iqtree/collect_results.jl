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
using PythonCall
using ProgressMeter
using TreeTools

folder = datadir("simulated/phylogeny/distance_matrix_star_tree_iqtree/PF00072/2025-04-09")
evolver_names = Dict(x => x for x in ["potts", "profile", "alisim"])
evolver_names["alisim"] = "alisim_LG+GC{1.00}}"

# real distances
tree = read_tree(joinpath(folder, "tree.nwk"))
dmat_real = TreeTools.distance_matrix(tree) |> vec

df = DataFrame()

for subfolder in filter(x -> occursin("init_", x), readdir(folder; join=true))
    root = AASequence(first(read_fasta(joinpath(subfolder, "root.fasta"))))
    for (evolver, evolver_full) in evolver_names
        dmat_bionj = vec(readdlm(joinpath(subfolder, "$(evolver).dmat.iqtree_bionj")))
        dmat_blopt = vec(readdlm(joinpath(subfolder, "$(evolver).dmat.iqtree_blopt")))
        iqtree_model = first(readlines(joinpath(subfolder, "$(evolver).iqtree_model")))
        row = (;
            evolver = evolver_full,
            iqtree_model = iqtree_model,
            dmat_bionj = dmat_bionj,
            dmat_blopt = dmat_blopt,
            root = root,
        )
        push!(df, row)
    end
end

@tagsave(joinpath(folder, "data.jld2"), Dict("dmat_real"=>dmat_real, "data"=>df))
