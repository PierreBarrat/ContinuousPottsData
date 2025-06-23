using DrWatson
@quickactivate

using DataFrames
using Dates
using DelimitedFiles
using PottsEvolver
using TreeTools
using YAML

folder = datadir("simulated/phylogeny/distance_matrix_star_tree_profdist/PF00072/glauber_2025-04-14")
evolver_names = Dict(x => x for x in ["potts", "profile"])

# real distances
tree = read_tree(joinpath(folder, "tree.nwk"))
dmat_real = map(branch_length, traversal(tree, :postorder; root=false))

df = DataFrame()

for subfolder in filter(x -> occursin("init_", x), readdir(folder; join=true))
    root = AASequence(first(read_fasta(joinpath(subfolder, "root.fasta"))))
    for (evolver, evolver_full) in evolver_names
        dmat = vec(readdlm(joinpath(subfolder, "$(evolver).dmat.profile")))
        row = (;
            evolver = evolver_full,
            dmat = dmat,
            root = root,
        )
        push!(df, row)
    end
end

@tagsave(
    joinpath(folder, "data.jld2"),
    Dict(
        "dmat_real"=>dmat_real,
        "data"=>df,
        "parameters"=>YAML.load_file(joinpath(folder, "parameters.yaml")),
    )
)
