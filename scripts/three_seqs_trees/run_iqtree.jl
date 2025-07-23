using DrWatson
@quickactivate

using Glob

function alignment_files(folder)
    return filter(f -> occursin(r"aln_[0-9]+\.fa", f), readdir(folder; join=true))
end
function _run_iqtree(fastafile::AbstractString, model=nothing)
    model_set = "WAG,LG,JTT"

    filename, _ = splitext(fastafile)
    outfolder = filename * "_results"
    mkpath(outfolder)
    prefix = joinpath(outfolder, "IQTREE")
    logfile = joinpath(outfolder, "my.logfile")

    cmd = ["iqtree2 -s $fastafile -pre $prefix -keep-ident -redo"]
    if isnothing(model)
        push!(cmd, " -m TEST -mset $(model_set)")
    else
        push!(cmd, " -m $model")
    end
    cmd = Cmd(string.(split(prod(cmd))))
    write(logfile, "Running iqtree with command $cmd")
    return run(pipeline(cmd, stdout=logfile))
end

function run_iqtree(family, parameters)
    glob_match = [family, r"init=", r"aln_\d+\.fa"]
    for file in glob(glob_match, datadir("simulated/three_seqs_trees"))
        @info "Running iqtree on $file"
        _run_iqtree(file, parameters["iqtree_model"])
    end
    return nothing
end

function (@main)(ARGS)
    families = ["PF00072"]
    for family in families
        run_iqtree(family, nothing)
    end
end
