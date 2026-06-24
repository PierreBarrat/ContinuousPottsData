using DrWatson
@quickactivate

using Glob
using ProgressMeter

"""
    _run_iqtree(fastafile, iqtree_model)

Run IQ-TREE on `fastafile`. If `iqtree_model` is `nothing`, runs ModelFinder
(restricted to WAG, LG, JTT). Otherwise uses the provided model string (e.g. "LG+G4").

Keeps only the inferred tree as `<fastafile_stem>.treefile` next to the alignment.
All other IQ-TREE output files are deleted.
"""
function _run_iqtree(fastafile::AbstractString, iqtree_model)
    stem = splitext(fastafile)[1]
    outfolder = stem * "_iqtree_tmp"
    mkpath(outfolder)
    prefix = joinpath(outfolder, "IQTREE")
    logfile = stem * "_iqtree.log"

    cmd_parts = ["iqtree2", "-s", fastafile, "-pre", prefix, "--keep-ident", "-redo"]
    if isnothing(iqtree_model)
        # append!(cmd_parts, ["-m", "TEST", "-mset", "WAG,LG,JTT"])
        append!(cmd_parts, ["-m", "TESTNEW"])
    else
        append!(cmd_parts, ["-m", iqtree_model])
    end

    run(pipeline(Cmd(cmd_parts), stdout=logfile, stderr=logfile))

    # Keep treefile and .iqtree summary (contains best-fit model); discard everything else
    mv(prefix * ".treefile", stem * ".treefile"; force=true)
    mv(prefix * ".iqtree",   stem * ".iqtree";   force=true)
    rm(outfolder; recursive=true)

    return stem * ".treefile"
end

"""
    run_iqtree(outdir, config)

Run IQ-TREE on all `aln_*.fasta` files found under `outdir/simulations/`.
Uses `config["iqtree_model"]` as the substitution model (`nothing` → ModelFinder).
"""
function run_iqtree(outdir, config)
    iqtree_model = config["iqtree_model"]  # null in YAML becomes nothing in Julia
    sim_dir = joinpath(outdir, "simulations")

    aln_files = glob("*/aln_*.fasta", sim_dir)
    @info "Running IQ-TREE on $(length(aln_files)) alignments (model=$(iqtree_model))..."

    p = Progress(length(aln_files))
    Threads.@threads for fastafile in aln_files
        _run_iqtree(fastafile, iqtree_model)
        next!(p)
    end
end
