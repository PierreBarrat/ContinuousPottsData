using DrWatson
@quickactivate

using ArgCheck
using Dates
using YAML

include("generate_data.jl")
include("run_iqtree.jl")

function (@main)(ARGS)
    @argcheck length(ARGS) == 1 "Usage: julia pipeline.jl <path/to/config.yaml>"

    yaml_path = abspath(ARGS[1])
    @argcheck isfile(yaml_path) "Config file not found: $yaml_path"

    config = YAML.load_file(yaml_path; dicttype=Dict{String,Any})
    outdir = dirname(yaml_path)

    @info "=== Four-taxon tree experiment ===" outdir
    @info "Config" config

    t0 = now()
    @info "[1/2] Generating alignments..."
    generate_data(config, outdir)

    @info "[2/2] Running IQ-TREE..."
    run_iqtree(outdir, config)

    elapsed = canonicalize(Dates.CompoundPeriod(now() - t0))
    @info "Done in $elapsed"
end
