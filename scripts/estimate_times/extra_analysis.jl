using DrWatson
@quickactivate

using ArgCheck
using BioSequenceMappings
using Chain
using ContinuousPotts # CP
using DataFrames
using DataFramesMeta
using Dates
using JLD2
using PottsEvolver
using ProgressMeter

# cols will be s1, s2, n_substitutions, Δt, step_type, model
simulated_data_file(family) = datadir("simulated/pairs", family, "sequence_pairs.jld2")

function sequence_transition_rate(seq, model, step_type)
    return sum(PottsEvolver.transition_rates(seq, model, step_type))
end

function sequence_rates!(dataframe, family)
    @info "Computing sequence rates"
    gdf = groupby(dataframe, [:model, :step_type])
    for (gr, df) in pairs(gdf)
        model = CP.load_model(; family=(family, gr.model))
        (; L, q) = size(model)
        Rmodel = CP.ref_families[family][gr.model]["av_sub_rate_model"]["aa"][string(gr.step_type)]
        @transform! df begin
            @byrow :Rseq = sequence_transition_rate(:s1, model, gr.step_type) / Rmodel * L
        end
    end
    dataframe
end


function do_extra_analysis(family)
    @unpack data, info = wload(simulated_data_file(family))

    # adding columns with some measures
    sequence_rates!(data, family) # R for each sequence
    @transform! data @byrow :hamming = hamming(:s1, :s2) # hamming distance for start/end of the pair

    # write
    info["extra_analysis"] = Dict("date" => now())
    @tag! info["extra_analysis"]
    wsave(
        datadir(dirname(simulated_data_file(family)), "sequence_pairs.jld2"),
        Dict("data"=>data, "info"=>info)
    )
end

function (@main)(ARGS)
    families = ["PF00072"]
    @info "Running main of $(@__FILE__) with default families $families (cmd line args ignored)"
    for family in families
        do_extra_analysis(families)
    end
end
