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

"""

For each pair `(t, s)` in `zip(time_values, initial_sequences)`, run a MCMC chain starting
in `s` for time `t`. Return these pairs of sequences.
"""
function simulate_sequence_pairs(
    model::PottsGraph, initial_sequences, time_values, step_type, R_scale;
)
    @argcheck length(initial_sequences) == length(time_values)
    ctmc_state = PottsEvolver.CTMCState(first(initial_sequences)) # to avoid allocation each time

    seq_pairs = @showprogress map(zip(time_values, initial_sequences)) do (t, s1)
        PottsEvolver.reset!(ctmc_state)
        ctmc_state.R = R_scale
        ctmc_state.seq = copy(s1) # will be modified in place by the steps! function
        s2, nsub = PottsEvolver.mcmc_steps!(ctmc_state, model, t, step_type)
        (; s1, s2, Δt=t, n_substitutions=nsub)
    end
    return seq_pairs
end

function get_initial_sequences(family, n_pairs, method)
    if method == :nat
        return @chain begin
            projectdir(CP.ref_families[family]["alignment"]) # fasta of naturals
            BioSequenceMappings.read_fasta #
            BioSequenceMappings.subsample_random(n_pairs) # sample without replacement
            map(AASequence, _) # convert to vector of sequences
        end
    elseif method == :sample
        potts = CP.load_model(; family=(family, "potts"))
        sp = SamplingParameters(;
            sampling_type=:discrete,
            Teq=1000,
            burnin=1000,
        )
        mcmc_sample(
            potts, n_pairs, sp;
            init=:random_aa, alignment_output=false, progress_meter=true
        )[1]
    else error()
    end
end

function simulate_sequence_pairs(family, params)
    @unpack n_pairs = params
    Tmin, Tmax = 1e-2, 2
    time_values = (Tmax - Tmin)*rand(n_pairs) .+ Tmin
    # av_sub_rate = "av_sub_rate_nat" # means n_sub vs time will be slope L, but leads to underestimation of time (only makes sense if starting from nat ofc)
    av_sub_rate = "av_sub_rate_model" # means n_sub typically larger than time*L, which is normal since we start (slightly) out of eq (if starting from nat)
    initseq_method = :sample

    step_type = [:glauber, :gibbs]
    model = ["potts", "profile"]
    parameters = @strdict model step_type

    @info "Reading initial sequences..."
    initial_sequences, _t, _ = @timed get_initial_sequences(family, n_pairs, initseq_method)
    @info "Done in $_t seconds."

    data = DataFrame()
    for params in dict_list(parameters)
        @info "Reading model ($(params["model"]))..."
        model_asgraph = CP.load_model(; family=(family, params["model"]))
        R_scale = @chain CP.ref_families[family][params["model"]] begin
            _[av_sub_rate]
            _["aa"][string(params["step_type"])]
        end
        @info "Sampling $(n_pairs) sequence pairs..."
        seq_pairs, _t, _ = @timed simulate_sequence_pairs(
            model_asgraph, initial_sequences, time_values, params["step_type"], R_scale,
        )
        @info "Done in $_t seconds"

        df = DataFrame()
        append!(df, seq_pairs)
        df.model .= params["model"]
        df.step_type .= params["step_type"]
        append!(data, df)
    end
    @transform! data @byrow :id = hash((:s1, :s2))

    date = now()
    info_sim = @strdict family initseq_method av_sub_rate date
    @tag! info_sim
    info = Dict("info_simulation" => info_sim)

    out_directory = datadir("simulated/pairs", family)
    save_file = joinpath(out_directory, "sequence_pairs.jld2")
    @info "$(@__FILE__): saving simulated sequences at $(save_file)"
    wsave(save_file, Dict("data"=>data, "info"=>info))
end

function (@main)(ARGS)
    families = ["PF00072"]
    @info "Running main of $(@__FILE__) with default families $families (cmd line args ignored)"
    for family in families
        simulate_sequence_pairs(family)
    end
end

