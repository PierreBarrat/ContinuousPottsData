using DrWatson
@quickactivate

using ArgCheck
using BioSequenceMappings
using Chain
using ContinuousPotts
using DataFrames
using DataFramesMeta
using PottsEvolver
using ProgressMeter
using StatsBase
using TreeTools

function simulate_chain(
    model::AbstractString,
    family,
    initial_sequences,
    tvals,
    sampling_parameters,
    n_repeats,
)
    @argcheck sampling_parameters.burnin==0 "non zero burnin: probably does not make sense"
    model = if model in ("potts", "profile")
        CP.load_model(; family=(family, model))
    else
        error("alisim models not implemented")
    end

    data = DataFrame()
    @showprogress for init in initial_sequences, _ in 1:n_repeats
        (; sequences, info) = mcmc_sample(
            model, tvals, sampling_parameters; alignment_output=false, init,
        )
        push!(data, (;sequences, info, init))
    end
    return data
end

"""
    simulate_chain(parameters)

`parameters` should have keys `folder`, `family`, `model`, `step_type`, `sampling_type`.
Expects "folder/initial_sequences.fasta" to exist.
Return a dataframe
"""
function simulate_chain(parameters)
    @info parameters
    @unpack folder, family, model, step_type, sampling_type = parameters
    if sampling_type == :discrete && step_type != :gibbs
        return nothing
    end

    # Reading initial sequences for this family
    initial_sequences = read_fasta(joinpath(folder, "initial_sequences_$(step_type).fasta"))
    initial_sequences = [AASequence(x) for x in initial_sequences]

    # Setting sampling parameters
    sampling_parameters = if model in ["potts", "profile"]
        R = CP.ref_families[family][model]["av_sub_rate_model"]["aa"][string(step_type)]
        SamplingParameters(;
            sampling_type,
            step_type,
            substitution_rate=R,
            Teq=0,
            burnin=0,
            track_substitutions=false,
        )
    else
        nothing
    end

    # Simulating (output is dataframe)
    # need to handle time values with care for the discrete/continous case
    tvals_sim, tvals_write = if sampling_type == :discrete
        # the written values are sweeps (~ comparable to continuous time)
        # but PottsEvolver will internally use swaps, hence the two arrays
        L = CP.ref_families[family]["L"]
        _t = sort(unique(map(t -> round(Int, t*L), tvals))) # round all values to int
        _t, _t/L
    else
        # the distinction is useless here, but necessary for the discrete case
        copy(collect(tvals)), copy(collect(tvals))
    end
    data = simulate_chain(
        model,
        family,
        initial_sequences,
        tvals_sim, # in swaps if discrete
        sampling_parameters,
        n_repeats,
    )
    N = size(data, 1)
    data.tvals = repeat([tvals_write], N)
    data.sampling_type = repeat([sampling_type], N)
    data.step_type = repeat([step_type], N)
    data.model = repeat([model], N)

    return data
end

"""
Take `n_init` natural sequences
"""
function get_initial_sequences(family, n_init; quantiles=nothing, step_type=:glauber)
    fastafile = projectdir(CP.ref_families[family]["alignment"])
    aln = BioSequenceMappings.read_fasta(fastafile)
    if isnothing(quantiles)
        return map(AASequence, BioSequenceMappings.subsample_random(aln, n_init))
    else # SHOULD NEVER BE USED I THINK
        # use natural sequences with rates at some quantile positions
        @argcheck length(quantiles) == n_init
        # Compute the rate for all natural sequences, up to 1000
        M = min(size(aln, 2), 1000) # max number of sequences to consider
        sequences = map(AASequence, BioSequenceMappings.subsample_random(aln, M))
        potts = CP.load_model(; family=(family, "potts"))
        Rvals = map(s -> CP.unscaled_total_substitution_rate(s, potts, step_type), sequences)
        # find the ones closest to the quantiles
        Rquantiles = quantile(Rvals, quantiles)
        return map(Rquantiles) do R
            # for each quantile R, find the sequences with the closest rate
            _, i = findmin(r -> abs(r-R), Rvals)
            sequences[i]
        end
    end
end

"""
    summarize_data(familiy, datafile)

Return `(data, data_R_init, potts, profile)`.
"""
function summarize_data(family, datafile)
    potts = CP.load_model(family=(family, "potts"))
    profile = CP.load_model(family=(family, "profile"))

    #
    data_raw = wload(datafile)["data"]
    data = @transform data_raw @byrow begin
        # Hamming to init sequence
        :hamming_init = map(s -> hamming(:init, s), :sequences)
        # Cumulated number of substitutions vs time
        :cum_subs = cumsum([x.number_substitutions for x in :info])
    end
    @select! data Not(:sequences, :info)

    # df containing R for each initial sequence
    Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_nat"]["aa"] # initial sequences are chosen with nat --> use the corresponding Ω to scale
    Rdict_profile = CP.ref_families[family]["profile"]["av_sub_rate_nat"]["aa"]
    data_R_init = @chain data @select(:init, :step_type) unique!
    @transform! data_R_init @byrow begin
        :R_profile = begin
            Ω = Rdict_profile[string(:step_type)]
            sequence_sub_rate(:init, profile, :step_type, Ω)
        end
        :R_potts = begin
            Ω = Rdict_potts[string(:step_type)]
            sequence_sub_rate(:init, potts, :step_type, Ω)
        end
    end

    return data, data_R_init, potts, profile
end
function sequence_sub_rate(seq, model, step_type, Ω)
    L = size(model).L
    Q = PottsEvolver.transition_rates(seq, model, step_type)
    return round(sum(Q)/Ω*L; sigdigits=3)
end

#========================#
######### SCRIPT #########
#========================#

root_folder = datadir("simulated/chains")

sampling_type = [:continuous]
step_type = [:glauber, :gibbs, :metropolis, :sqrt]#, :glauber] # only for the main fam PF00072
# step_type = [:glauber]
families = [
    # "PF00072_potts_longterm" => "PF00072",
    # "PF13354_potts_longterm" => "PF13354",
    # "PF13354" => "PF13354",
    # "PF00595" => "PF00595",
    "PF00072" => "PF00072"
]

## Standard simulation
model = ["potts", "profile"]

Tmin = 5e-3
Tmax = 20
nsteps = 100
tvals = logrange(Tmin, Tmax, length=nsteps) # measured in sweeps for continuous

n_init = 100
n_repeats = 5 # for each init, this many repeats

## long term simulation
# model = ["potts"]

# Tmin = 5e-3
# Tmax = 1000
# nsteps = 1000
# tvals = logrange(Tmin, Tmax, length=nsteps) # measured in sweeps for continuous
# n_init = 15 # these will be picked at random, but then replaced by the three fixed inits chosen for each family.
# n_repeats = 10 # for each init, this many repeats


for (label, family) in families
    println()
    @info "*** SIMULATION FOR $label => $family ***"
    println()

    # family specific folder
    folder = mkpath(joinpath(root_folder, label))
    @info "Results saved in $folder"

    # Sampling init
    @info "Sampling $(n_init) initial sequences..."
    initial_sequences = get_initial_sequences(family, n_init)
    # for each step type add the three fixed intial to this set
    dat_init = wload(datadir("initial_sequences", family, "initial_sequences.jld2"))
    for s in step_type
        initial_sequences_s = deepcopy(initial_sequences)
        fixed_inits = [x[1] for x in values(dat_init[string(s)])]
        splice!(initial_sequences_s, 1:3, fixed_inits)
        fastafile = joinpath(folder, "initial_sequences_$(s).fasta")
        write(fastafile, Alignment(initial_sequences_s))
    end

    #
    parameters_dict = dict_list(@strdict(model, step_type, sampling_type))
    data_global = DataFrame() # concat for all models, step_types, ...
    for parameters in parameters_dict
        @info "Simulating chains for $parameters"
        subfolder = joinpath(
            folder, savename(parameters, accesses=["model", "step_type"], connector="/")
        )
        @info "Results saved in $subfolder"

        parameters["folder"] = folder
        parameters["family"] = family
        @tag! parameters

        data = simulate_chain(parameters)
        isnothing(data) && continue # skip cases like :discrete + :sqrt

        # write to jld2
        data_save = @strdict(parameters, data)
        wsave(joinpath(subfolder, "data.jld2"), data_save)

        # append to dataframe shared for all family
        append!(data_global, data)
    end
    wsave(joinpath(folder, "data_concatenated.jld2"), Dict("data" => data_global))

    data_summarized, data_R_init, _, _ = summarize_data(
        family, joinpath(folder, "data_concatenated.jld2")
    )
    wsave(
        joinpath(folder, "data_summarized.jld2"),
        Dict("data" => data_summarized, "data_R_init" => data_R_init)
    )
end

