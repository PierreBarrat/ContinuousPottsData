using DrWatson
@quickactivate

using ArgCheck
using BioSequenceMappings
using Chain
using ContinuousPotts
using DataFrames
using PottsEvolver
using ProgressMeter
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
        sequences = mcmc_sample(
            model, tvals, sampling_parameters; alignment_output=false, init,
        ).sequences
        push!(data, (;sequences, init))
    end
    return data
end

"""
Take `n_init` natural sequences
"""
function get_initial_sequences(family, n_init)
    fastafile = projectdir(CP.ref_families[family]["alignment"])
    aln = BioSequenceMappings.read_fasta(fastafile)
    return map(AASequence, BioSequenceMappings.subsample_random(aln, n_init))
end


folder = datadir("simulated/chains")

sampling_type = [:continuous]
model = ["profile", "potts"]
family = ["PF00072"]
step_type = [:glauber]

Tmin = 5e-3
Tmax = 20
nsteps = 50
tvals = logrange(Tmin, Tmax, length=nsteps) # measured in sweeps for continuous

n_init = 50
n_repeats = 200 # for each init, this many repeats

## First get initial sequences for each family
@info "Sampling $(n_init) sequences for each family..."
# initial_sequences = Dict{String, Any}()
for fam in family
    @info fam
    initial_sequences = get_initial_sequences(fam, n_init)
    mkpath(joinpath(folder, fam))
    fastafile = joinpath(folder, fam, "initial_sequences.fasta")
    @info "Writing to $fastafile"
    write(fastafile, Alignment(initial_sequences))
end

data_global = DataFrame() # need to make this family specific but i'm too lazy right now
parameters_dict = dict_list(@strdict(model, family, step_type, sampling_type))
for parameters in parameters_dict
    @info parameters
    @unpack family, model, step_type, sampling_type = parameters # produces warning -- should put all the loop in function but lazy
    if sampling_type == :discrete && step_type != :gibbs
        continue
    end
    subfolder = joinpath(
        folder, family, savename(parameters, accesses=["model", "step_type"], connector="/")
    )

    # Reading initial sequences for this family
    initial_sequences = read_fasta(joinpath(folder, family, "initial_sequences.fasta"))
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

    # Write to jld2
    data_save = copy(parameters)
    data_save["data"] = data
    wsave(joinpath(subfolder, "data.jld2"), data_save)

    # append to family dataframe
    append!(data_global, data)
end

wsave(joinpath(folder, family[1], "data_concatenated.jld2"), Dict("data" => data_global))
