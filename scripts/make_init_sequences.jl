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

function get_nat_init_sequences(
    family, step_types::Vector{Symbol}, model::AbstractString;
    Mmax=10_000, qs,
)
    # Main.@infiltrate
    graph = CP.load_model(; family=(family, model))
    #
    nat = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
    M = min(Mmax, size(nat, 2))
    nat = map(AASequence, BioSequenceMappings.subsample_random(nat, M))
    return [get_nat_init_sequences(nat, s, graph; qs) for s in step_types]
end
function get_nat_init_sequences(nat, step_type::Symbol, graph::PottsGraph; qs)
    (; L) = size(graph)
    Rnat = map(s -> CP.unscaled_total_substitution_rate(s, graph, step_type), nat)
    Ω = mean(Rnat)
    @info "Av subrate nat $Ω"
    Rnat /= Ω

    #
    R_quantiles = quantile(Rnat, qs)
    inits_and_rates = map(R_quantiles) do R
        _, i = findmin(r -> abs(r-R), Rnat)
        nat[i], Rnat[i]
    end
    initial_sequences = [x[1] for x in inits_and_rates]
    rates = [x[2] for x in inits_and_rates]

    labels = ["slow", "intermediate", "fast"]
    return Dict(l => (s, r) for (l, s, r) in zip(labels, initial_sequences, rates))
end

function (@main)(ARGS)
    families = ["PF00072", "PF00595", "PF13354"]
    step_types = [:glauber, :metropolis, :sqrt, :mutsel, :gibbs]
    model = "potts"
    qs = [0.1, 0.5, 0.9]
    folder = datadir("initial_sequences")

    for family in families
        initial_sequences = Dict()
        _inits = get_nat_init_sequences(family, step_types, model; qs)
        for (s, init) in zip(step_types, _inits)
            initial_sequences[string(s)] = init # wsave does not tolerate symbols apparently
        end

        filename = joinpath(folder, family, "initial_sequences.jld2")
        wsave(filename, initial_sequences)
    end
end
