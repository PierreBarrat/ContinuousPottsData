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

simulated_data_file(family) = datadir("simulated/pairs", family, "sequence_pairs.jld2")

"""
    subsequence_chunks(sequences, potts, step_type, n_chunks)

Use `sequences` as a sample to compute a normalized LxM matrix of site-specific context dependent rates.
Compute the corresponding covaraince matrix and rank sites based on their contribution to sequence-level variance.
Return `n_chunks` groups of sites of roughly equal size based on this ranking.
"""
function subsequence_chunks(sequences, potts, step_type, n_chunks)
    # Ranking of sites by variance contribution
    covariance_mat = CP.compute_rate_covariance_matrix(sequences, potts; step_type);
    site_ranking, _, _ = CP.variance_contribution_scores(covariance_mat)

    # Dividing L sites into n_chunks
    (; L) = size(potts)
    chunk_size = Int(ceil(L/n_chunks))
    chunks = map(1:n_chunks) do n
        idx = filter(<=(L), (n-1)*chunk_size .+ (1:chunk_size))
        site_ranking[idx]
    end

    return chunks
end
"""
chunk_dict[step_type] = [chunk_1, chunk_2, ...]
"""
function compute_chunk_dict(sequences, potts, step_types, n_chunks)
    return Dict(s => subsequence_chunks(sequences, potts, s, n_chunks) for s in step_types)
end
function chunk_profile(profile::PottsGraph, chunk)
    return PottsGraph(;
        J = copy(profile.J[:, :, chunk, chunk]),
        h = copy(profile.h[:, chunk]),
        alphabet = profile.alphabet,
        β = profile.β
    )
end

"""
"""
function infer_time_values_chunks(data_in::DataFrame, chunk_dict, profile, step_type)
    # chunk_dict[step_type] = [chunk_1, chunk_2, ...]
    n_chunks = length(chunk_dict[step_type])
    df_vec = []
    for (c, chunk) in enumerate(chunk_dict[step_type])
        chunked_profile = chunk_profile(profile, chunk)
        # creating a new df `data` specific to this chunk and using only this step_type
        data = copy(@subset(data_in, :step_type .== step_type))
        # selecting only the now relevant cols
        @select! data Cols([:s1, :s2, :Δt, :model, :step_type])
        # modifying the relevant columns
        @transform! data @byrow begin
            :s1 = AASequence(:s1[chunk])
            :s2 = AASequence(:s2[chunk])
        end
        # inferring time for the sub-sequences using the chunked model
        data.Δt_inf, _ = CP.maximum_likelihood_distance(
            data.s1, data.s2, chunked_profile, step_type; progress=true
        )
        push!(df_vec, data)
    end
    return df_vec
end

function infer_time_values_chunks(family::AbstractString, n_chunks::Int)
    # Simulated pairs of sequences
    datafile = simulated_data_file(family)
    @unpack data, info = wload(datafile)
    step_types = unique(data.step_type)

    # Natural sequences and potts model to compute chunks
    potts = CP.load_model(;family=(family, "potts"))
    natural_sequences = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
    if size(natural_sequences, 2) > 10_000
        natural_sequences = subsample_random(natural_sequences, 10_000)
    end
    chunk_dict = compute_chunk_dict(natural_sequences, potts, step_types, n_chunks)

    # profile model for inferring ev. distance
    profile = CP.load_model(; family=(family, "profile"))

    chunked_data = Dict(
        s => infer_time_values_chunks(data, chunk_dict, profile, s) # s => [df1, df2, ...]
        for s in step_types
    )
end

# function infer_time_values

# function (@main)(ARGS)
#     families = ["PF00072"]
#     @info "Running main of $(@__FILE__) with default families $families (cmd line args ignored)"
#     infer_time_values_chunks(families)
# end
