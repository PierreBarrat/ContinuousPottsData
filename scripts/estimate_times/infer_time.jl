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
    sequence_chunks(sequences, potts, step_type, n_chunks)

Use `sequences` as a sample to compute a normalized LxM matrix of site-specific context dependent rates.
Compute the corresponding covaraince matrix and rank sites based on their contribution to sequence-level variance.
Return `n_chunks` groups of sites of roughly equal size based on this ranking.
"""
function sequence_chunks(sequences, potts, step_type, n_chunks)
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
    return Dict(s => sequence_chunks(sequences, potts, s, n_chunks) for s in step_types)
end

function infer_time_values(family; n_chunks=3)
    # load simulated pairs
    datafile = simulated_data_file(family)
    @unpack data, info = wload(datafile)
    step_types = unique(data.step_type)

    # load models for this family
    # potts is loaded because we need it for sequence chunks
    profile = CP.load_model(; family=(family, "profile"))
    potts = CP.load_model(;family=(family, "potts"))

    # Natural sequences to compute chunks (needed for R values)
    @info "Reading natural sequences..."
    natural_sequences = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
    if size(natural_sequences, 2) > 10_000
        natural_sequences = subsample_random(natural_sequences, 10_000)
    end
    @info "Computing subsequences..."
    chunk_dict = compute_chunk_dict(natural_sequences, potts, step_types, n_chunks)

    # for each step_type, infer time
    data_grouped = groupby(data, :step_type)
    for (gr, df) in pairs(data_grouped)
        @info gr
        step_type = gr.step_type
        roots = df.s1 # sequences pairs
        leaves = df.s2
        # inferring for full sequences
        df.Δt_inf, _ = CP.maximum_likelihood_distance(
            roots, leaves, profile, step_type; progress=true
        )
        # inferring using subsequences
        Δt_inf_chunks = mapreduce(hcat, chunk_dict[step_type]) do chunk
            CP.maximum_likelihood_distance(
                roots, leaves, profile, step_type; subsequence=chunk, progress=true
            )[1]
        end # M x n_chunks matrix
        df.Δt_inf_chunks = collect(eachrow(Δt_inf_chunks))
    end

    info["estimate_times"] = Dict("date"=>now(), "chunk_dict"=>chunk_dict)
    @tag! info["estimate_times"]
    save_file = datadir(dirname(datafile), "sequence_pairs.jld2")
    @info "$(@__FILE__): saving data in $(save_file)"
    wsave(save_file, Dict("data"=>data, "info"=>info))
end

function (@main)(ARGS)
    families = ["PF00072"]
    n_chunks = 3
    @info "Running main of $(@__FILE__) with default families $families (cmd line args ignored)"
    for family in families
        @info family
        infer_time_values(families; n_chunks)
    end
end

