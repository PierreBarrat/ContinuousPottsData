# Select a set of sequences from nat (enough for statistics)
# sample a chain from each of them, stopping at different times
# generative properties of the result at different times
# same for profile
# maybe same for LG

using DrWatson
@quickactivate "ContinuousPotts"
using BioSequenceMappings
using ContinuousPotts
using DataFrames
using Glob
using PottsEvolver


function select_starting_sequences(family::AbstractString, M::Int)
    nat = read_fasta(projectdir(CP.ref_families[family]["alignment"]))
    sequences = subsample_random(nat, M)
    return sequences
end

function generate_chains_potts_profile!(data, parameters)
    @unpack family, times, init_sequences = parameters
    profile = CP.load_model(; family=("PF00072", "profile"))
    Ω_profile = CP.ref_families[family]["profile"]["av_sub_rate_nat"]["aa"]["glauber"]
    potts = CP.load_model(; family=("PF00072", "potts"))
    Ω_potts = CP.ref_families[family]["potts"]["av_sub_rate_nat"]["aa"]["glauber"]

    for (key, Ω, model) in zip(("profile", "potts"), (Ω_profile, Ω_potts), (profile, potts))
        sp = SamplingParameters(;
            sampling_type=:continuous,
            step_type=:glauber,
            substitution_rate=Ω,
        )
        # Sample from each initial sequence
        chains = map(init_sequences) do init
            init = AASequence(init)
            mcmc_sample(model, times, sp; init).sequences
        end

        # Re-arrange chains so that sequences obtained at the same time are grouped
        for (i, t) in enumerate(times)
            sequences = map(c -> c[i], chains) # i-th sequence of each chain
            aln = Alignment(sequences)
            push!(data, Dict("model"=>key, "time"=>t, "sequences"=>aln))
        end
    end
end

function generate_chains_alisim!(data, parameters)
    @unpack init_sequences, init_sequences_fasta, times, alisim_model, wdir = parameters
    alisim_dir = joinpath(wdir, "alisim")
    mkpath(alisim_dir)
    # Generate chain tree and save it to file
    nwk = joinpath(alisim_dir, "tree.nwk")
    write(joinpath(alisim_dir, "tree.nwk"), CP.chain_tree(times))
    # Run alisim
    for (name, sequence) in zip(init_sequences.names, init_sequences)
        root_seq = (;fastafile=init_sequences_fasta, name)
        prefix = split(name, "/")[1]
        CP.alisim(
            nwk, alisim_model;
            out_directory=alisim_dir, root_seq, prefix
        )
    end
    # From each fasta, extract the leaves of the form $(leaf_time)
    names = map(t -> "leaf_$t", times)
    chains = map(glob([r"fa$"], alisim_dir)) do fastafile
        aln = read_fasta(fastafile)
        aln.names = map(strip, aln.names)
        sequences = subsample(aln, names)
    end

    # Re-arrange chains so that sequences obtained at the same time are grouped
    for (i, t) in enumerate(times)
        sequences = map(c -> c[i], chains) # i-th sequence of each chain
        aln = Alignment(sequences)
        push!(data, Dict("model"=>alisim_model, "time"=>t, "sequences"=>aln))
    end
end

function main(parameters)
    @unpack family, M = parameters
    wdir = datadir("simulated/generative", family, "chains")
    parameters["wdir"] = wdir
    mkpath(wdir)

    # select starting sequences
    init_sequences = select_starting_sequences(family, M)
    init_sequences_fasta = joinpath(wdir, "nat.fasta")
    write(init_sequences_fasta, init_sequences)
    parameters["init_sequences"] = init_sequences
    parameters["init_sequences_fasta"] = init_sequences_fasta

    # initiate data: vector of Dicts, ultimately converted to a dataframe
    data = []

    # Sampling for Potts and profile
    if parameters["do_potts_profile"]
        @info "Potts - profile"
        generate_chains_potts_profile!(data, parameters)
    end


    # Sampling alisim
    if parameters["do_alisim"]
        @info "Alisim"
        generate_chains_alisim!(data, parameters)
    end

    data = DataFrame(data)
    wsave(joinpath(wdir, "data.jld2"), Dict("data"=>data))
end

family = "PF00072"
times = [.1, .5, 1.0, 5.0, 20.0]
M = 1000
do_alisim = true
do_potts_profile = true
alisim_model = "LG+G4"
parameters = @strdict family times M do_alisim do_potts_profile alisim_model

main(parameters)
