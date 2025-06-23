using DrWatson
@quickactivate

using BioSequenceMappings
using Chain
using DataFrames
using PottsEvolver
using ContinuousPotts
using ProgressMeter
using TreeTools

function simulate()
    main_folder = datadir("simulated/phylogeny/chains/alisim_potts/")
    write_fasta = false # write fasta file for each simulation -- uses space -- note that alisim always writes a fasta

    aa_or_codon = "aa"
    sampling_type = :continuous
    step_type = :glauber
    potts_sampling_parameters = SamplingParameters(; sampling_type, step_type)

    families = ["PF00072"]
    Tmin = 5e-3
    Tmax = 50 # length of the chains
    tvals = vcat([0], logrange(Tmin, Tmax, length=100)) # important to have 0 since init

    # each family in joinpath(main_folder, family)
    α = 0.95 # match for PF00072 glauber continuous
    θ = 0.15 # match for PF00072 glauber continuous
    alisim_model = [ # would be nice to add indels, but it's not in the -m argument
        "LG+I{$(θ)}+GC{$(α)}", #
        "LG+I{$(θ)}+G4{$(α)}", #
    ]
    n_init_sequences = 10 # number of initial sequences for each model
    repetitions = 100 # number of runs per initial sequence

    for family in families
        results = Dict()
        folder = mkpath(joinpath(main_folder, family))
        potts = read_graph(projectdir(CP.ref_families[family]["potts"]["file"]))
        parameters = @strdict(
            write_fasta,
            family,
            tvals,
            n_init_sequences,
            repetitions, # number of runs per init sequence
            alisim_model,
            aa_or_codon,
            sampling_type,
            step_type,
        )

        # Initial sequences
        initial_sequences = get_initial_sequences(parameters, potts)
        initial_sequences_fasta = joinpath(folder, "initial_sequences.fasta")
        write(initial_sequences_fasta, Alignment(initial_sequences))
        results["initial_sequences"] = initial_sequences

        # Simulate with alisim
        chain_tree = CP.Phylogeny.chain_tree(tvals)
        chain_newick = joinpath(folder, "chain_tree.nwk")
        write(chain_newick, chain_tree)

        for model in alisim_model
            results[model] = DataFrame(tvals=tvals)
            simulated_alisim = map(enumerate(initial_sequences)) do (i, s0)
                out_directory = mkpath(joinpath(folder, "alisim_$(model)_seq$(i)"))
                CP.Phylogeny.alisim(
                    chain_newick, model;
                    root_seq=(fastafile=initial_sequences_fasta, name=i),
                    out_directory,
                    repetitions,
                    write_internals=false,
                )
                map(1:repetitions) do r
                    aln = read_fasta(joinpath(out_directory, "alignment_$(r).fa"))
                    map(s -> AASequence(s), aln)
                end
            end
            for (r, sequences) in enumerate(Iterators.flatten(simulated_alisim))
                results[model][:, Symbol("chain_$r")] = sequences
            end
        end

        # Simulate with Potts
        results[step_type] = DataFrame(tvals=tvals)
        @info "Sampling potts..."
        # simulated_potts: [[sample for r in 1:repetitions] for s0 in initial_sequences]
        simulated_potts = simulate_potts(potts, initial_sequences, parameters)
        for (r, sequences) in enumerate(Iterators.flatten(simulated_potts))
            results[step_type][:, Symbol("chain_$r")] = sequences
        end

        wsave(joinpath(folder, "results.jld2"), results)
    end
end

function simulate_potts(potts, initial_sequences, parameters)
    @unpack step_type, tvals, family, repetitions, aa_or_codon = parameters
    average_R_model = CP.ref_families[family]["potts"]["av_sub_rate_model"][aa_or_codon][string(step_type)]
    sampling_parameters = SamplingParameters(;
        sampling_type=:continuous,
        step_type,
        Teq=0,
        burnin=0,
        substitution_rate=average_R_model,
    )
    return map(enumerate(initial_sequences)) do (i, s0)
        @info "Initial sequence $i/$(length(initial_sequences))"
        @showprogress map(1:repetitions) do _
            sequences, _ = mcmc_sample(
                potts, tvals, sampling_parameters; init=s0, alignment_output=false
            )
            sequences
        end
    end
end

function get_initial_sequences(parameters, potts)
    @unpack family, step_type, aa_or_codon = parameters
    average_R_model = CP.ref_families[family]["potts"]["av_sub_rate_model"][aa_or_codon]["glauber"]

    ## Initial sequences
    @unpack n_init_sequences, aa_or_codon = parameters
    L = size(potts).L
    sampling_parameters_init = SamplingParameters(;
        sampling_type=:continuous,
        step_type=:glauber,
        Teq=100,
        burnin=1000,
        substitution_rate=average_R_model,
    )
    initial_sequences, _ = mcmc_sample(
        potts, n_init_sequences, sampling_parameters_init;
        init = aa_or_codon == "aa" ? AASequence(L) : CodonSequence(L), alignment_output=false
    )
    return initial_sequences
end
