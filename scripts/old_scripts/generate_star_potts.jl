using DrWatson
@quickactivate

using BioSequenceMappings
using Chain
using PottsEvolver
using ContinuousPotts
using ProgressMeter
using TreeTools

function simulate()
    main_folder = datadir("simulated/phylogeny/star")
    write_fasta = false # I will run analysis directly, and save a jld2

    families = ["PF00072"]
    tree_type = :star
    T = 100 # length of the chains
    dt = 0.01 # time between steps
    tvals = collect(0:dt:T)

     # each family in joinpath(main_folder, family)
    alisim_model = []
    n_init_sequences = 10 # number of initial sequences for each model
    repetitions = 1 # number of alisim runs per initial sequence

    init_sequence_names = map(string, 1:n_init_sequences) # names of initial sequences

    shared_parameters = @strdict(
        main_folder, write_fasta,
        tree_type, T, dt, tvals, # tree
        n_init_sequences, init_sequence_names, # init sequences
        repetitions, # number of runs per init sequence
        alisim_model,
    )
    return map(families) do fam
        parameters = let
            local_parameters = Dict(
                "family" => fam,
                "potts" => read_graph(projectdir(CP.ref_families[fam]["potts"]["file"])),
            )
            merge!(local_parameters, shared_parameters) # local parameters
        end

        # Setup simulation for this family
        # store useful variables in parameters
        out = CP.Phylogeny.setup_family(parameters)
        @unpack family_folder, newick = out
        @unpack init_sampling_parameters, init_sequences_fasta = out
        merge!(
            parameters,
            @strdict(
                family_folder,
                init_sequences_fasta,
                newick,
                init_sampling_parameters,
                init_sequences_fasta,
            )
        )
        wsave(joinpath(family_folder, "parameters.yml"), YamlWrapper(parameters))

        # # For each init sequence and for each model, simulate with alisim
        # all_alisim_parameters = dict_list(@strdict(alisim_model, init_sequence_names))
        # p = Progress(length(all_alisim_parameters); showspeed=true, desc="Alisim...")
        # for alisim_parameters in all_alisim_parameters
        #     alisim_parameters = merge(parameters, alisim_parameters)
        #     CP.Phylogeny.alisim_util(alisim_parameters)
        #     next!(p)
        # end

        # # for each init seq, simulate with potts
        # all_potts_parameters = dict_list(@strdict(init_sequence_names))
        # p = Progress(length(init_sequence_names); showspeed=true, desc="Potts...")
        # for potts_parameters in all_potts_parameters
        #     potts_parameters = merge(parameters, potts_parameters)
        #     CP.Phylogeny.potts_util(potts_parameters)
        #     next!(p)
        # end

        family_folder
    end
end


function main()
    simulate()
end

