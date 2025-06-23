using DrWatson
@quickactivate

using Accessors
using BioSequenceMappings
using Chain
using DataFrames
using Dates
using DelimitedFiles
using PottsEvolver
using ContinuousPotts
using PythonCall
using ProgressMeter
using TreeTools

family = "PF00072"
step_type = :gibbs
θ, α = 0, 1.00
alisim_model = "LG+GC{$(α)}}"

# tree characteristics
# `n_repeats` branches of length k*τ, with k in 1:n_leaves_τ
τ = 0.05
n_leaves_τ = 10
n_repeats = 10

# Potts/Profile simulation
evolution_parameters = SamplingParameters(;
    sampling_type=:continuous,
    step_type=step_type,
    substitution_rate=CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"][string(step_type)],
)

timestamp = string(today())
folder = mkpath(datadir("simulated/phylogeny/distance_matrix_star_tree_iqtree/", family, timestamp))

params = @strdict family alisim_model τ n_leaves_τ n_repeats folder evolution_parameters

function simulate(params)
    @unpack family, alisim_model, folder = params
    potts = CP.load_model(; family=(family, "potts"))
    profile = CP.load_model(; family=(family, "profile"))

    # Build tree
    @unpack n_leaves_τ, n_repeats, τ = params
    tree = make_tree(n_leaves_τ, n_repeats, τ)
    newick = joinpath(folder, "tree.nwk")
    write_newick(newick, tree)

    # Tree distance matrix
    tree_dmat = TreeTools.distance_matrix(tree)
    writedlm(joinpath(folder, "tree.mat"), tree_dmat, " ")

    # initial sequences
    Rpotts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"][string(step_type)]
    initial_sequences = get_init_sequences(potts, Rpotts)

    for (i, s0) in enumerate(initial_sequences)
        subfolder = mkpath(joinpath(folder, "init_$i"))

        Rinit = sum(PottsEvolver.transition_rates(s0, potts, step_type))
        aln_init = Alignment([s0])
        aln_init.names[1] = "r=1_R=$(round(Rinit; sigdigits=5))" # alisim refers to this name
        write(joinpath(subfolder, "root.fasta"), aln_init)

        # Sampling + reconstruction with Potts
        @unpack evolution_parameters = params
        evolution_parameters = @set evolution_parameters.substitution_rate = Rpotts
        sequences = mcmc_sample(
            potts, tree, evolution_parameters; init=s0,
        ).leaf_sequences
        potts_fasta = joinpath(subfolder, "potts.fasta")
        write(potts_fasta, sequences)
        model = reconstruct_iqtree(newick, potts_fasta, "potts")
        write(joinpath(subfolder, "potts.iqtree_model"), model)

        # Sampling + reconstruction with Profile
        Rprofile = CP.ref_families[family]["profile"]["av_sub_rate_model"]["aa"][string(step_type)]
        evolution_parameters = @set evolution_parameters.substitution_rate = Rprofile
        sequences = mcmc_sample(
            profile, tree, evolution_parameters; init=s0,
        ).leaf_sequences
        profile_fasta = joinpath(subfolder, "profile.fasta")
        write(profile_fasta, sequences)
        model = reconstruct_iqtree(newick, profile_fasta, "profile")
        write(joinpath(subfolder, "profile.iqtree_model"), model)

        # Sampling + reconstruction with alisim
        CP.Phylogeny.alisim(
            newick, alisim_model;
            root_seq=(
                fastafile=joinpath(subfolder, "root.fasta"),
                name="r=1_R=$(round(Rinit; sigdigits=5))"
            ),
            out_directory=mkpath(joinpath(subfolder, "alisim_$(alisim_model)")),
            repetitions=1,
            write_internals=false,
        )
        alisim_fasta=joinpath(subfolder, "alisim.fasta")
        cp(
            joinpath(subfolder, "alisim_$(alisim_model)", "alignment.fa"),
            alisim_fasta;
            force=true
        )
        model = reconstruct_iqtree(newick, alisim_fasta, "alisim")
        write(joinpath(subfolder, "alisim.iqtree_model"), model)
    end

    return folder
end
function make_tree(n_leaves_τ, n_repeats, τ)
    N = n_repeats*n_leaves_τ
    times = collect(Iterators.flatten([ones(n_repeats)*k*τ for k in 1:n_leaves_τ]))
    return TreeTools.Generate.star_tree(N, times)
end
function get_init_sequences(potts, R)
    parameters = SamplingParameters(;
        sampling_type=:continuous,
        step_type=step_type,
        substitution_rate=R,
        Teq=50,
        burnin=200,
    )
    sequences = mcmc_sample(
        potts, 100, parameters; init=:random_aa, alignment_output=false,
    ).sequences
    subrate(seq) = sum(PottsEvolver.transition_rates(seq, potts, step_type))
    sort!(sequences, by=subrate)
    return sequences[[5, 25, 50, 75, 95]] # 5 sequences
end
function reconstruct_fastme(fastafile)
    seqio = pyimport("Bio.SeqIO")
    records = seqio.parse(fastafile, "fasta")
    folder = dirname(abspath(fastafile))
    root = splitext(basename(fastafile))[1]
    phylipfile = joinpath(folder, root*".phy")
    seqio.write(records, phylipfile, "phylip")

    cmd = [
        "fastme",
        "-i", phylipfile,
        "--protein=L", # LG
        "-g", # G4 alpha=1.00
        "-O", joinpath(folder, root*".mat"),
        "-c"
    ]
    run(pipeline(Cmd(cmd), stdout=joinpath(folder, "fastme_$(root).log"), append=true))
end

# Optimize branch lengths using the real tree, and also find best LG model
# in a second step, compute the BIONJ tree
# this gives two output trees (original with opt branches, bionj)
function reconstruct_iqtree(newick, fastafile, subfolder)
    prefix = splitext(fastafile)[1]
    folder = dirname(abspath(fastafile))

    # Optimize branch lengths of original tree using IQ-TREE + constrained model finder
    model = CP.iqtree_optimize_branch_lengths(
        newick, fastafile;
        outfolder=joinpath(folder, "iqtree_blopt", subfolder),
        prefix="IQTREE_BLOPT",
        out_tree_file="iqtree_blopt.nwk",
        model_set="LG",
        root_with_init_tree=true,
    )
    tree = read_tree(joinpath(folder, "iqtree_blopt", subfolder, "iqtree_blopt.nwk"))
    dmat = TreeTools.distance_matrix(tree)
    writedlm(joinpath(folder, "$(prefix).dmat.iqtree_blopt"), dmat, " ")

    # Reconstruct BIONJ tree with IQ-TREE using the previously found model
    # check what bionj actually does?
    CP.iqtree_bionj(
        fastafile;
        model,
        out_folder=joinpath(folder, "iqtree_bionj", subfolder),
        out_distance_matrix="BIONJ.mldist",
    )
    cp(
        joinpath(folder, "iqtree_bionj", subfolder, "BIONJ.mldist"),
        joinpath(folder, "$(prefix).dmat.iqtree_bionj");
        force=true
    )

    return model
end

simulate(params)
wsave(joinpath(folder, "parameters.yaml"), YamlWrapper(params))
