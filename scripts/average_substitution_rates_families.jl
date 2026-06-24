using DrWatson
@quickactivate "ContinuousPotts"

using Accessors
using BioSequenceMappings
using PottsEvolver
using ContinuousPotts
using YAML

families = YAML.load_file(projectdir("models/families.yml"))

function av_sub_rate_model(fam, model_type)
    model = CP.load_model(; family=(fam, model_type))
    L = size(model).L


    R = Dict()
    step_types = [:metropolis, :sqrt, :glauber, :mutsel, :gibbs]
    # step_types = [:mutsel] # if a single step type is to be added

    # codon
    R[:codon] = Dict() # I'm never actually using codon
    # s0 = CodonSequence(L)
    # for step_type in step_types
    #     step_type == :gibbs && continue
    #     @info "Codons - $step_type"
    #     n_samples = 1_000
    #     params = SamplingParameters(;
    #         sampling_type = :discrete, Teq=250*L, burnin=250*L,
    #     )
    #     R[:codon][step_type] = PottsEvolver.average_transition_rate(
    #         model, step_type, s0; params, n_samples,
    #     )
    # end

    # aas
    R[:aa] = Dict()
    s0 = AASequence(L)
    for step_type in step_types
        @info "AAs - $step_type"
        n_samples = 1_000
        params = SamplingParameters(;
            sampling_type=:discrete, Teq=250*L, burnin=250*L,
        )
        R[:aa][step_type] = PottsEvolver.average_transition_rate(
            model, step_type, s0; params, n_samples,
        )
        @info "Average substitution rate model for $step_type ($(model_type)): $(R[:aa][step_type])"
    end

    return R
end
function av_sub_rate_nat(fam, model_type)
    model = CP.load_model(; family=(fam, model_type))
    nat = read_fasta(projectdir(CP.ref_families[fam]["alignment"]))
    if length(nat) > 1_000
        nat = subsample_random(nat, 1_000)
    end

    R = Dict()
    step_types = [:metropolis, :sqrt, :glauber, :mutsel, :gibbs]
    # step_types = [:mutsel]

    # codon
    R[:codon] = Dict()
    # S = map(s -> CodonSequence(s; source=:aa), nat)
    # for step_type in step_types
    #     step_type == :gibbs && continue
    #     @info "Codons - $step_type"
    #     R[:codon][step_type] = PottsEvolver.average_transition_rate(model, step_type, S)
    # end

    # aas
    R[:aa] = Dict()
    S = map(AASequence, nat)
    for step_type in step_types
        @info "AAs - $step_type"
        R[:aa][step_type] = PottsEvolver.average_transition_rate(model, step_type, S)
        @info "Average substitution rate nat for $step_type: $(R[:aa][step_type])"
    end

    return R
end

for fam in ["PF00072"]
    @info "Family $fam"
    for model_type in ["profile", "potts"]
        R = av_sub_rate_model(fam, model_type)
        for (seq_type, rates) in R
            merge!(families[fam][model_type]["av_sub_rate_model"][string(seq_type)], Dict(string(k) => v for (k, v) in rates))
        end

        Rnat = av_sub_rate_nat(fam, model_type)
        for (seq_type, rates) in Rnat
            merge!(families[fam][model_type]["av_sub_rate_nat"][string(seq_type)], Dict(string(k) => v for (k, v) in rates))
        end
    end
end

wsave(projectdir("models/families.yml"), CP.YamlWrapper(families))
