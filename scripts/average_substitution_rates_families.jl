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
    step_types = [:metropolis, :sqrt, :glauber, :gibbs]
    
    # codon
    s0 = CodonSequence(L)
    R[:codon] = Dict()
    for step_type in step_types
        step_type == :gibbs && continue
        @info "Codons - $step_type"
        n_samples = 1_000
        params = SamplingParameters(;
            sampling_type = :discrete, Teq=20*L, burnin=250*L,
        )
        R[:codon][step_type] = PottsEvolver.average_transition_rate(
            model, step_type, s0; params, n_samples,
        )
    end

    # aas
    s0 = AASequence(L)
    R[:aa] = Dict()
    for step_type in step_types
        @info "AAs - $step_type"
        n_samples = 10_000
        params = SamplingParameters(;
            sampling_type = :discrete, Teq=20*L, burnin=250*L,
        )
        R[:aa][step_type] = PottsEvolver.average_transition_rate(
            model, step_type, s0; params, n_samples,
        )
    end

    return R
end
function av_sub_rate_nat(fam, model_type)
    model = CP.load_model(; family=(fam, model_type))
    nat = read_fasta(projectdir(CP.ref_families[fam]["alignment"]))
    if length(nat) > 2_500
        nat = subsample_random(nat, 2_500)
    end

    R = Dict()
    step_types = [:metropolis, :sqrt, :glauber, :gibbs]
    
    # codon
    S = map(s -> CodonSequence(s; source=:aa), nat)
    R[:codon] = Dict()
    for step_type in step_types
        step_type == :gibbs && continue
        @info "Codons - $step_type"
        R[:codon][step_type] = PottsEvolver.average_transition_rate(model, step_type, S)
    end

    # aas
    S = map(AASequence, nat)
    R[:aa] = Dict()
    for step_type in step_types
        @info "AAs - $step_type"
        R[:aa][step_type] = PottsEvolver.average_transition_rate(model, step_type, S)
    end

    return R
end

# for fam in keys(families)
for fam in ["PF00072"]
    @info "Family $fam"
    for model_type in ["profile", "potts"]
        R = av_sub_rate_model(fam, model_type)
        families[fam][model_type]["av_sub_rate_model"] = R
        
        Rnat = av_sub_rate_nat(fam, model_type)
        families[fam][model_type]["av_sub_rate_nat"] = Rnat
    end
end

wsave(projectdir("models/families.yml"), YamlWrapper(families))
