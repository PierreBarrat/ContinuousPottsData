using DrWatson
@quickactivate

families = ["PF00072"]
# maybe add option to pass step types / time distribution / number of sequences to simulate?
include(scriptsdir("estimate_times", "simulate_sequence_pairs.jl"))
include(scriptsdir("estimate_times", "infer_time.jl"))
include(scriptsdir("estimate_times", "extra_analysis.jl"))

params = Dict(
    "n_pairs" => 10_000,
)
for family in families
    @info "Simulating sequences"
    simulate_sequence_pairs(family, params)
    println(); println()

    @info "Inferring ML times"
    infer_time_values(family)
    println(); println()

    @info "Some extra analysis"
    do_extra_analysis(family)
    println(); println()
end
